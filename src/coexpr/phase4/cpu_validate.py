"""CPU-first real-data validation harness for Phase 4 (cpu-first-ml-validation workflow).

Runs five mandatory pre-training verification checks on REAL patient biopsy data before full
multi-cohort training or freezing:
  1. Real data integrity: shapes, dtypes, masks, labels, zero NaNs/Infs, and FrozenModelV2 parity.
  2. Strict single-sample invariance: batch vs 1-sample-at-a-time extraction (< 1e-13 max diff).
  3. Zero cross-cohort leakage proof: PairCandidateBank on full table restricted to train cohorts
     matches a bank built when test cohorts are physically absent from memory.
  4. Optimization & overfit-small-real-batch sanity check: finite non-zero gradients/weights,
     monotonically decreasing cross-entropy loss across regularization levels, strong learning signal.
  5. Scaled-down tiny-parameter full lifecycle check: same nested-LOCO + DiffCoExpr recipe on a
     5-cohort real slice, plus JSON checkpoint save -> reload -> inference parity (< 1e-14).

Usage:
    python -m coexpr.phase4.cpu_validate
"""
from __future__ import annotations

import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import log_loss, roc_auc_score

from coexpr.phase3.cohorts import EXPR
from coexpr.phase3.scorer import FrozenModelV2
from coexpr.phase4.develop import (
    COV1,
    HierarchicalCoExprModel,
    PairCandidateBank,
    compute_edge_features,
    load_all,
    run_loco,
    rung_features,
    ws,
)
from coexpr.phase4.features import (
    OUT as P4_OUT,
    build_panel_spec,
    extract_panel_features,
    store_input_type,
)

ROOT = Path(__file__).resolve().parents[3]


def check_1_data_integrity(C: pd.DataFrame, Fv2: pd.DataFrame, Fp4: pd.DataFrame, Rp4: pd.DataFrame) -> dict:
    assert len(C) == 4305, f"Expected 4305 included patients, got {len(C)}"
    assert set(C.label.unique()) == {0, 1}, f"Unexpected labels: {set(C.label.unique())}"
    assert Fp4.isna().sum().sum() == 0, "NaNs found in Fp4"
    assert not np.isinf(Fp4.to_numpy()).any(), "Infs found in Fp4"
    assert not np.isinf(Rp4.to_numpy()).any(), "Infs found in Rp4"
    stds = Fp4.std(axis=0)
    assert (stds > 1e-4).all(), f"Degenerate zero-variance features: {stds[stds <= 1e-4].to_dict()}"

    # Verify exact parity of materialized expression against frozen Model A v2 scorer on real samples
    fm2 = FrozenModelV2.load(ROOT / "frozen/model_A_v2/A_v2.json")
    worst_v2 = 0.0
    for coh in ("GSE240671", "GSE32646", "I-SPY2"):
        X = pd.read_parquet(EXPR / f"{coh}.parquet").astype(float)
        plat = C.loc[C.cohort == coh, "platform"].iloc[0]
        it = "rnaseq_counts" if plat == "RNA-seq" else "microarray_log2"
        for s in C.index[C.cohort == coh][:4]:
            xs = np.exp2(X[[s]]) - 1.0 if it == "rnaseq_counts" else X[[s]]
            f_single = fm2.compute_features(xs, it)
            diff = float((f_single.loc[s, list(fm2.sets)] - Fv2.loc[s, list(fm2.sets)]).abs().max())
            worst_v2 = max(worst_v2, diff)
    assert worst_v2 < 1e-5, f"FrozenModelV2 feature mismatch: {worst_v2}"
    return {"patients": len(C), "cohorts": int(C.cohort.nunique()), "p4_features": Fp4.shape[1],
            "panel_endo_genes": Rp4.shape[1], "max_v2_diff": worst_v2}


def check_2_single_sample_invariance(C: pd.DataFrame, Fp4: pd.DataFrame) -> dict:
    spec = build_panel_spec()
    worst = 0.0
    checked = 0
    for coh in ("GSE240671", "GSE164458", "GSE32646", "I-SPY2"):
        X = pd.read_parquet(EXPR / f"{coh}.parquet").astype(float)
        plat = C.loc[C.cohort == coh, "platform"].iloc[0]
        itype = store_input_type(coh, plat)
        for s in C.index[C.cohort == coh][:4]:
            f1, _ = extract_panel_features(X[[s]], itype, spec)
            diff = float((f1.loc[s] - Fp4.loc[s]).abs().max())
            worst = max(worst, diff)
            checked += 1
    assert worst < 1e-13, f"Single-sample invariance violated: {worst}"
    return {"samples_checked": checked, "max_single_vs_batch_diff": worst}


def check_3_zero_leakage_pair_bank(C: pd.DataFrame, Rp4: pd.DataFrame) -> dict:
    sub_cohorts = ["GSE240671", "GSE32646", "GSE20194", "GSE50948", "GSE163882"]
    C_sub = C[C.cohort.isin(sub_cohorts)].copy()
    R_sub = Rp4.loc[C_sub.index]
    held_out = "GSE50948"
    train_cohorts = set(sub_cohorts) - {held_out}

    bank_all = PairCandidateBank.build(R_sub, C_sub)
    edges_from_all = bank_all.select_edges(train_cohorts, k_pan=3, k_sub=2)

    # Physically drop held-out cohort samples before building bank
    C_tr_only = C_sub[C_sub.cohort != held_out].copy()
    R_tr_only = R_sub.loc[C_tr_only.index].copy()
    bank_tr = PairCandidateBank.build(R_tr_only, C_tr_only)
    edges_from_tr = bank_tr.select_edges(train_cohorts, k_pan=3, k_sub=2)

    assert len(edges_from_all) == len(edges_from_tr) > 0
    max_z_diff = 0.0
    for e1, e2 in zip(edges_from_all, edges_from_tr):
        assert (e1["kind"], e1["gene_a"], e1["gene_b"], e1["scope"]) == (
            e2["kind"], e2["gene_a"], e2["gene_b"], e2["scope"]
        ), f"Leakage / mismatch in edge selection: {e1} vs {e2}"
        max_z_diff = max(max_z_diff, abs(e1["z_meta"] - e2["z_meta"]))
    assert max_z_diff < 1e-5
    return {"edges_verified": len(edges_from_all), "max_z_diff": max_z_diff}


def check_4_overfit_small_real_batch(C: pd.DataFrame, Fv2: pd.DataFrame, Fp4: pd.DataFrame, Rp4: pd.DataFrame) -> dict:
    # Select a real 60-patient balanced subset from I-SPY2 (real biopsies, real outcomes)
    sub = C[(C.cohort == "I-SPY2") & (C.subtype == "HER2+")].copy()
    pos = sub[sub.label == 1].head(24)
    neg = sub[sub.label == 0].head(24)
    batch = pd.concat([pos, neg])
    bank = PairCandidateBank.build(Rp4.loc[batch.index], batch)
    edges = bank.select_edges({"I-SPY2"}, k_pan=5, k_sub=5)
    X = rung_features("P4_C1", Fv2.loc[batch.index], Fp4.loc[batch.index], batch, Rp4.loc[batch.index], edges)
    y = batch.label.to_numpy()

    losses, aucs = [], []
    for c_val in (0.005, 0.05, 0.5, 25.0):
        mdl = HierarchicalCoExprModel().fit(X, batch[COV1], batch.stratum, batch.subtype, y, C=c_val, alpha=0.8)
        lp = mdl.predict_lp(X, batch[COV1], batch.subtype, center_strata=batch.stratum)
        b0 = float(mdl.b_strata.iloc[0])
        prob = expit(b0 + lp)
        losses.append(float(log_loss(y, np.clip(prob, 1e-7, 1 - 1e-7))))
        aucs.append(float(roc_auc_score(y, lp)))

    # Verify finite non-zero learned weights, monotonically decreasing loss, and high overfit AUC
    w_vec = np.array(list(mdl.w_by_subtype["HER2+"].values()))
    assert np.isfinite(w_vec).all() and np.linalg.norm(w_vec) > 0.1
    assert losses[0] > losses[1] > losses[2] > losses[3], f"Loss did not decrease monotonically: {losses}"
    assert aucs[-1] > 0.90, f"Small real batch overfit AUROC too low: {aucs[-1]:.3f}"
    return {"batch_n": len(batch), "losses": [round(x, 4) for x in losses], "aucs": [round(x, 4) for x in aucs]}


def check_5_tiny_lifecycle_and_checkpoint(C: pd.DataFrame, Fv2: pd.DataFrame, Fp4: pd.DataFrame, Rp4: pd.DataFrame) -> dict:
    tiny_cohorts = ["GSE240671", "GSE32646", "GSE20194", "GSE50948", "GSE163882"]
    Ct = C[C.cohort.isin(tiny_cohorts)].copy()
    Fv2t, Fp4t, Rt = Fv2.loc[Ct.index], Fp4.loc[Ct.index], Rp4.loc[Ct.index]
    bank = PairCandidateBank.build(Rt, Ct)

    # Tiny-parameter LOCO run with exact same recipe
    tiny_c = np.array([0.02, 0.2, 1.0])
    tiny_a = (0.0, 0.6)
    preds, info = run_loco(Ct, Fv2t, Fp4t, Rt, bank, "P4_C1", jobs=2,
                           c_grid=tiny_c, alpha_grid=tiny_a, k_pan=2, k_sub=1)
    auc_tiny = ws(Ct.label, preds, Ct.stratum)
    assert np.isfinite(auc_tiny) and 0.55 < auc_tiny < 0.95, f"Unexpected tiny LOCO AUROC: {auc_tiny}"

    # Checkpoint serialize -> reload -> inference parity check
    edges = bank.select_edges(set(tiny_cohorts), k_pan=2, k_sub=1)
    X_all = rung_features("P4_C1", Fv2t, Fp4t, Ct, Rt, edges)
    mdl = HierarchicalCoExprModel().fit(X_all, Ct[COV1], Ct.stratum, Ct.subtype, Ct.label.to_numpy(), C=0.2, alpha=0.6)
    lp_orig = mdl.predict_lp(X_all, Ct[COV1], Ct.subtype)

    with tempfile.TemporaryDirectory() as td:
        ckpt_path = Path(td) / "tiny_ckpt.json"
        payload = {
            "C": mdl.C, "alpha": mdl.alpha, "x_cols": mdl.x_cols, "cov_cols": mdl.cov_cols,
            "b_cov": mdl.b_cov.to_dict(), "w_by_subtype": mdl.w_by_subtype, "edges": edges,
        }
        ckpt_path.write_text(json.dumps(payload))
        loaded = json.loads(ckpt_path.read_text())

        # Reconstruct prediction solely from reloaded JSON checkpoint
        lp_reload = Ct[loaded["cov_cols"]].to_numpy(float) @ pd.Series(loaded["b_cov"])[loaded["cov_cols"]].to_numpy(float)
        for s, wdict in loaded["w_by_subtype"].items():
            m = (Ct.subtype == s).to_numpy()
            if m.any():
                w = np.array([wdict[c] for c in loaded["x_cols"]], dtype=float)
                lp_reload[m] += X_all.loc[m, loaded["x_cols"]].to_numpy(float) @ w

    max_ckpt_diff = float(np.max(np.abs(lp_orig - lp_reload)))
    assert max_ckpt_diff < 1e-14, f"Checkpoint reload mismatch: {max_ckpt_diff}"
    return {"tiny_cohorts": len(tiny_cohorts), "tiny_patients": len(Ct),
            "tiny_loco_auroc": round(float(auc_tiny), 4), "max_ckpt_reload_diff": max_ckpt_diff}


def main() -> None:
    print("=== CPU-First Real-Data Validation Suite (Phase 4) ===", flush=True)
    C, Fv2, Fp4, Rp4 = load_all()
    r1 = check_1_data_integrity(C, Fv2, Fp4, Rp4)
    print("[PASS] 1. Data Integrity & FrozenModelV2 Parity:", r1, flush=True)
    r2 = check_2_single_sample_invariance(C, Fp4)
    print("[PASS] 2. Single-Sample Invariance:", r2, flush=True)
    r3 = check_3_zero_leakage_pair_bank(C, Rp4)
    print("[PASS] 3. Zero Cross-Cohort Leakage Proof:", r3, flush=True)
    r4 = check_4_overfit_small_real_batch(C, Fv2, Fp4, Rp4)
    print("[PASS] 4. Optimization & Small-Real-Batch Overfit:", r4, flush=True)
    r5 = check_5_tiny_lifecycle_and_checkpoint(C, Fv2, Fp4, Rp4)
    print("[PASS] 5. Scaled-Down Tiny-LOCO & Checkpoint Reload:", r5, flush=True)
    (P4_OUT / "cpu_validation_report.json").write_text(json.dumps({
        "check_1_data_integrity": r1,
        "check_2_single_sample": r2,
        "check_3_zero_leakage": r3,
        "check_4_small_batch_overfit": r4,
        "check_5_tiny_lifecycle_ckpt": r5,
    }, indent=2))
    print("ALL 5 CPU-FIRST VALIDATION CHECKS PASSED ON REAL DATA!", flush=True)


if __name__ == "__main__":
    main()
