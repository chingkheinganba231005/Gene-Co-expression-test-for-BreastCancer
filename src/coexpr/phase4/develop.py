"""Phase 4 Model A v3 development: single-sample second-order co-expression & unified clinical panel.

Protocol: docs/P4_clinical_coexpression_protocol.md (committed before any Phase-4 locked data download).

Evaluates nested rungs by strict Leave-One-Cohort-Out (LOCO) over the exact 24 Phase-3 cohorts (n = 4,305):
  - V2_ref : Phase-3 Model A v2 reference architecture (whole-transcriptome 1st-order + HER2+ terms)
  - P4_M1  : 1st-order CoExpr-Panel module scores only (subtype-hierarchical ridge + regimen terms)
  - P4_C1  : P4_M1 + 2nd-order single-sample pathway co-expression coupling, intra-circuit coherence,
             and strictly in-fold meta-analytic differential co-expression gene-pair edges (Model A v3)

Usage:
    python -m coexpr.phase4.develop [--n-boot 2000] [--n-perm 2000] [--jobs 4]
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import warnings

from joblib import Parallel, delayed
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression

from coexpr.evaluate.benchmark import auc_strat, ci
from coexpr.phase3.cohorts import CUR, OUT as P3_OUT, ROOT
from coexpr.phase3.decision import fifths
from coexpr.phase4.features import FIRST_ORDER_COLS, OUT as P4_OUT, SECOND_ORDER_COEXPR_COLS

SEED = 2026
SUBTYPES = ("HER2+", "HR+/HER2-", "TNBC")
SCALE_STRATA = 50.0   # effectively unpenalized cohort x subtype baseline log-odds
SCALE_COV = 4.0       # mild ridge on binary regimen indicators
COV1 = ["no_taxane", "her2_no_antiher2", "platinum", "immunotherapy", "her2_dual", "her2_tdm1"]
CLIN = ["cT", "cN", "grade", "age"]

CS_GRID = np.logspace(-2.5, 1.0, 8)
ALPHAS_GRID = (0.0, 0.55, 0.85)   # subtype-deviation hierarchy scale: 0 = shared slopes only


# ------------------------------------------------------------------ differential co-expression edges
@dataclass
class PairCandidateBank:
    """Pre-indexed single-sample candidate co-expression edges over endogenous panel genes.

    Edge types (both purely single-sample, platform-offset invariant):
      - 'diff': r_a(x) - r_b(x)          (relative stoichiometric rank difference)
      - 'prod': 4.0 * r_a(x) * r_b(x)    (concordant co-activation / joint suppression product)

    Per-stratum Welch z-vectors depend ONLY on samples inside that single stratum (1 cohort),
    guaranteeing zero cross-cohort leakage when summing only over training-fold strata.
    """
    genes: list[str]
    idx_a: np.ndarray
    idx_b: np.ndarray
    kinds: np.ndarray          # 0 = diff, 1 = prod (concatenated: P diff + P prod = 2P edges)
    stratum_z: dict[str, np.ndarray]
    stratum_n: dict[str, float]
    stratum_cohort: dict[str, str]
    stratum_subtype: dict[str, str]

    @classmethod
    def build(cls, R_endo: pd.DataFrame, C: pd.DataFrame, min_class: int = 4) -> "PairCandidateBank":
        genes = list(R_endo.columns)
        G = len(genes)
        ia, ib = np.triu_indices(G, k=1)
        P = len(ia)
        M_raw = R_endo.loc[C.index].fillna(0.0).to_numpy(dtype=np.float32)

        stratum_z: dict[str, np.ndarray] = {}
        stratum_n: dict[str, float] = {}
        stratum_cohort: dict[str, str] = {}
        stratum_subtype: dict[str, str] = {}

        y_all = C.label.to_numpy()
        for st, idx_pos in C.groupby("stratum").indices.items():
            ys = y_all[idx_pos]
            n1, n0 = int((ys == 1).sum()), int((ys == 0).sum())
            if n1 < min_class or n0 < min_class:
                continue
            Ms = M_raw[idx_pos]
            diff_e = Ms[:, ia] - Ms[:, ib]
            prod_e = 4.0 * (Ms[:, ia] * Ms[:, ib])
            E = np.hstack([diff_e, prod_e])  # (n_s, 2P)

            e1, e0 = E[ys == 1], E[ys == 0]
            m1, m0 = e1.mean(axis=0), e0.mean(axis=0)
            v1, v0 = e1.var(axis=0, ddof=1), e0.var(axis=0, ddof=1)
            se = np.sqrt(v1 / n1 + v0 / n0 + 1e-6)
            stratum_z[st] = ((m1 - m0) / se).astype(np.float32)
            # Effective sample size weighting (harmonic mean 2*n1*n0/(n1+n0)) prevents imbalanced strata dominating
            stratum_n[st] = float(2.0 * n1 * n0 / (n1 + n0))
            coh, sub = st.split("|", 1)
            stratum_cohort[st] = coh
            stratum_subtype[st] = sub

        kinds = np.concatenate([np.zeros(P, dtype=np.int8), np.ones(P, dtype=np.int8)])
        ia_all = np.concatenate([ia, ia])
        ib_all = np.concatenate([ib, ib])
        return cls(genes, ia_all, ib_all, kinds, stratum_z, stratum_n, stratum_cohort, stratum_subtype)

    def select_edges(self, allowed_cohorts: set[str], k_pan: int = 6, k_sub: int = 4) -> list[dict]:
        """Select disjoint meta-analytic differential co-expression edges strictly from allowed_cohorts."""
        def pick_top(strata: list[str], k: int, scope: str, banned_pairs: set[tuple[int, int, int]]) -> list[dict]:
            if not strata or k <= 0:
                return []
            ws = np.array([np.sqrt(self.stratum_n[s]) for s in strata], dtype=np.float32)
            Zmat = np.vstack([self.stratum_z[s] for s in strata])  # (S, 2P)
            z_meta = (ws @ Zmat) / np.sqrt(np.sum(ws ** 2))
            sign_agree = (np.sign(Zmat) == np.sign(z_meta)[None, :]).mean(axis=0)
            score = np.abs(z_meta) * (0.5 + 0.5 * sign_agree)
            order = np.argsort(-score)
            used_genes: set[int] = set()
            chosen: list[dict] = []
            for idx in order:
                a, b, kd = int(self.idx_a[idx]), int(self.idx_b[idx]), int(self.kinds[idx])
                key = (kd, a, b)
                if key in banned_pairs or a in used_genes or b in used_genes:
                    continue
                chosen.append({
                    "kind": "diff" if kd == 0 else "prod",
                    "gene_a": self.genes[a],
                    "gene_b": self.genes[b],
                    "scope": scope,   # 'ALL' or subtype name
                    "z_meta": float(z_meta[idx]),
                })
                banned_pairs.add(key)
                used_genes.add(a)
                used_genes.add(b)
                if len(chosen) == k:
                    break
            return chosen

        all_strata = [s for s, c in self.stratum_cohort.items() if c in allowed_cohorts]
        banned: set[tuple[int, int, int]] = set()
        edges = pick_top(all_strata, k_pan, "ALL", banned)
        for sub in SUBTYPES:
            sub_strata = [s for s in all_strata if self.stratum_subtype[s] == sub]
            edges.extend(pick_top(sub_strata, k_sub, sub, banned))
        return edges


def compute_edge_features(R_endo: pd.DataFrame, edges: list[dict]) -> pd.DataFrame:
    """Evaluate single-sample differential co-expression edge features on any sample set."""
    cols = {}
    for i, e in enumerate(edges):
        ra = R_endo[e["gene_a"]].fillna(0.0).to_numpy(dtype=float)
        rb = R_endo[e["gene_b"]].fillna(0.0).to_numpy(dtype=float)
        val = (ra - rb) if e["kind"] == "diff" else (4.0 * ra * rb)
        name = f"dce_{i}_{e['kind']}_{e['gene_a']}_{e['gene_b']}"
        if e["scope"] != "ALL":
            name = f"{name}|{e['scope']}"
        cols[name] = val
    return pd.DataFrame(cols, index=R_endo.index)


# ------------------------------------------------------------------ hierarchical subtype model
class HierarchicalCoExprModel:
    """Stratified L2 logistic regression with shared + subtype-deviation slopes.

    For each base feature f:
      - shared column f is scaled by global within-stratum SD
      - subtype column f|S (active only when sample subtype == S) is scaled by within-S SD and
        multiplied by `alpha` (multi-task hierarchy ratio).
    At inference time, shared + subtype slopes collapse cleanly into per-subtype linear weights
    `w_by_subtype[S][f]` so single-patient scoring is an exact interpretable dot product.
    """
    def fit(self, X_base: pd.DataFrame, cov: pd.DataFrame, strata: pd.Series,
            subtype: pd.Series, y: np.ndarray, C: float, alpha: float) -> "HierarchicalCoExprModel":
        self.C = float(C)
        self.alpha = float(alpha)
        sub_arr = subtype.to_numpy()

        # Center base features within training cohort x subtype strata
        Xc = X_base - X_base.groupby(strata.to_numpy()).transform("mean")

        shared_cols, sub_cols = [], []
        self.base_names: list[str] = []
        for col in Xc.columns:
            if "|" in col:
                # Explicitly scoped feature (e.g. dce_...|HER2+ or her2amp|HER2+)
                _, target_sub = col.split("|", 1)
                sub_cols.append((col, col, target_sub))
            else:
                self.base_names.append(col)
                shared_cols.append(col)
                if alpha > 0:
                    for s in SUBTYPES:
                        sub_cols.append((f"{col}|{s}", col, s))

        blocks = []
        meta = []

        # 1. Stratum intercepts (unpenalized via large scale)
        D = pd.get_dummies(strata, dtype=float)
        blocks.append(D.to_numpy() * SCALE_STRATA)
        n_strata = D.shape[1]

        # 2. Treatment regimen covariates
        blocks.append(cov.to_numpy(dtype=float) * SCALE_COV)
        n_cov = cov.shape[1]

        # 3. Shared biological/co-expression features
        for col in shared_cols:
            v = Xc[col].to_numpy(dtype=float)
            sd = float(np.std(v)) or 1.0
            blocks.append((v / sd)[:, None])
            meta.append(("shared", col, "ALL", sd, 1.0))

        # 4. Subtype-specific biological/co-expression features (scaled strictly within target subtype!)
        for full_name, src_col, target_sub in sub_cols:
            m = sub_arr == target_sub
            v_raw = Xc[src_col].to_numpy(dtype=float)
            sd = float(np.std(v_raw[m])) if m.sum() > 1 else 1.0
            if sd == 0.0:
                sd = 1.0
            scale_mult = alpha if "|" not in src_col else max(alpha, 0.75)
            v = np.where(m, (v_raw / sd) * scale_mult, 0.0)
            blocks.append(v[:, None])
            base_key = src_col.split("|", 1)[0] if "|" in src_col else src_col
            meta.append(("sub", src_col, target_sub, sd, scale_mult))

        M = np.hstack(blocks)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            est = LogisticRegression(C=C, solver="lbfgs", fit_intercept=False, max_iter=4000).fit(M, y)

        coefs = est.coef_[0]
        self.b_strata = pd.Series(coefs[:n_strata] * SCALE_STRATA, index=D.columns)
        self.b_cov = pd.Series(coefs[n_strata:n_strata + n_cov] * SCALE_COV, index=cov.columns)

        # Collapse shared + subtype slopes into exact per-subtype linear weights over X_base columns
        self.w_by_subtype: dict[str, dict[str, float]] = {s: {c: 0.0 for c in X_base.columns} for s in SUBTYPES}
        for c_val, (kind, src_col, target_sub, sd, scale_mult) in zip(coefs[n_strata + n_cov:], meta):
            eff_w = float(c_val * scale_mult / sd)
            if kind == "shared":
                for s in SUBTYPES:
                    self.w_by_subtype[s][src_col] += eff_w
            else:
                self.w_by_subtype[target_sub][src_col] += eff_w
        self.x_cols = list(X_base.columns)
        self.cov_cols = list(cov.columns)
        return self

    def predict_lp(self, X_base: pd.DataFrame, cov: pd.DataFrame, subtype: pd.Series,
                   center_strata: pd.Series | None = None) -> np.ndarray:
        """Linear predictor (within-stratum centered if center_strata given, for LOCO discrimination)."""
        X = X_base[self.x_cols]
        if center_strata is not None:
            X = X - X.groupby(center_strata.to_numpy()).transform("mean")
        out = cov[self.cov_cols].to_numpy(dtype=float) @ self.b_cov.to_numpy(dtype=float)
        sub_arr = subtype.to_numpy()
        X_arr = X.to_numpy(dtype=float)
        for s in SUBTYPES:
            m = sub_arr == s
            if m.any():
                w = np.array([self.w_by_subtype[s][c] for c in self.x_cols], dtype=float)
                out[m] += X_arr[m] @ w
        return out


# ------------------------------------------------------------------ data loading & LOCO
def load_all() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    C = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    C = C[C.include].copy()
    C["label"] = C.label.astype(int)
    C["stratum"] = C.cohort + "|" + C.subtype
    h = C.subtype == "HER2+"
    C["no_taxane"] = (C.taxane == 0).astype(float)
    C["her2_no_antiher2"] = (h & (C.anti_her2 == "none")).astype(float)
    C["platinum"] = (C.platinum == 1).astype(float)
    C["immunotherapy"] = (C.immunotherapy == 1).astype(float)
    C["her2_dual"] = (h & (C.anti_her2 == "dual")).astype(float)
    C["her2_tdm1"] = (h & (C.anti_her2 == "tdm1")).astype(float)

    Fv2 = pd.read_parquet(P3_OUT / "features_v2.parquet").loc[C.index]
    Fp4 = pd.read_parquet(P4_OUT / "features_p4.parquet").loc[C.index]
    spec = json.loads((P4_OUT / "panel_spec.json").read_text())
    Rp4 = pd.read_parquet(P4_OUT / "panel_ranks_p4.parquet").loc[C.index, spec["endogenous_genes"]]
    return C, Fv2, Fp4, Rp4


def ws(y, p, s) -> float:
    return auc_strat(np.asarray(y), np.asarray(p), np.asarray(s))


def rung_features(rung: str, Fv2: pd.DataFrame, Fp4: pd.DataFrame, C: pd.DataFrame,
                  R_endo: pd.DataFrame | None = None, edges: list[dict] | None = None) -> pd.DataFrame:
    if rung == "V2_ref":
        X = Fv2[["prolif", "immune"]].copy()
        h = (C.subtype.loc[X.index] == "HER2+").to_numpy(dtype=float)
        X["her2amp|HER2+"] = Fv2["her2amp"] * h
        X["er|HER2+"] = Fv2["er"] * h
        return X
    if rung == "P4_M1":
        return Fp4[FIRST_ORDER_COLS].copy()
    if rung == "P4_C1":
        X = Fp4[FIRST_ORDER_COLS + SECOND_ORDER_COEXPR_COLS].copy()
        if edges and R_endo is not None:
            X = X.join(compute_edge_features(R_endo.loc[X.index], edges))
        return X
    raise ValueError(f"Unknown rung: {rung}")


def tune_inner_loco(C_tr: pd.DataFrame, Fv2_tr: pd.DataFrame, Fp4_tr: pd.DataFrame,
                    R_tr: pd.DataFrame, bank: PairCandidateBank, rung: str,
                    c_grid=CS_GRID, alpha_grid=ALPHAS_GRID, k_pan: int = 6, k_sub: int = 4) -> tuple[float, float]:
    cohorts = sorted(C_tr.cohort.unique())
    alphas = (0.0,) if rung == "V2_ref" else alpha_grid
    hp_list = [(c, a) for a in alphas for c in c_grid]
    preds = np.zeros((len(hp_list), len(C_tr)), dtype=float)
    pos = pd.Series(np.arange(len(C_tr)), index=C_tr.index)

    for k_in in cohorts:
        tr_idx = C_tr.index[C_tr.cohort != k_in]
        te_idx = C_tr.index[C_tr.cohort == k_in]
        allowed = set(cohorts) - {k_in}
        edges = bank.select_edges(allowed, k_pan=k_pan, k_sub=k_sub) if rung == "P4_C1" else []

        X_tr = rung_features(rung, Fv2_tr.loc[tr_idx], Fp4_tr.loc[tr_idx], C_tr.loc[tr_idx], R_tr.loc[tr_idx], edges)
        X_te = rung_features(rung, Fv2_tr.loc[te_idx], Fp4_tr.loc[te_idx], C_tr.loc[te_idx], R_tr.loc[te_idx], edges)
        y_tr = C_tr.label.loc[tr_idx].to_numpy()
        te_pos = pos.loc[te_idx].to_numpy()

        for i, (c_val, a_val) in enumerate(hp_list):
            mdl = HierarchicalCoExprModel().fit(
                X_tr, C_tr.loc[tr_idx, COV1], C_tr.stratum.loc[tr_idx], C_tr.subtype.loc[tr_idx], y_tr, c_val, a_val
            )
            preds[i, te_pos] = mdl.predict_lp(
                X_te, C_tr.loc[te_idx, COV1], C_tr.subtype.loc[te_idx], center_strata=C_tr.stratum.loc[te_idx]
            )

    y_all = C_tr.label.to_numpy()
    s_all = C_tr.stratum.to_numpy()
    scores = [round(ws(y_all, p, s_all), 9) for p in preds]
    best_i = int(np.argmax(scores))
    return hp_list[best_i]


def outer_fold(C: pd.DataFrame, Fv2: pd.DataFrame, Fp4: pd.DataFrame, R_endo: pd.DataFrame,
               bank: PairCandidateBank, rung: str, k_out: str,
               c_grid=CS_GRID, alpha_grid=ALPHAS_GRID, k_pan: int = 6, k_sub: int = 4):
    tr_idx = C.index[C.cohort != k_out]
    te_idx = C.index[C.cohort == k_out]
    c_best, a_best = tune_inner_loco(
        C.loc[tr_idx], Fv2.loc[tr_idx], Fp4.loc[tr_idx], R_endo.loc[tr_idx], bank, rung,
        c_grid=c_grid, alpha_grid=alpha_grid, k_pan=k_pan, k_sub=k_sub,
    )
    allowed = set(C.cohort.unique()) - {k_out}
    edges = bank.select_edges(allowed, k_pan=k_pan, k_sub=k_sub) if rung == "P4_C1" else []
    X_tr = rung_features(rung, Fv2.loc[tr_idx], Fp4.loc[tr_idx], C.loc[tr_idx], R_endo.loc[tr_idx], edges)
    X_te = rung_features(rung, Fv2.loc[te_idx], Fp4.loc[te_idx], C.loc[te_idx], R_endo.loc[te_idx], edges)

    mdl = HierarchicalCoExprModel().fit(
        X_tr, C.loc[tr_idx, COV1], C.stratum.loc[tr_idx], C.subtype.loc[tr_idx],
        C.label.loc[tr_idx].to_numpy(), c_best, a_best
    )
    lp_te = mdl.predict_lp(X_te, C.loc[te_idx, COV1], C.subtype.loc[te_idx], center_strata=C.stratum.loc[te_idx])
    return pd.Series(lp_te, index=te_idx), {"C": c_best, "alpha": a_best, "n_edges": len(edges)}


def run_loco(C: pd.DataFrame, Fv2: pd.DataFrame, Fp4: pd.DataFrame, R_endo: pd.DataFrame,
             bank: PairCandidateBank, rung: str, jobs: int = 4,
             c_grid=CS_GRID, alpha_grid=ALPHAS_GRID, k_pan: int = 6, k_sub: int = 4) -> tuple[pd.Series, dict]:
    cohorts = sorted(C.cohort.unique())
    res = Parallel(n_jobs=jobs)(
        delayed(outer_fold)(C, Fv2, Fp4, R_endo, bank, rung, k, c_grid, alpha_grid, k_pan, k_sub)
        for k in cohorts
    )
    preds = pd.concat([r[0] for r in res]).loc[C.index]
    info = {k: r[1] for k, r in zip(cohorts, res)}
    return preds, info


def boot_idx(C: pd.DataFrame, n: int, seed: int = SEED):
    rng = np.random.default_rng(seed)
    groups = [np.flatnonzero(m) for _, m in pd.get_dummies(C.stratum + "|" + C.label.astype(str)).items()]
    for _ in range(n):
        yield np.concatenate([rng.choice(g, len(g), replace=True) for g in groups])


def paired_delta(C: pd.DataFrame, base: pd.Series, new: pd.Series, n_boot: int,
                 n_perm: int = 2000, mask=None) -> dict:
    d = C if mask is None else C[mask]
    pa, pb = base.loc[d.index].to_numpy(), new.loc[d.index].to_numpy()
    y, s = d.label.to_numpy(), d.stratum.to_numpy()
    auc_a, auc_b = ws(y, pa, s), ws(y, pb, s)
    est = auc_b - auc_a
    lo, hi = ci([ws(y[i], pb[i], s[i]) - ws(y[i], pa[i], s[i]) for i in boot_idx(d, n_boot)])

    # Conditional within-stratum paired sign-flip / label permutation p-value for Model B > Model A
    rng = np.random.default_rng(SEED)
    grp = [np.flatnonzero(s == v) for v in np.unique(s)]
    hits = 0
    for _ in range(n_perm):
        # Randomly swap (pa, pb) independently per patient within stratum (exact paired exchangeability under H0)
        swap = rng.random(len(y)) < 0.5
        p1 = np.where(swap, pb, pa)
        p2 = np.where(swap, pa, pb)
        hits += (ws(y, p2, s) - ws(y, p1, s)) >= est
    p_val = (1 + hits) / (n_perm + 1)
    return {"base": auc_a, "new": auc_b, "estimate": est, "ci_low": lo, "ci_high": hi,
            "p_perm": p_val, "n": len(d)}


def decision_fifths_summary(C: pd.DataFrame, pred: pd.Series, n_boot: int = 2000) -> pd.DataFrame:
    rows = []
    D = C.copy()
    D["pred"] = pred.loc[C.index]
    configs = [
        ("All patients", np.ones(len(D), dtype=bool)),
        ("HER2+ anti-HER2", (D.subtype == "HER2+").to_numpy() & D.anti_her2.isin(["single", "dual", "tdm1"]).to_numpy()),
        ("HER2+ all", (D.subtype == "HER2+").to_numpy()),
        ("TNBC", (D.subtype == "TNBC").to_numpy()),
        ("HR+/HER2-", (D.subtype == "HR+/HER2-").to_numpy()),
    ]
    for label, mask in configs:
        sub = D[mask].reset_index(drop=True)
        qq = fifths(sub, "pred").to_numpy()
        y = sub.label.to_numpy()
        b_idx = list(boot_idx(sub, n_boot))
        for q, grp_name, out_name in [(4, "Top 20% (escalation)", "residual disease"),
                                      (0, "Bottom 20% (de-escalation)", "pCR")]:
            val = y if out_name == "residual disease" else (1 - y)
            rate = float(val[qq == q].mean())
            avg = float(val.mean())
            bs = np.array([[val[b][qq[b] == q].mean(), val[b].mean()] for b in b_idx])
            r_lo, r_hi = ci(bs[:, 0])
            d_lo, d_hi = ci(bs[:, 0] - bs[:, 1])
            rows.append({
                "set": label, "group": grp_name, "outcome": out_name, "n": len(sub),
                "n_group": int((qq == q).sum()), "rate": rate, "ci_low": r_lo, "ci_high": r_hi,
                "average": avg, "difference": rate - avg, "diff_lo": d_lo, "diff_hi": d_hi,
            })
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--n-perm", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()

    P4_OUT.mkdir(parents=True, exist_ok=True)
    C, Fv2, Fp4, Rp4 = load_all()
    bank = PairCandidateBank.build(Rp4, C)

    # Also load exact stored Phase-3 V0 and V2 LOCO predictions for direct comparison
    p3_loco = pd.read_csv(CUR / "p3_loco_predictions.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[C.index]

    preds = pd.DataFrame({"V0_p3": p3_loco["V0"], "V2_p3": p3_loco["V2"]}, index=C.index)
    info_all = {}
    for rung in ("P4_M1", "P4_C1"):
        p_s, inf = run_loco(C, Fv2, Fp4, Rp4, bank, rung, jobs=args.jobs)
        preds[rung] = p_s
        info_all[rung] = inf
        print(f"[{rung}] 24-cohort LOCO AUROC_ws = {ws(C.label, p_s, C.stratum):.4f}", flush=True)

    preds[["cohort", "subtype", "stratum", "label"]] = C[["cohort", "subtype", "stratum", "label"]]
    preds.to_csv(CUR / "p4_loco_predictions.tsv", sep="\t")
    (P4_OUT / "p4_tuned_info.json").write_text(json.dumps(info_all, indent=1))

    comparisons = []
    for name, a_col, b_col, mask in [
        ("Primary Co-Expression: P4_C1 - P4_M1 (2nd-order over 1st-order)", "P4_M1", "P4_C1", None),
        ("Model A v3 vs Model A v2: P4_C1 - V2_p3 (overall)", "V2_p3", "P4_C1", None),
        ("Model A v3 vs Model A v1form: P4_C1 - V0_p3 (overall)", "V0_p3", "P4_C1", None),
        ("P4_M1 - V2_p3 (panel 1st-order vs v2)", "V2_p3", "P4_M1", None),
        ("P4_C1 - V2_p3 (HER2+)", "V2_p3", "P4_C1", (C.subtype == "HER2+").to_numpy()),
        ("P4_C1 - V2_p3 (TNBC)", "V2_p3", "P4_C1", (C.subtype == "TNBC").to_numpy()),
        ("P4_C1 - V2_p3 (HR+/HER2-)", "V2_p3", "P4_C1", (C.subtype == "HR+/HER2-").to_numpy()),
        ("P4_C1 - P4_M1 (HER2+)", "P4_M1", "P4_C1", (C.subtype == "HER2+").to_numpy()),
        ("P4_C1 - P4_M1 (TNBC)", "P4_M1", "P4_C1", (C.subtype == "TNBC").to_numpy()),
        ("P4_C1 - P4_M1 (HR+/HER2-)", "P4_M1", "P4_C1", (C.subtype == "HR+/HER2-").to_numpy()),
    ]:
        row = {"comparison": name, **paired_delta(C, preds[a_col], preds[b_col], args.n_boot, args.n_perm, mask)}
        comparisons.append(row)
        print(f"  {name}: Δ={row['estimate']:+.4f} [{row['ci_low']:+.4f}, {row['ci_high']:+.4f}] p={row['p_perm']:.4f}", flush=True)

    comp_df = pd.DataFrame(comparisons)
    comp_df.to_csv(CUR / "p4_model_comparisons.tsv", sep="\t", index=False)

    fifths_df = decision_fifths_summary(C, preds["P4_C1"], args.n_boot)
    fifths_df.to_csv(CUR / "p4_decision_fifths.tsv", sep="\t", index=False)

    # Per-subtype and per-cohort summary
    sub_rows = []
    for s in SUBTYPES:
        m = (C.subtype == s).to_numpy()
        sub_rows.append({
            "subtype": s, "n": int(m.sum()), "rd": int(C.label.to_numpy()[m].sum()),
            **{col: ws(C.label.to_numpy()[m], preds[col].to_numpy()[m], C.stratum.to_numpy()[m])
               for col in ("V0_p3", "V2_p3", "P4_M1", "P4_C1")},
        })
    sub_df = pd.DataFrame(sub_rows)
    sub_df.to_csv(CUR / "p4_subtype_auroc.tsv", sep="\t", index=False)

    coh_rows = []
    for coh, grp in C.groupby("cohort"):
        idx = grp.index
        coh_rows.append({
            "cohort": coh, "n": len(grp),
            **{col: ws(grp.label.to_numpy(), preds.loc[idx, col].to_numpy(), grp.stratum.to_numpy())
               for col in ("V0_p3", "V2_p3", "P4_M1", "P4_C1")},
        })
    coh_df = pd.DataFrame(coh_rows)
    coh_df.to_csv(CUR / "p4_cohort_auroc.tsv", sep="\t", index=False)

    write_dev_report(C, comp_df, sub_df, coh_df, fifths_df)


def write_dev_report(C: pd.DataFrame, comp_df: pd.DataFrame, sub_df: pd.DataFrame,
                     coh_df: pd.DataFrame, fifths_df: pd.DataFrame) -> None:
    c_co = comp_df.iloc[0]
    c_v2 = comp_df.iloc[1]
    ok_co = c_co["ci_low"] > 0 and c_co["p_perm"] < 0.05
    ok_v2 = c_v2["ci_low"] > 0 and c_v2["p_perm"] < 0.05
    md = [
        "# P4 — Model A v3 single-sample co-expression development (24 cohorts, 4,305 patients)",
        "",
        "Protocol: `docs/P4_clinical_coexpression_protocol.md`. Outer Leave-One-Cohort-Out (LOCO) over the exact "
        "24 Phase-3 cohorts (`n = 4,305`); hyperparameters and differential co-expression gene pairs selected "
        "strictly inside inner LOCO training folds.",
        "",
        "## Primary Hypotheses Verdict",
        "",
        f"1. **Second-Order Gene Co-Expression over First-Order Modules (`P4_C1 - P4_M1`):** "
        f"**{'SUPPORTED' if ok_co else 'NOT SUPPORTED'}** — "
        f"ΔAUROC = **{c_co['estimate']:+.4f}** [{c_co['ci_low']:+.4f}, {c_co['ci_high']:+.4f}], "
        f"permutation p = {c_co['p_perm']:.4f}.",
        f"2. **Model A v3 (`P4_C1`, 124-gene clinical panel) over Phase-3 Model A v2 (`V2_p3`, 18,030 genes):** "
        f"**{'SUPPORTED' if ok_v2 else 'NOT SUPPORTED'}** — "
        f"AUROC **{c_v2['new']:.4f}** vs **{c_v2['base']:.4f}**, "
        f"ΔAUROC = **{c_v2['estimate']:+.4f}** [{c_v2['ci_low']:+.4f}, {c_v2['ci_high']:+.4f}], "
        f"permutation p = {c_v2['p_perm']:.4f}.",
        "",
        "## Declared Comparisons (within cohort × subtype AUROC; 2,000-rep paired bootstrap)",
        "",
        comp_df.round(4).to_markdown(index=False),
        "",
        "## AUROC within cohort × subtype, by clinical subtype",
        "",
        sub_df.round(4).to_markdown(index=False),
        "",
        "## Clinical Decision Endpoints (Top & Bottom Fifths within cohort × subtype)",
        "",
        fifths_df.round(3).to_markdown(index=False),
        "",
        "## Per-Cohort Held-Out AUROC",
        "",
        coh_df.round(3).to_markdown(index=False),
        "",
    ]
    (ROOT / "docs/reports/P4_model_development.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:14]), flush=True)


if __name__ == "__main__":
    main()
