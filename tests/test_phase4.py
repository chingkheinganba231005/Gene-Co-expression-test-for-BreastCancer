import numpy as np
import pandas as pd
import pytest

from coexpr.phase4.develop import HierarchicalCoExprModel, PairCandidateBank, compute_edge_features
from coexpr.phase4.features import (
    FIRST_ORDER_COLS,
    SECOND_ORDER_COEXPR_COLS,
    build_panel_spec,
    extract_panel_features,
)


def test_phase4_single_sample_invariance():
    spec = build_panel_spec()
    rng = np.random.default_rng(42)
    genes = spec["panel_genes"]
    X = pd.DataFrame(rng.uniform(4.0, 14.0, size=(len(genes), 6)),
                     index=genes, columns=[f"S{i}" for i in range(6)])
    F_batch, R_batch = extract_panel_features(X, "microarray_log2", spec)
    assert list(F_batch.columns) == FIRST_ORDER_COLS + SECOND_ORDER_COEXPR_COLS
    assert F_batch.isna().sum().sum() == 0

    for col in X.columns:
        F_one, R_one = extract_panel_features(X[[col]], "microarray_log2", spec)
        assert np.allclose(F_one.loc[col].to_numpy(), F_batch.loc[col].to_numpy(), atol=1e-13)
        assert np.allclose(R_one.loc[col].to_numpy(), R_batch.loc[col].to_numpy(), atol=1e-13)


def test_phase4_rnaseq_cpm_vs_raw_counts_rank_identity():
    """Dividing log2(CPM+1) recovered linear CPM by gene length gives identical within-panel ranks to raw counts."""
    spec = build_panel_spec()
    rng = np.random.default_rng(99)
    genes = spec["panel_genes"]
    raw_counts = pd.DataFrame(rng.integers(5, 5000, size=(len(genes), 4)).astype(float),
                              index=genes, columns=[f"P{i}" for i in range(4)])
    # Simulate total library of 1e7 counts
    log2_cpm = np.log2(raw_counts / 1e7 * 1e6 + 1.0)
    F_raw, _ = extract_panel_features(raw_counts, "rnaseq_counts", spec)
    F_cpm, _ = extract_panel_features(log2_cpm, "rnaseq_cpm_log2", spec)
    assert np.allclose(F_raw.to_numpy(), F_cpm.to_numpy(), atol=1e-12)


def test_pair_candidate_bank_zero_cross_cohort_leakage():
    rng = np.random.default_rng(123)
    genes = [f"G{i}" for i in range(15)]
    samples = [f"S{i}" for i in range(60)]
    cohorts = ["C1"] * 20 + ["C2"] * 20 + ["C3"] * 20
    subtypes = ["HER2+", "TNBC"] * 30
    labels = rng.integers(0, 2, size=60)
    R = pd.DataFrame(rng.normal(0, 0.25, size=(60, 15)), index=samples, columns=genes)
    C = pd.DataFrame({"cohort": cohorts, "subtype": subtypes, "label": labels}, index=samples)
    C["stratum"] = C.cohort + "|" + C.subtype

    bank_full = PairCandidateBank.build(R, C, min_class=2)
    edges_full = bank_full.select_edges({"C1", "C2"}, k_pan=2, k_sub=1)

    C_tr = C[C.cohort != "C3"]
    bank_tr = PairCandidateBank.build(R.loc[C_tr.index], C_tr, min_class=2)
    edges_tr = bank_tr.select_edges({"C1", "C2"}, k_pan=2, k_sub=1)

    assert len(edges_full) == len(edges_tr)
    for e1, e2 in zip(edges_full, edges_tr):
        assert (e1["kind"], e1["gene_a"], e1["gene_b"], e1["scope"]) == (
            e2["kind"], e2["gene_a"], e2["gene_b"], e2["scope"]
        )
        assert abs(e1["z_meta"] - e2["z_meta"]) < 1e-6

    Ef = compute_edge_features(R, edges_full)
    assert Ef.shape == (60, len(edges_full))
