"""Unit tests for the O7 single-sample feature extractor (synthetic data, no project data needed)."""
import numpy as np
import pandas as pd

from coexpr.features.extract import FeatureDefinition, singscore, transform


def _ranks(n_genes=200, n_samples=6, seed=0):
    rng = np.random.default_rng(seed)
    x = pd.DataFrame(rng.normal(size=(n_genes, n_samples)),
                     index=[f"G{i}" for i in range(n_genes)], columns=[f"S{j}" for j in range(n_samples)])
    return x.rank(axis=0) / n_genes


def test_singscore_bounds():
    R = _ranks()
    top = R["S0"].sort_values().index[-10:].tolist()
    bottom = R["S0"].sort_values().index[:10].tolist()
    assert abs(singscore(R, top)["S0"] - 0.5) < 1e-12
    assert abs(singscore(R, bottom)["S0"] + 0.5) < 1e-12


def _definition(R):
    genes = R.index.tolist()
    rng = np.random.default_rng(1)
    w = rng.normal(size=30)
    return FeatureDefinition(
        fold="t", universe=genes, hub_sets={"M1": genes[:12], "M2": genes[30:42]},
        hub_fallback={"M1": False, "M2": False},
        coherence={"M1": {"genes": genes[:30], "mu": [0.5] * 30, "sigma": [0.3] * 30,
                          "w": (w / np.linalg.norm(w)).tolist()}},
        baselines={"b": genes[100:111]})


def test_single_sample_equals_batch():
    R = _ranks()
    d = _definition(R)
    F, H = transform(d, R)
    for s in R.columns:
        f1, h1 = transform(d, R[[s]])
        assert np.allclose(f1.loc[s], F.loc[s])
        assert np.allclose(h1.loc[s], H.loc[s])


def test_coherence_range_and_pairs():
    R = _ranks()
    d = _definition(R)
    F, _ = transform(d, R)
    assert ((F.coh_M1 >= 0) & (F.coh_M1 <= 1)).all()
    pairs = d.hub_pairs()
    assert len(pairs) == 12 * 12  # only across-module pairs
