"""Unit tests for O8 building blocks on synthetic data."""
import numpy as np
import pandas as pd

from coexpr.features.extract import FeatureDefinition
from coexpr.models import train as T


def _fold(n=120, seed=0):
    rng = np.random.default_rng(seed)
    genes = [f"G{i}" for i in range(8)]
    gsm = pd.Index([f"S{i}" for i in range(n)])
    y = rng.integers(0, 2, n)
    sub = np.where(np.arange(n) < n // 2, "TNBC", "HR+/HER2-")
    H = pd.DataFrame(rng.random((n, 8)), index=gsm, columns=genes)
    H["G0"] = H["G1"] + np.where(y == 1, 0.3, -0.3)            # G0>G1 marks resistance in both subtypes
    H["G2"] = H["G3"] + np.where(sub == "TNBC", 0.5, -0.5)      # G2>G3 marks subtype only
    defn = FeatureDefinition(fold="t", universe=genes,
                             hub_sets={"M1": ["G0", "G2", "G4", "G6"], "M2": ["G1", "G3", "G5", "G7"]},
                             hub_fallback={"M1": False, "M2": False})
    F = pd.DataFrame({"prolif": rng.random(n), "immune": rng.random(n)}, index=gsm)
    smp = pd.DataFrame({"gsm": gsm, "gse": "X", "subtype": sub, "set": "in_fold", "label": y}, index=gsm)
    return T.FoldData("t", defn, F, H, smp), gsm, y


def test_pairs_disjoint_and_within_subtype():
    fd, gsm, y = _fold()
    pairs = T.select_pairs(fd, gsm, y)
    genes = [g for p in pairs for g in p]
    assert len(genes) == len(set(genes))            # no gene reused
    assert pairs[0] == ("G0", "G1")                 # the outcome pair ranks first
    assert ("G2", "G3") not in pairs[:1]            # the subtype-only pair does not


def test_subtype_dummy_is_nearly_unpenalized():
    fd, gsm, y = _fold(n=400, seed=1)
    y = (fd.smp.subtype == "HR+/HER2-").astype(int).to_numpy()   # outcome = subtype
    X = T.design(fd, gsm, "R1", [])
    fit = T.Fitted("enet", {"l1_ratio": 1.0, "C": 0.01}, []).fit(X, y)
    coef = dict(zip(fit.cols, fit.est.coef_[0]))
    assert coef["sub_HR+/HER2-"] != 0               # survives a penalty that zeroes the others
    assert coef["prolif"] == 0 and coef["immune"] == 0
