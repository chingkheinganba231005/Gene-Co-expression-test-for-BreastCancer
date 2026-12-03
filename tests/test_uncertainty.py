import numpy as np
import pandas as pd

from coexpr.models.uncertainty import Gate, VennAbers, merge, site_tau


def test_venn_abers_cache_matches_direct_and_is_ordered():
    rng = np.random.default_rng(0)
    s = rng.random(80)
    y = (rng.random(80) < s).astype(int)
    va = VennAbers(s, y)
    x = np.concatenate([rng.random(30), s[:5], [-1.0, 2.0]])   # inside, ties, outside the range
    p0, p1 = va.predict(x)
    direct = np.array([va._at(v) for v in x])
    assert np.allclose(p0, direct[:, 0]) and np.allclose(p1, direct[:, 1])
    assert (p0 <= p1 + 1e-12).all()
    p = merge(p0, p1)
    assert ((p >= p0 - 1e-12) & (p <= p1 + 1e-12)).all()


def test_site_tau_zero_when_studies_agree_and_positive_when_shifted():
    rng = np.random.default_rng(1)
    s = rng.random(600)
    study = np.repeat(["a", "b", "c"], 200)
    y_same = (rng.random(600) < s).astype(int)
    shift = np.select([study == "a", study == "b"], [-1.5, 0.0], 1.5)
    y_shift = (rng.random(600) < 1 / (1 + np.exp(-(np.log(s / (1 - s)) + shift)))).astype(int)
    assert site_tau(s, y_same, study)[0] < site_tau(s, y_shift, study)[0]
    assert site_tau(s, y_shift, study)[0] > 0.5


def test_gate_flags_far_samples():
    rng = np.random.default_rng(2)
    cols = [f"f{i}" for i in range(5)]
    F = pd.DataFrame(rng.normal(size=(300, 5)), columns=cols)
    F["coh_M1"] = rng.uniform(0.1, 0.3, 300)
    sub = np.repeat(["TNBC", "HR+/HER2-"], 150)
    study = np.tile(["a", "b", "c"], 100)
    g = Gate(cols).fit(F, sub, study)
    new = pd.DataFrame([[0.0] * 5 + [0.2], [8.0] * 5 + [0.2], [0.0] * 5 + [0.0]], columns=cols + ["coh_M1"])
    out = g.score(new, np.array(["TNBC"] * 3))
    assert out.withheld.tolist() == [False, True, True]
    assert out.withheld_ood.tolist() == [False, True, False]
