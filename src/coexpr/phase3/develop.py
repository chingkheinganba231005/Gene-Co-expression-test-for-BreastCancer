"""P3.4: model v2 development, leave-one-cohort-out over the 24 v2 cohorts (docs/P3_model_protocol.md).

Usage:
    python -m coexpr.phase3.develop [--cands V0,V1,V2] [--n-boot 2000] [--jobs 3]
"""
from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression

from coexpr.evaluate.benchmark import auc_strat, ci
from coexpr.phase3.cohorts import CUR, OUT, ROOT

SEED, SCALE = 2026, 10.0
CS = np.logspace(-3, 2, 11)
COV0 = ["no_taxane", "her2_no_antiher2"]
COV1 = COV0 + ["platinum", "immunotherapy", "her2_dual", "her2_tdm1"]
H2 = ["her2amp|HER2+", "er|HER2+"]
CLIN = ["cT", "cN", "grade", "age"]


def modules() -> list[str]:
    p = OUT / "network_v2_features.json"
    return json.loads(p.read_text())["stable"] if p.exists() else []


def cands() -> dict:
    return {"V0": (["prolif", "immune"], COV0), "V1": (["prolif", "immune"], COV1),
            "V2": (["prolif", "immune"] + H2, COV1), "V3": (["prolif", "immune"] + H2 + modules(), COV1),
            # secondary (not a candidate): clinical factors only, for the target-decision comparison
            "K2": (CLIN, COV1)}


# ------------------------------------------------------------------ data
def load() -> tuple[pd.DataFrame, pd.DataFrame]:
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
    F = pd.read_parquet(OUT / "features_v2.parquet")
    mf = OUT / "network_v2_hubscores.parquet"
    if mf.exists():
        F = F.join(pd.read_parquet(mf))
    F = F.loc[C.index]
    Fc = F - F.groupby(C.stratum.to_numpy()).transform("mean")         # within cohort x subtype centring
    K = C[CLIN].astype(float)
    Kc = (K - K.groupby(C.stratum.to_numpy()).transform("mean")).fillna(0.0)   # missing -> stratum mean (0)
    Fc = Fc.join(Kc)
    for f in ["her2amp", "er"]:
        Fc[f"{f}|HER2+"] = Fc[f] * (C.subtype == "HER2+").to_numpy()
    return C, Fc


# ------------------------------------------------------------------ model
class Model:
    def fit(self, X, cov, strata, y, C):
        self.sd = X.std(ddof=0).replace(0, 1.0)
        D = pd.get_dummies(strata, dtype=float)
        M = np.hstack([D.to_numpy() * SCALE, cov.to_numpy() * SCALE, (X / self.sd).to_numpy()])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            est = LogisticRegression(C=C, solver="lbfgs", fit_intercept=False, max_iter=5000).fit(M, y)
        k, nc = D.shape[1], cov.shape[1]
        self.b_strata = pd.Series(est.coef_[0][:k] * SCALE, index=D.columns)
        self.b_cov = pd.Series(est.coef_[0][k:k + nc] * SCALE, index=cov.columns)
        self.w = pd.Series(est.coef_[0][k + nc:] / self.sd.to_numpy(), index=X.columns)
        return self

    def lp(self, X, cov):
        return X[self.w.index].to_numpy() @ self.w.to_numpy() + cov[self.b_cov.index].to_numpy() @ self.b_cov.to_numpy()


def ws(y, p, s) -> float:
    return auc_strat(np.asarray(y), np.asarray(p), np.asarray(s))


def tune(C, X, covs, idx):
    pos = pd.Series(np.arange(len(idx)), index=idx)
    pred = np.zeros((len(CS), len(idx)))
    for k in C.cohort.loc[idx].unique():
        tr, te = idx[C.cohort.loc[idx] != k], idx[C.cohort.loc[idx] == k]
        for i, c in enumerate(CS):
            m = Model().fit(X.loc[tr], C.loc[tr, covs], C.stratum.loc[tr], C.label.loc[tr].to_numpy(), c)
            pred[i, pos.loc[te].to_numpy()] = m.lp(X.loc[te], C.loc[te, covs])
    score = [round(ws(C.label.loc[idx], p, C.stratum.loc[idx]), 9) for p in pred]
    return float(CS[int(np.argmax(score))])


def fold(C, X, covs, k):
    tr, te = C.index[C.cohort != k], C.index[C.cohort == k]
    c = tune(C, X, covs, tr)
    m = Model().fit(X.loc[tr], C.loc[tr, covs], C.stratum.loc[tr], C.label.loc[tr].to_numpy(), c)
    return pd.Series(m.lp(X.loc[te], C.loc[te, covs]), index=te), c


def loco(C, Fc, cand, jobs):
    feats, covs = cands()[cand]
    X = Fc[feats]
    res = Parallel(n_jobs=jobs)(delayed(fold)(C, X, covs, k) for k in sorted(C.cohort.unique()))
    return pd.concat([r[0] for r in res]).loc[C.index], {k: r[1] for k, r in zip(sorted(C.cohort.unique()), res)}


def boot_idx(C, n, seed=SEED):
    rng = np.random.default_rng(seed)
    groups = [np.flatnonzero(m) for _, m in pd.get_dummies(C.stratum + "|" + C.label.astype(str)).items()]
    for _ in range(n):
        yield np.concatenate([rng.choice(g, len(g), replace=True) for g in groups])


def delta(C, a, b, n_boot, mask=None):
    d = C if mask is None else C[mask]
    pa, pb = a.loc[d.index].to_numpy(), b.loc[d.index].to_numpy()
    y, s = d.label.to_numpy(), d.stratum.to_numpy()
    est = ws(y, pb, s) - ws(y, pa, s)
    lo, hi = ci([ws(y[i], pb[i], s[i]) - ws(y[i], pa[i], s[i]) for i in boot_idx(d, n_boot)])
    return {"estimate": est, "ci_low": lo, "ci_high": hi, "base": ws(y, pa, s), "new": ws(y, pb, s), "n": len(d)}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cands", default="V0,V1,V2")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    C, Fc = load()
    predf = CUR / "p3_loco_predictions.tsv"
    P = pd.read_csv(predf, sep="\t", dtype={"sample": str}).set_index("sample") if predf.exists() else pd.DataFrame(index=C.index)
    tuned = {}
    for cand in a.cands.split(","):
        P[cand], tuned[cand] = loco(C, Fc, cand, a.jobs)
        print(cand, "AUROC_ws", round(ws(C.label, P[cand], C.stratum), 4), flush=True)
    P = P.loc[C.index]
    P[["cohort", "subtype", "stratum", "label"]] = C[["cohort", "subtype", "stratum", "label"]]
    P.to_csv(predf, sep="\t")
    tf = OUT / "p3_tuned_C.json"
    prev = json.loads(tf.read_text()) if tf.exists() else {}
    tf.write_text(json.dumps({**prev, **tuned}, indent=1))  # keep earlier candidates' tuning


if __name__ == "__main__":
    main()
