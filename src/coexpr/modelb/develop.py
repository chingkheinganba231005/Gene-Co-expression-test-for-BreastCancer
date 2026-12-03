"""Model B development: SCAN-B <-> TCGA swap (docs/MB_protocol.md, B3-B4).

Cox proportional hazards, baseline hazard stratified by cohort x subtype, L2 penalty on
standardised features tuned by 5-fold cross-validation inside the training cohort (C within
subtype). Metric: Harrell's C within subtype of the test cohort, patient-weighted; paired
bootstrap (2,000, within subtype x event) of the difference between candidates.

Usage:
    python -m coexpr.modelb.develop [--n-boot 2000]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data/curation"
OUT = ROOT / "data/processed/mb"
REP = ROOT / "docs/reports"
SEED = 2026
LAMS = np.logspace(-4, 0, 9)
CLIN = ["age", "T", "N", "grade", "chemo", "endocrine", "anti_her2"]
SIG = ["prolif", "immune", "er", "her2amp"]


def modules() -> list[str]:
    p = ROOT / "data/processed/phase3/network_v2_features.json"
    return json.loads(p.read_text())["stable"] if p.exists() else []


def cands() -> dict[str, list[str]]:
    return {"B0": CLIN, "B1": CLIN + SIG, "B2": CLIN + SIG + modules()}


# ------------------------------------------------------------------ data
def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    S = pd.read_csv(CUR / "mb_samples.tsv", sep="\t", index_col=0)
    S = S[S.include].copy()
    S["stratum"] = S.cohort + "|" + S.subtype
    F = pd.read_parquet(OUT / "features.parquet")
    mf = OUT / "network_v2_hubscores.parquet"
    if mf.exists():
        F = F.join(pd.read_parquet(mf))
    X = S[CLIN].astype(float).join(F)
    g = S.stratum.to_numpy()
    Xc = (X - X.groupby(g).transform("mean")).fillna(0.0)   # centred within stratum; missing -> 0
    return S, Xc


# ------------------------------------------------------------------ Cox
def _prep(time, event, strata):
    """Sort by stratum then descending time; return index arrays for risk-set sums."""
    order = np.lexsort((-time, strata))
    return order


def negpl(beta, X, time, event, strata, lam):
    """Negative stratified Breslow partial log-likelihood / n + lam/2 |beta|^2, with gradient."""
    eta = X @ beta
    ll, grad = 0.0, np.zeros_like(beta)
    for s in np.unique(strata):
        m = strata == s
        e, t, d, Z = eta[m], time[m], event[m], X[m]
        o = np.argsort(-t, kind="stable")
        e, t, d, Z = e[o], t[o], d[o], Z[o]
        c = e.max()
        w = np.exp(e - c)
        cw = np.cumsum(w)
        cz = np.cumsum(w[:, None] * Z, axis=0)
        # ties: risk set of a death at time t includes everyone with time >= t
        last = np.searchsorted(-t, -t, side="right") - 1
        R, RZ = cw[last], cz[last]
        dm = d == 1
        ll += np.sum(e[dm] - c - np.log(R[dm]))
        grad += np.sum(Z[dm] - RZ[dm] / R[dm, None], axis=0)
    n = len(time)
    return -ll / n + 0.5 * lam * beta @ beta, -grad / n + lam * beta


class Cox:
    def fit(self, X: pd.DataFrame, time, event, strata, lam: float) -> "Cox":
        self.cols = list(X.columns)
        self.sd = X.std(ddof=0).replace(0, 1.0)
        Z = (X / self.sd).to_numpy()
        r = minimize(negpl, np.zeros(Z.shape[1]), args=(Z, np.asarray(time, float), np.asarray(event, float),
                                                         np.asarray(strata), lam),
                     jac=True, method="L-BFGS-B")
        self.beta = pd.Series(r.x / self.sd.to_numpy(), index=self.cols)
        return self

    def risk(self, X: pd.DataFrame) -> np.ndarray:
        return X[self.cols].to_numpy() @ self.beta.to_numpy()


# ------------------------------------------------------------------ C index
def _pairs(time, event, risk):
    comp = (event[:, None] == 1) & (time[:, None] < time[None, :])
    conc = (risk[:, None] > risk[None, :]) + 0.5 * (risk[:, None] == risk[None, :])
    return comp.astype(np.float32), (comp * conc).astype(np.float32)


def cindex(time, event, risk, sub) -> float:
    num, w = 0.0, 0
    for s in np.unique(sub):
        m = sub == s
        comp, conc = _pairs(time[m], event[m], risk[m])
        if comp.sum() == 0:
            continue
        num += m.sum() * conc.sum() / comp.sum()
        w += m.sum()
    return num / w


def tune(X, S) -> float:
    rng = np.random.default_rng(SEED)
    fold = np.zeros(len(S), int)
    for _, idx in S.groupby(["subtype", "event"]).indices.items():
        fold[idx] = rng.permutation(np.arange(len(idx)) % 5)
    t, e, st, sub = S.time.to_numpy(), S.event.to_numpy(), S.stratum.to_numpy(), S.subtype.to_numpy()
    best = (-1, None)
    for lam in LAMS:
        risk = np.zeros(len(S))
        for k in range(5):
            tr, te = fold != k, fold == k
            risk[te] = Cox().fit(X[tr], t[tr], e[tr], st[tr], lam).risk(X[te])
        # C pooled over folds (within subtype): risks of different folds are on the same scale
        c = cindex(t, e, risk, sub)
        if c > best[0]:
            best = (c, lam)
    return best[1]


def boot_delta(time, event, sub, ra, rb, n_boot: int, rng) -> tuple[float, np.ndarray]:
    """Paired bootstrap of C(b) - C(a) within subtype (patient-weighted), resampling within subtype x event."""
    mats, cells = [], []
    for s in np.unique(sub):
        m = np.where(sub == s)[0]
        comp, ca = _pairs(time[m], event[m], ra[m])
        _, cb = _pairs(time[m], event[m], rb[m])
        mats.append((len(m), comp, ca, cb))
        cells.append([np.where(event[m] == v)[0] for v in (0, 1)])
    out = np.empty(n_boot)
    for b in range(n_boot):
        da, db, wt = 0.0, 0.0, 0
        for (n, comp, ca, cb), cl in zip(mats, cells):
            w = np.zeros(n, np.float32)
            for idx in cl:
                if len(idx):
                    np.add.at(w, rng.choice(idx, len(idx)), 1)
            den = w @ comp @ w
            if den == 0:
                continue
            da += n * (w @ ca @ w) / den
            db += n * (w @ cb @ w) / den
            wt += n
        out[b] = (db - da) / wt
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    a = ap.parse_args()
    S, X = load()
    C = cands()
    rows, preds, comps = [], [], []
    for train, test in [("SCANB", "TCGA"), ("TCGA", "SCANB")]:
        tr, te = S.cohort == train, S.cohort == test
        R = {}
        for name, cols in C.items():
            if name == "B2" and len(cols) == len(C["B1"]):
                continue
            lam = tune(X.loc[tr, cols], S[tr])
            m = Cox().fit(X.loc[tr, cols], S.time[tr], S.event[tr], S.stratum[tr], lam)
            R[name] = m.risk(X.loc[te, cols])
            t, e, sub = S.time[te].to_numpy(), S.event[te].to_numpy(), S.subtype[te].to_numpy()
            row = {"train": train, "test": test, "model": name, "lambda": lam, "C": cindex(t, e, R[name], sub)}
            for s in sorted(np.unique(sub)):
                k = sub == s
                row[f"C {s}"] = cindex(t[k], e[k], R[name][k], sub[k])
            rows.append(row)
            print(row, flush=True)
            preds.append(pd.DataFrame({"sample": S.index[te], "train": train, "model": name, "risk": R[name]}))
            if name in ("B0", "B1"):
                print(m.beta.round(3).to_dict(), flush=True)
        rng = np.random.default_rng(SEED)
        t, e, sub = S.time[te].to_numpy(), S.event[te].to_numpy(), S.subtype[te].to_numpy()
        for a_, b_ in [("B0", "B1"), ("B1", "B2")]:
            if b_ not in R:
                continue
            d = boot_delta(t, e, sub, R[a_], R[b_], a.n_boot, rng)
            point = cindex(t, e, R[b_], sub) - cindex(t, e, R[a_], sub)
            comps.append({"train": train, "test": test, "comparison": f"{b_} - {a_}", "delta": point,
                          "lo": np.quantile(d, 0.025), "hi": np.quantile(d, 0.975)})
            print(comps[-1], flush=True)
    pd.DataFrame(rows).to_csv(CUR / "mb_dev_cindex.tsv", sep="\t", index=False)
    pd.DataFrame(comps).to_csv(CUR / "mb_dev_comparisons.tsv", sep="\t", index=False)
    pd.concat(preds).to_csv(CUR / "mb_dev_predictions.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
