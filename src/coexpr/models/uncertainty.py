"""O9 uncertainty layer (docs/O9_uncertainty_protocol.md): Venn-Abers intervals with a site-shift
widening, and the label-free abstention gate. Importable so the frozen bundles load anywhere.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.special import expit, logit
from sklearn.covariance import LedoitWolf
from sklearn.isotonic import IsotonicRegression

from coexpr.models import train as T
from coexpr.models.fitted import SUBTYPE_DUMMIES, Fitted

CRIT = "auroc_ws"
NO_CAL = {"GSE280902"}          # balanced design: never in a calibration set or calibration metric
OOD_Q, COH_Q = 0.95, 0.05
Z = 1.96
EPS = 1e-6


def clip(p):
    return np.clip(p, EPS, 1 - EPS)


# ------------------------------------------------------------------ Venn-Abers
class VennAbers:
    """Inductive Venn-Abers predictor on scalar scores (Vovk & Petej 2014)."""

    def __init__(self, s: np.ndarray, y: np.ndarray):
        o = np.argsort(s, kind="mergesort")
        self.s, self.y = np.asarray(s, float)[o], np.asarray(y, float)[o]
        self.u = np.unique(self.s)
        self._cache: dict = {}

    def _at(self, x: float) -> tuple[float, float]:
        out = []
        for lab in (0.0, 1.0):
            ir = IsotonicRegression(out_of_bounds="clip", y_min=0.0, y_max=1.0)
            ir.fit(np.append(self.s, x), np.append(self.y, lab))
            out.append(float(ir.predict([x])[0]))
        return out[0], out[1]

    def predict(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x = np.asarray(x, float)
        p0, p1 = np.empty(len(x)), np.empty(len(x))
        for i, v in enumerate(x):
            # the isotonic fit depends only on where x falls among the calibration scores
            k = int(np.searchsorted(self.u, v))
            key = ("tie", v) if k < len(self.u) and self.u[k] == v else ("pos", k)
            if key not in self._cache:
                self._cache[key] = self._at(v)
            p0[i], p1[i] = self._cache[key]
        return p0, p1


def merge(p0, p1):
    return p1 / (1 - p0 + p1)


def site_tau(s: np.ndarray, y: np.ndarray, study: np.ndarray) -> tuple[float, pd.DataFrame]:
    """DerSimonian-Laird between-study SD of calibration-in-the-large intercepts (leave-one-study-out)."""
    rows = []
    for t in np.unique(study):
        m = study == t
        if len(np.unique(study)) < 2:
            break
        p0, p1 = VennAbers(s[~m], y[~m]).predict(s[m])
        lp = logit(clip(merge(p0, p1)))
        r = sm.GLM(y[m], np.ones((m.sum(), 1)), family=sm.families.Binomial(), offset=lp).fit()
        rows.append({"study": t, "n": int(m.sum()), "delta": float(r.params[0]), "se": float(r.bse[0])})
    D = pd.DataFrame(rows)
    if len(D) < 2:
        return 0.0, D
    w = 1 / D.se ** 2
    mean = (w * D.delta).sum() / w.sum()
    q = (w * (D.delta - mean) ** 2).sum()
    tau2 = max(0.0, (q - (len(D) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    return float(np.sqrt(tau2)), D


# ------------------------------------------------------------------ gate
def _ood_fit(F: np.ndarray, sub: np.ndarray):
    mus = {s: F[sub == s].mean(axis=0) for s in np.unique(sub)}
    Zc = F - np.stack([mus[s] for s in sub])
    return mus, LedoitWolf().fit(Zc).precision_


def _ood(F: np.ndarray, sub: np.ndarray, mus: dict, prec: np.ndarray) -> np.ndarray:
    Zc = F - np.stack([mus[s] for s in sub])
    return np.einsum("ij,jk,ik->i", Zc, prec, Zc)


def coherence(F: pd.DataFrame) -> pd.Series:
    return F[[c for c in F.columns if c.startswith("coh_")]].median(axis=1)


@dataclass
class Gate:
    cols: list
    mus: dict = field(default=None)
    prec: np.ndarray = field(default=None)
    ood_thr: float = np.nan
    coh_thr: float = np.nan
    n_ref_skipped: int = 0

    def fit(self, F: pd.DataFrame, sub: np.ndarray, study: np.ndarray) -> Gate:
        X = F[self.cols].to_numpy()
        self.mus, self.prec = _ood_fit(X, sub)
        ref = []
        for t in np.unique(study):
            m = study == t
            mus, prec = _ood_fit(X[~m], sub[~m])
            ok = np.isin(sub[m], list(mus))          # subtype absent from the other studies: not scorable
            self.n_ref_skipped += int((~ok).sum())
            ref.append(_ood(X[m][ok], sub[m][ok], mus, prec))
        self.ood_thr = float(np.quantile(np.concatenate(ref), OOD_Q))
        self.coh_thr = float(np.quantile(coherence(F), COH_Q))
        return self

    def score(self, F: pd.DataFrame, sub: np.ndarray) -> pd.DataFrame:
        d2 = _ood(F[self.cols].to_numpy(), sub, self.mus, self.prec)
        coh = coherence(F).to_numpy()
        return pd.DataFrame({"ood_d2": d2, "coherence": coh, "withheld_ood": d2 > self.ood_thr,
                             "withheld_coh": coh < self.coh_thr,
                             "withheld": (d2 > self.ood_thr) | (coh < self.coh_thr)}, index=F.index)


# ------------------------------------------------------------------ model bundle
@dataclass
class Bundle:
    fold: str
    rung: str
    fit: Fitted
    cal_s: np.ndarray
    cal_y: np.ndarray
    tau: float
    tau_table: pd.DataFrame
    gate: Gate
    pct_ref: dict

    def __post_init__(self):
        self.va = VennAbers(self.cal_s, self.cal_y)

    def score(self, F: pd.DataFrame, sub: np.ndarray) -> pd.DataFrame:
        X = pd.DataFrame({c: (sub == v).astype(float) for c, v in SUBTYPE_DUMMIES.items()}, index=F.index)
        X = X.join(F[[c for c in self.fit.cols if c not in SUBTYPE_DUMMIES]])
        raw = self.fit.predict(X)
        p0, p1 = self.va.predict(raw)
        out = pd.DataFrame({"p_raw": raw, "p0": p0, "p1": p1, "p_va": merge(p0, p1),
                            "site_lo": expit(logit(clip(p0)) - Z * self.tau),
                            "site_hi": expit(logit(clip(p1)) + Z * self.tau),
                            "pct_in_subtype": [float(np.searchsorted(self.pct_ref[s], r, side="right")
                                                     / len(self.pct_ref[s])) for s, r in zip(sub, raw)]},
                           index=F.index)
        return out.join(self.gate.score(F, sub))


def build(fd: T.FoldData, labels: pd.Series, rung: str) -> Bundle:
    smp = fd.smp
    tr = pd.Index(smp.gsm[smp.set == "in_fold"])
    y = labels.loc[tr].to_numpy().astype(int)
    fit, _, inner = T.fit_with_tuning(fd, tr, y, rung, "enet", criterion=CRIT, return_inner=True)
    st, sub = smp.gse.loc[tr].to_numpy(), smp.subtype.loc[tr].to_numpy()
    cal = ~np.isin(st, list(NO_CAL))
    tau, tt = site_tau(inner[cal], y[cal], st[cal])
    mcols = ["prolif", "immune"] + [c for c in fd.F.columns if c.startswith("hub_")]
    gate = Gate(mcols).fit(fd.F.loc[tr], sub, st)
    pct = {s: np.sort(inner[sub == s]) for s in np.unique(sub)}
    return Bundle(fd.fold, rung, fit, inner[cal], y[cal], tau, tt.assign(fold=fd.fold, rung=rung), gate, pct)
