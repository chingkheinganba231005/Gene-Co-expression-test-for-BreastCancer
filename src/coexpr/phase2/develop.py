"""Phase 2 (P2.3): leave-one-cohort-out development on the pooled cohorts (docs/P2_development_protocol.md).

Usage:
    python -m coexpr.phase2.develop [--n-perm 200] [--n-boot 2000] [--jobs 3]
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
import statsmodels.api as sm
from joblib import Parallel, delayed
from scipy.special import expit
from sklearn.linear_model import LogisticRegression

from coexpr.evaluate.benchmark import auc, auc_strat, calibration, ci

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
OUT = ROOT / "data" / "processed" / "phase2"
SEED = 2026
CS = np.logspace(-3, 2, 11)
SCALE = 10.0
BASE = ["prolif", "immune"]
HUBS = [f"hub_M{i}" for i in (1, 2, 3, 4, 6, 7, 8, 9, 10)]
SUBS = ["HER2+", "HR+/HER2-", "TNBC"]
COVS = ["no_taxane", "her2_no_antiher2"]
CANDS = {"C1": (BASE, False), "C2": (BASE + HUBS, False), "C3": (BASE, True), "C4": (BASE + HUBS, True)}
NO_CAL = {"GSE280902"}   # balanced design


# ------------------------------------------------------------------ data
def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    C = pd.read_csv(CUR / "p2_samples.tsv", sep="\t", index_col=0)
    C = C[C.include].copy()
    C["label"] = C.label.astype(int)
    C["stratum"] = C.cohort + "|" + C.subtype
    C["no_taxane"] = (C.regimen == "anthracycline").astype(float)
    C["her2_no_antiher2"] = ((C.subtype == "HER2+") & (C.anti_her2 == "no")).astype(float)
    F = pd.read_parquet(OUT / "features.parquet").loc[C.index, BASE + HUBS]
    assert not F.isna().any().any(), "missing features among included patients"
    return C, F


def center(F: pd.DataFrame, strata: pd.Series) -> pd.DataFrame:
    """Within-stratum centring: uses only the stratum's own (unlabelled) features."""
    return F - F.groupby(strata.to_numpy()).transform("mean")


def expand(Fc: pd.DataFrame, sub: pd.Series, feats: list[str], inter: bool) -> pd.DataFrame:
    X = Fc[feats].copy()
    if inter:
        for f in feats:
            for s in SUBS:
                X[f"{f}|{s}"] = Fc[f].to_numpy() * (sub.to_numpy() == s)
    return X


# ------------------------------------------------------------------ model
class Model:
    def fit(self, X: pd.DataFrame, cov: pd.DataFrame, strata: pd.Series, y: np.ndarray, C: float) -> "Model":
        self.cols, self.C = list(X.columns), C
        self.sd = X.std(ddof=0).replace(0, 1.0)
        D = pd.get_dummies(strata, dtype=float)
        self.strata = list(D.columns)
        M = np.hstack([D.to_numpy() * SCALE, cov[COVS].to_numpy() * SCALE, (X / self.sd).to_numpy()])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            est = LogisticRegression(C=C, solver="lbfgs", fit_intercept=False, max_iter=5000).fit(M, y)
        k = len(self.strata)
        self.b_strata = pd.Series(est.coef_[0][:k] * SCALE, index=self.strata)
        self.b_cov = est.coef_[0][k:k + len(COVS)] * SCALE
        self.w = est.coef_[0][k + len(COVS):] / self.sd.to_numpy()   # per unit of centred feature
        return self

    def lp(self, X: pd.DataFrame, cov: pd.DataFrame) -> np.ndarray:
        """Linear predictor without the stratum intercept (rank-equivalent within a stratum)."""
        return X[self.cols].to_numpy() @ self.w + cov[COVS].to_numpy() @ self.b_cov


def ws(y, p, strata) -> float:
    return auc_strat(np.asarray(y), np.asarray(p), np.asarray(strata))


def tune(C: pd.DataFrame, X: pd.DataFrame, idx: pd.Index) -> float:
    cohorts = C.cohort.loc[idx].unique()
    pred = np.zeros((len(CS), len(idx)))
    pos = pd.Series(np.arange(len(idx)), index=idx)
    for k in cohorts:
        tr, te = idx[C.cohort.loc[idx] != k], idx[C.cohort.loc[idx] == k]
        for i, c in enumerate(CS):
            m = Model().fit(X.loc[tr], C.loc[tr], C.stratum.loc[tr], C.label.loc[tr].to_numpy(), c)
            pred[i, pos.loc[te].to_numpy()] = m.lp(X.loc[te], C.loc[te])
    score = [round(ws(C.label.loc[idx], p, C.stratum.loc[idx]), 9) for p in pred]
    return float(CS[int(np.argmax(score))])


def loco(C: pd.DataFrame, X: pd.DataFrame, cohorts=None, keep=False):
    cohorts = sorted(C.cohort.unique()) if cohorts is None else cohorts
    use = C.index[C.cohort.isin(cohorts)]
    out, fits = pd.Series(np.nan, index=use), {}
    for k in cohorts:
        tr, te = use[C.cohort.loc[use] != k], use[C.cohort.loc[use] == k]
        c = tune(C, X, tr)
        m = Model().fit(X.loc[tr], C.loc[tr], C.stratum.loc[tr], C.label.loc[tr].to_numpy(), c)
        out.loc[te] = m.lp(X.loc[te], C.loc[te])
        if keep:
            fits[k] = m
    return out, fits


def design(C, F, cand):
    feats, inter = CANDS[cand]
    return expand(center(F, C.stratum), C.subtype, feats, inter)


def boot_idx(C: pd.DataFrame, n: int, seed: int = SEED):
    rng = np.random.default_rng(seed)
    groups = [np.flatnonzero(m) for _, m in pd.get_dummies(C.stratum + "|" + C.label.astype(str)).items()]
    for _ in range(n):
        yield np.concatenate([rng.choice(g, len(g), replace=True) for g in groups])


def delta_ci(C, pa, pb, n_boot, mask=None):
    """AUROC_ws(pb) - AUROC_ws(pa) with bootstrap CI (optionally restricted to a subset of patients)."""
    d = C if mask is None else C[mask]
    a, b = pa.loc[d.index].to_numpy(), pb.loc[d.index].to_numpy()
    y, s = d.label.to_numpy(), d.stratum.to_numpy()
    est = ws(y, b, s) - ws(y, a, s)
    bs = [ws(y[i], b[i], s[i]) - ws(y[i], a[i], s[i]) for i in boot_idx(d, n_boot)]
    lo, hi = ci(bs)
    return {"estimate": est, "ci_low": lo, "ci_high": hi, "base": ws(y, a, s), "new": ws(y, b, s), "n": len(d)}


def perm_task(C, F, seed):
    rng = np.random.default_rng(seed)
    Fp = F.copy()
    for _, g in C.groupby("stratum"):
        Fp.loc[g.index, HUBS] = F.loc[rng.permutation(g.index.to_numpy()), HUBS].to_numpy()
    p, _ = loco(C, design(C, Fp, "C2"))
    return ws(C.label, p.loc[C.index], C.stratum)


# ------------------------------------------------------------------ calibration (secondary 5)
def calibration_loco(C: pd.DataFrame, F: pd.DataFrame, cand: str, fits: dict) -> tuple[pd.DataFrame, float]:
    """Held-out cohort predicted with mean subtype intercepts and platform x subtype centres from training."""
    feats, inter = CANDS[cand]
    rows, preds = [], []
    for k, m in fits.items():
        tr, te = C.index[C.cohort != k], C.index[C.cohort == k]
        ctr = F.loc[tr].groupby([C.platform.loc[tr], C.subtype.loc[tr]]).mean()
        sub_ctr = F.loc[tr].groupby(C.subtype.loc[tr]).mean()
        Fte = F.loc[te].copy()
        for (plat, s), g in C.loc[te].groupby(["platform", "subtype"]):
            ref = ctr.loc[(plat, s)] if (plat, s) in ctr.index else sub_ctr.loc[s]
            Fte.loc[g.index] = F.loc[g.index] - ref
        X = expand(Fte, C.subtype.loc[te], feats, inter)
        b = pd.Series({s: np.mean([v for st, v in m.b_strata.items() if st.endswith("|" + s)]) for s in SUBS})
        lp = b.loc[C.subtype.loc[te]].to_numpy() + m.lp(X, C.loc[te])
        preds.append(pd.Series(expit(lp), index=te))
        if k in NO_CAL:
            continue
        y = C.label.loc[te].to_numpy()
        r = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lp).fit()
        i, sl = calibration(y, expit(lp))
        rows.append({"cohort": k, "n": len(te), "observed_RD": y.mean(), "mean_predicted": expit(lp).mean(),
                     "calib_intercept": i, "intercept_se": float(r.bse[0]), "calib_slope": sl,
                     "platform_centre_available": (C.platform.loc[te].iloc[0] in set(C.platform.loc[tr]))})
    R = pd.DataFrame(rows)
    w = 1 / R.intercept_se ** 2
    mu = (w * R.calib_intercept).sum() / w.sum()
    q = (w * (R.calib_intercept - mu) ** 2).sum()
    tau = float(np.sqrt(max(0.0, (q - (len(R) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))))
    return R, tau


# ------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perm", type=int, default=200)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    C, F = load()
    print(f"{len(C)} patients, {C.cohort.nunique()} cohorts", flush=True)

    preds, fits = {}, {}
    for cand in CANDS:
        preds[cand], fits[cand] = loco(C, design(C, F, cand), keep=True)
        print(cand, round(ws(C.label, preds[cand].loc[C.index], C.stratum), 4), flush=True)
    P = pd.DataFrame(preds)
    P.index.name = "sample"
    P.join(C[["cohort", "subtype", "stratum", "label", "platform"]]).to_csv(CUR / "p2_loco_predictions.tsv", sep="\t")

    # primary
    prim = delta_ci(C, P.C1, P.C2, a.n_boot)
    from coexpr.phase2 import develop as mod  # importable path for loky workers
    seeds = np.random.default_rng(SEED).integers(0, 2**31, a.n_perm)
    perm = np.array(Parallel(n_jobs=a.jobs)(delayed(mod.perm_task)(C, F, int(s)) for s in seeds)) - prim["base"]
    pd.DataFrame({"delta_perm": perm}).to_csv(CUR / "p2_permutation_deltas.tsv", sep="\t", index=False)
    prim.update(p_perm=float((1 + (perm >= prim["estimate"]).sum()) / (len(perm) + 1)), n_perm=len(perm),
                perm_mean=float(perm.mean()), perm_95pct=float(np.percentile(perm, 95)))
    prim["supported"] = bool(prim["estimate"] > 0 and prim["p_perm"] < 0.05 and prim["ci_low"] > 0)
    print("P2 PRIMARY:", prim, flush=True)

    # secondary
    tn = (C.subtype == "TNBC").to_numpy()
    comps = [("C2 vs C1 (primary)", "C1", "C2", None), ("C3 vs C1", "C1", "C3", None),
             ("C4 vs C3", "C3", "C4", None), ("C4 vs C2", "C2", "C4", None), ("C4 vs C1", "C1", "C4", None),
             ("TNBC: C2 vs C1", "C1", "C2", tn), ("TNBC: C4 vs C3", "C3", "C4", tn), ("TNBC: C4 vs C1", "C1", "C4", tn),
             ("HR+/HER2-: C2 vs C1", "C1", "C2", (C.subtype == "HR+/HER2-").to_numpy()),
             ("HER2+: C2 vs C1", "C1", "C2", (C.subtype == "HER2+").to_numpy()),
             ("RNA-seq test cohorts: C2 vs C1", "C1", "C2", (C.platform == "RNA-seq").to_numpy())]
    S = pd.DataFrame([{"comparison": n, **delta_ci(C, P[x], P[z], a.n_boot, m)} for n, x, z, m in comps])
    # sensitivity without GSE34138 (refit)
    keep = [k for k in sorted(C.cohort.unique()) if k != "GSE34138"]
    Cs = C[C.cohort.isin(keep)]
    p1, _ = loco(Cs, design(Cs, F.loc[Cs.index], "C1"))
    p2, _ = loco(Cs, design(Cs, F.loc[Cs.index], "C2"))
    S = pd.concat([S, pd.DataFrame([{"comparison": "without GSE34138 (refit): C2 vs C1",
                                     **delta_ci(Cs, p1, p2, a.n_boot)}])])
    S.to_csv(CUR / "p2_comparisons.tsv", sep="\t", index=False)

    # per cohort / subtype
    rows = []
    for (k, s), g in C.groupby(["cohort", "subtype"]):
        r = {"cohort": k, "platform": g.platform.iloc[0], "subtype": s, "n": len(g), "RD": int(g.label.sum())}
        for cand in CANDS:
            r[cand] = auc(g.label.to_numpy(), P[cand].loc[g.index].to_numpy())
        rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(CUR / "p2_strata.tsv", sep="\t", index=False)

    # model choice (pre-declared rule)
    q = lambda n: S.set_index("comparison").loc[n]  # noqa: E731
    chosen, path = "C1", []
    c2, c3 = q("C2 vs C1 (primary)"), q("C3 vs C1")
    ok2, ok3 = c2.ci_low > 0, c3.ci_low > 0
    path.append(f"C2 vs C1: {c2.estimate:+.3f} [{c2.ci_low:+.3f}, {c2.ci_high:+.3f}] -> {'qualifies' if ok2 else 'no'}")
    path.append(f"C3 vs C1: {c3.estimate:+.3f} [{c3.ci_low:+.3f}, {c3.ci_high:+.3f}] -> {'qualifies' if ok3 else 'no'}")
    if ok2 or ok3:
        chosen = "C2" if (ok2 and (not ok3 or c2.estimate >= c3.estimate)) else "C3"
        c4 = q(f"C4 vs {chosen}")
        path.append(f"C4 vs {chosen}: {c4.estimate:+.3f} [{c4.ci_low:+.3f}, {c4.ci_high:+.3f}] -> "
                    f"{'qualifies' if c4.ci_low > 0 else 'no'}")
        if c4.ci_low > 0:
            chosen = "C4"
    print("CHOSEN:", chosen, path, flush=True)

    # calibration of the chosen form (secondary 5)
    Rcal, tau = calibration_loco(C, F, chosen, fits[chosen])
    Rcal.to_csv(CUR / "p2_calibration.tsv", sep="\t", index=False)

    # final fit on all cohorts
    X = design(C, F, chosen)
    cbest = tune(C, X, C.index)
    final = Model().fit(X, C, C.stratum, C.label.to_numpy(), cbest)
    bundle = {"form": chosen, "features": CANDS[chosen][0], "subtype_slopes": CANDS[chosen][1], "model": final,
              "C": cbest, "platform_subtype_centres": F.groupby([C.platform, C.subtype]).mean(),
              "subtype_centres": F.groupby(C.subtype).mean(),
              "subtype_intercepts": {s: float(np.mean([v for st, v in final.b_strata.items()
                                                       if st.endswith("|" + s)])) for s in SUBS},
              "tau": tau, "training_lp": pd.Series(final.lp(X, C), index=C.index),
              "training_subtype": C.subtype}
    joblib.dump(bundle, OUT / f"final_{chosen}.joblib")
    write_report(C, prim, S, T, chosen, path, Rcal, tau, cbest)


def write_report(C, prim, S, T, chosen, path, Rcal, tau, cbest) -> None:
    v = "SUPPORTED" if prim["supported"] else "NOT SUPPORTED"
    r3 = lambda d: d.round(3).to_markdown(index=False)  # noqa: E731
    md = ["# P2.3 — development on 14 pooled cohorts", "",
          "Protocol: `docs/P2_development_protocol.md` (pre-declared). Leave-one-cohort-out; within-stratum "
          "learning; tuning on AUROC within cohort × subtype. **Development evidence**: some cohorts were "
          "analysed before (O8–O10b); the confirmatory test is the locked cohorts.", "",
          f"{len(C)} patients, {C.cohort.nunique()} cohorts, {C.platform.nunique()} platforms.", "",
          "## Primary development test (C2 vs C1: do module hub scores add to subtype + proliferation + immune?)", "",
          f"**{v} in development.** AUROC within cohort × subtype: C1 {prim['base']:.3f}, C2 {prim['new']:.3f}; "
          f"Δ = {prim['estimate']:+.3f} [{prim['ci_low']:+.3f}, {prim['ci_high']:+.3f}] (bootstrap 95% CI); "
          f"permutation p = {prim['p_perm']:.4f} (B = {prim['n_perm']}; null mean {prim['perm_mean']:+.3f}, "
          f"95th pct {prim['perm_95pct']:+.3f}).", "",
          "## Comparisons (bootstrap 95% CIs)", "", r3(S), "",
          "## Model chosen for the locked test (pre-declared rule)", "",
          "\n".join(f"- {p}" for p in path), "", f"**Chosen: {chosen}** (final C = {cbest:g}).", "",
          "## Calibration of the chosen form on held-out cohorts (secondary)", "",
          "Held-out cohort scored with the training subtype intercepts (mean over cohorts) and "
          "platform × subtype feature centres (subtype centres when the platform is new). GSE280902 excluded.", "",
          r3(Rcal), "", f"Between-cohort SD of the calibration intercept τ = {tau:.2f} (logit scale, "
          f"DerSimonian–Laird over {len(Rcal)} cohorts).", "",
          "## AUROC per cohort × subtype (LOCO)", "", r3(T), ""]
    (ROOT / "docs" / "reports" / "P2_development.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
