"""O10b microarray validation (docs/O10b_microarray_protocol.md).

Usage:
    python -m coexpr.evaluate.o10b [--n-perm 200] [--n-boot 2000] [--jobs 3]
"""
from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.benchmark import auc, auc_strat, ci
from coexpr.evaluate.microarray import load_gse25066, load_ispy2

warnings.filterwarnings("ignore", message="The least populated class")  # small strata x outcome groups: expected

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
FEAT = ROOT / "data" / "processed" / "features" / "all"
MOD = ROOT / "data" / "processed" / "models"
SEED, N_REP, K, MIN_COV, DUMMY_SCALE = 2026, 5, 5, 0.5, 10.0
CS = np.logspace(-3, 2, 11)
CONFORMING = {"Paclitaxel", "Paclitaxel + Trastuzumab", "Paclitaxel + Pertuzumab + Trastuzumab",
              "T-DM1 + Pertuzumab"}


# ------------------------------------------------------------------ features
def features(X: pd.DataFrame, universe: list[str], sets: dict[str, list[str]]) -> tuple[pd.DataFrame, dict]:
    X = X.loc[X.index.intersection(universe)]
    R = X.rank(axis=0)                      # NaN stays NaN -> excluded from the sample's ranking
    N = R.notna().sum(axis=0)
    out, cov = {}, {}
    for name, genes in sets.items():
        present = [g for g in genes if g in R.index]
        cov[name] = (len(present), len(genes))
        if len(present) < MIN_COV * len(genes):
            continue
        sub = R.loc[present]
        n = sub.notna().sum(axis=0)
        mean = sub.mean(axis=0)
        lo, hi = (n + 1) / 2, (2 * N - n + 1) / 2
        out[name] = (mean - lo) / (hi - lo) - 0.5
    return pd.DataFrame(out), cov


# ------------------------------------------------------------------ model
def _fit_predict(Xtr, ytr, Xte, C, ndummy):
    mu, sd = Xtr.mean(0), Xtr.std(0)
    sd[sd == 0] = 1.0
    Ztr, Zte = (Xtr - mu) / sd, (Xte - mu) / sd
    Ztr[:, :ndummy] *= DUMMY_SCALE
    Zte[:, :ndummy] *= DUMMY_SCALE
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = LogisticRegression(C=C, l1_ratio=0.0, solver="lbfgs", max_iter=5000).fit(Ztr, ytr)
    return m.predict_proba(Zte)[:, 1]


def _strat_codes(strata, y):
    return pd.factorize(pd.Series(strata).astype(str) + "|" + pd.Series(y).astype(str))[0]


def cv_predict(X: np.ndarray, y: np.ndarray, strata: np.ndarray, ndummy: int, seed: int = SEED):
    """Repeated stratified K-fold with inner K-fold tuning of C on AUROC within strata."""
    preds = np.zeros((N_REP, len(y)))
    for r in range(N_REP):
        outer = StratifiedKFold(K, shuffle=True, random_state=seed + r)
        for tr, te in outer.split(X, _strat_codes(strata, y)):
            inner = StratifiedKFold(K, shuffle=True, random_state=seed + 1000 + r)
            ip = np.zeros((len(CS), len(tr)))
            for itr, ite in inner.split(X[tr], _strat_codes(strata[tr], y[tr])):
                for i, C in enumerate(CS):
                    ip[i, ite] = _fit_predict(X[tr][itr], y[tr][itr], X[tr][ite], C, ndummy)
            score = [round(auc_strat(y[tr], p, strata[tr]), 9) for p in ip]
            best = CS[int(np.argmax(score))]          # argmax returns the first = smallest C on ties
            preds[r, te] = _fit_predict(X[tr], y[tr], X[te], best, ndummy)
    per_rep = [auc_strat(y, p, strata) for p in preds]
    return preds.mean(0), float(np.mean(per_rep))


# ------------------------------------------------------------------ cohorts
def build_cohorts(mapper, universe, sets):
    out = {}
    for name, loader in (("GSE25066", load_gse25066), ("I-SPY2", load_ispy2)):
        X, C, st = loader(mapper)
        F, cov = features(X, universe, sets)
        C = C.copy()
        if name == "I-SPY2":
            C["arm"] = C.arm.str.replace("AMG-386", "AMG 386", regex=False)
        keep = C.label.notna() & (C.subtype != "unknown")
        if name == "GSE25066":
            keep &= C.subtype != "HER2+"
            C["stratum_cov"] = C.source
        else:
            C["stratum_cov"] = C.arm
        C = C[keep]
        C["stratum"] = C.stratum_cov + "|" + C.subtype
        out[name] = {"F": F.loc[C.index], "C": C, "coverage": cov, "mapping": st}
    i = out["I-SPY2"]["C"]
    conf = i.arm.isin(CONFORMING) | ((i.arm == "Paclitaxel + Neratinib") & (i.subtype == "HER2+"))
    out["I-SPY2 all arms"] = {**out["I-SPY2"], "C": i}
    out["I-SPY2"] = {**out["I-SPY2"], "C": i[conf]}
    return out


def design(co: dict, rung: str, hub_override: pd.DataFrame | None = None) -> tuple[np.ndarray, int, list]:
    C, F = co["C"], co["F"].loc[co["C"].index]
    dummies = pd.get_dummies(C.subtype, drop_first=True).astype(float)
    sc = pd.get_dummies(C.stratum_cov, drop_first=True).astype(float)
    D = pd.concat([dummies, sc], axis=1)
    D = D.loc[:, D.std() > 0]
    cols = ["prolif", "immune"] + ([c for c in F.columns if c.startswith("hub_")] if rung == "R2" else [])
    Fx = F[cols].copy()
    if hub_override is not None and rung == "R2":
        Fx[hub_override.columns] = hub_override.loc[Fx.index].to_numpy()
    M = pd.concat([D, Fx], axis=1)
    return M.to_numpy(dtype=float), D.shape[1], list(M.columns)


def run_pair(co: dict, hub_override=None, only_r2=False):
    y = co["C"].label.to_numpy().astype(int)
    st = co["C"].stratum.to_numpy()
    res = {}
    for rung in (("R2",) if only_r2 else ("R1", "R2")):
        X, nd, _ = design(co, rung, hub_override)
        res[rung] = cv_predict(X, y, st, nd)
    return res


def permuted_hubs(co: dict, rng) -> pd.DataFrame:
    C = co["C"]
    hub = co["F"].loc[C.index, [c for c in co["F"].columns if c.startswith("hub_")]]
    new = hub.copy()
    for _, g in C.groupby("stratum"):
        new.loc[g.index] = hub.loc[rng.permutation(g.index.to_numpy())].to_numpy()
    return new


def perm_task(cohorts, overrides, r1_ws, weights):
    d = {}
    for name in ("GSE25066", "I-SPY2"):
        _, ws2 = run_pair(cohorts[name], overrides[name], only_r2=True)["R2"]
        d[name] = ws2 - r1_ws[name]
    return sum(weights[n] * d[n] for n in d)


def boot_delta(cos: dict, preds: dict, n_boot: int, seed: int = SEED):
    rng = np.random.default_rng(seed)
    names = list(cos)
    w = {n: len(cos[n]["C"]) / sum(len(cos[m]["C"]) for m in names) for n in names}
    groups = {n: [np.flatnonzero(m) for _, m in pd.get_dummies(
        cos[n]["C"].stratum + "|" + cos[n]["C"].label.astype(str)).items()] for n in names}
    out = []
    for _ in range(n_boot):
        tot = 0.0
        for n in names:
            i = np.concatenate([rng.choice(g, len(g), replace=True) for g in groups[n]])
            y = cos[n]["C"].label.to_numpy().astype(int)[i]
            s = cos[n]["C"].stratum.to_numpy()[i]
            tot += w[n] * (auc_strat(y, preds[n]["R2"][i], s) - auc_strat(y, preds[n]["R1"][i], s))
        out.append(tot)
    return ci(out)


# ------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perm", type=int, default=200)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    d = json.loads((FEAT / "definition.json").read_text())
    sets = {**d["baselines"], **{f"hub_{m}": v for m, v in d["hub_sets"].items()}}
    cohorts = build_cohorts(GeneMapper(), universe, sets)

    rows = []
    for name, co in cohorts.items():
        C = co["C"]
        rows.append({"cohort": name, "n": len(C), "residual_disease": int(C.label.sum()),
                     "strata": C.stratum.nunique(), "genes_mapped": co["mapping"]["genes"],
                     "features": ", ".join(co["F"].columns),
                     "coverage": "; ".join(f"{k} {p}/{t}" for k, (p, t) in co["coverage"].items())})
    pd.DataFrame(rows).to_csv(CUR / "o10b_cohorts.tsv", sep="\t", index=False)

    # ---- primary
    prim = {}
    for name in ("GSE25066", "I-SPY2"):
        r = run_pair(cohorts[name])
        prim[name] = {"n": len(cohorts[name]["C"]), "R1": r["R1"], "R2": r["R2"]}
        print(name, "R1", round(r["R1"][1], 3), "R2", round(r["R2"][1], 3), flush=True)
    ntot = sum(v["n"] for v in prim.values())
    w = {k: v["n"] / ntot for k, v in prim.items()}
    r1_ws = {k: v["R1"][1] for k, v in prim.items()}
    delta = sum(w[k] * (prim[k]["R2"][1] - prim[k]["R1"][1]) for k in prim)
    preds = {k: {"R1": prim[k]["R1"][0], "R2": prim[k]["R2"][0]} for k in prim}
    lo, hi = boot_delta({k: cohorts[k] for k in prim}, preds, a.n_boot)
    print(f"Delta_comb {delta:+.4f} [{lo:+.4f}, {hi:+.4f}]", flush=True)

    rng = np.random.default_rng(SEED)
    overrides = [{k: permuted_hubs(cohorts[k], rng) for k in prim} for _ in range(a.n_perm)]
    deltas = np.array(Parallel(n_jobs=a.jobs)(delayed(perm_task)(cohorts, o, r1_ws, w) for o in overrides))
    pd.DataFrame({"delta_comb_perm": deltas}).to_csv(CUR / "o10b_permutation_deltas.tsv", sep="\t", index=False)
    p_perm = (1 + (deltas >= delta).sum()) / (len(deltas) + 1)
    supported = bool(delta > 0 and p_perm < 0.05 and lo > 0)
    P = {"delta_comb": delta, "ci_low": lo, "ci_high": hi, "p_perm": p_perm, "n_perm": len(deltas),
         "perm_mean": float(deltas.mean()), "perm_95pct": float(np.percentile(deltas, 95)), "supported": supported}
    for k in prim:
        P[f"{k}_n"], P[f"{k}_R1"], P[f"{k}_R2"] = prim[k]["n"], prim[k]["R1"][1], prim[k]["R2"][1]
    pd.DataFrame([P]).to_csv(CUR / "o10b_primary.tsv", sep="\t", index=False)
    print("O10b PRIMARY:", P, flush=True)

    # ---- secondary 1 + 2: I-SPY2 all arms; TNBC only
    sec = []
    def add(label, co):
        r = run_pair(co)
        pr = {label: {"R1": r["R1"][0], "R2": r["R2"][0]}}
        l, h = boot_delta({label: co}, pr, a.n_boot)
        sec.append({"analysis": label, "n": len(co["C"]), "R1": r["R1"][1], "R2": r["R2"][1],
                    "delta": r["R2"][1] - r["R1"][1], "ci_low": l, "ci_high": h})
        print(sec[-1], flush=True)
    add("I-SPY2 all arms", cohorts["I-SPY2 all arms"])
    for name in ("GSE25066", "I-SPY2", "I-SPY2 all arms"):
        co = cohorts[name]
        add(f"{name} TNBC only", {**co, "C": co["C"][co["C"].subtype == "TNBC"]})

    # ---- secondary 3: frozen transfer of the O8 deployment models
    for name in ("GSE25066", "I-SPY2", "I-SPY2 all arms"):
        co = cohorts[name]
        C = co["C"]
        y, st = C.label.to_numpy().astype(int), C.stratum.to_numpy()
        r = {"analysis": f"{name} frozen O8 deployment models (cohort z-scored features)", "n": len(C)}
        for rung in ("R1", "R2"):
            fit = joblib.load(MOD / "fits" / f"all_{rung}_enet.joblib")
            Xd = pd.DataFrame(index=C.index)
            Xd["sub_HER2+"] = (C.subtype == "HER2+").astype(float)
            Xd["sub_HR+/HER2-"] = (C.subtype == "HR+/HER2-").astype(float)
            for c in fit.cols:
                if c.startswith("sub_"):
                    continue
                if c in co["F"].columns:
                    v = co["F"].loc[C.index, c]
                    Xd[c] = fit.mu[c] + fit.sd[c] * (v - v.mean()) / v.std()
                else:
                    Xd[c] = fit.mu[c]
            r[rung] = auc_strat(y, fit.predict(Xd[fit.cols]), st)
        r["delta"] = r["R2"] - r["R1"]
        sec.append(r)
    S = pd.DataFrame(sec)
    S.to_csv(CUR / "o10b_secondary.tsv", sep="\t", index=False)

    # ---- per-stratum AUROC (primary sets, repeat-averaged OOF predictions)
    srows = []
    for k in prim:
        C = cohorts[k]["C"]
        for s, g in C.groupby("stratum"):
            idx = C.index.get_indexer(g.index)
            y = g.label.to_numpy().astype(int)
            srows.append({"cohort": k, "stratum": s, "n": len(g), "residual_disease": int(y.sum()),
                          "R1": auc(y, preds[k]["R1"][idx]), "R2": auc(y, preds[k]["R2"][idx])})
    T = pd.DataFrame(srows)
    T.to_csv(CUR / "o10b_strata.tsv", sep="\t", index=False)
    write_report(pd.read_csv(CUR / "o10b_cohorts.tsv", sep="\t"), P, S, T, a)


def write_report(Co, P, S, T, a) -> None:
    v = "SUPPORTED" if P["supported"] else "NOT SUPPORTED"
    f = lambda e, lo, hi: f"{e:+.3f} [{lo:+.3f}, {hi:+.3f}]"  # noqa: E731
    md = ["# O10b — microarray external validation (GSE25066, I-SPY2)", "",
          "Protocol: `docs/O10b_microarray_protocol.md` (pre-declared, committed before any "
          "feature–outcome association was computed). Models refitted within each cohort by repeated "
          "stratified 5-fold CV on frozen module definitions; metric = AUROC within strata.", "",
          "## Primary result", "",
          f"**Hypothesis {v} in O10b.** Decision rule (verbatim): supported if Δ_comb > 0, permutation "
          "p < 0.05 and the bootstrap CI excludes 0.", "",
          "| | GSE25066 | I-SPY2 (treatment-rule arms) |", "|---|---|---|",
          f"| n | {P['GSE25066_n']} | {P['I-SPY2_n']} |",
          f"| R1 AUROC within strata | {P['GSE25066_R1']:.3f} | {P['I-SPY2_R1']:.3f} |",
          f"| R2 AUROC within strata | {P['GSE25066_R2']:.3f} | {P['I-SPY2_R2']:.3f} |",
          f"| Δ | {P['GSE25066_R2'] - P['GSE25066_R1']:+.3f} | {P['I-SPY2_R2'] - P['I-SPY2_R1']:+.3f} |", "",
          f"Combined (patient-weighted): Δ_comb = {f(P['delta_comb'], P['ci_low'], P['ci_high'])} "
          f"(bootstrap 95% CI, {a.n_boot} reps); conditional permutation p = {P['p_perm']:.4f} "
          f"(B = {P['n_perm']}; null mean {P['perm_mean']:+.3f}, 95th pct {P['perm_95pct']:+.3f}).", "",
          "Reading the two tests together: the permutation null is centred below 0 because R2 with "
          "permuted hub scores is R1 plus uninformative features, which costs discrimination. A small "
          "permutation p therefore says the hub scores carry more than noise; the bootstrap CI asks "
          "whether R2 beats R1 itself, and it does not exclude 0. Both are required by the rule.", "",
          "## Cohorts and gene coverage", "", Co.to_markdown(index=False), "",
          "## Secondary analyses (estimates; no tests)", "",
          S.round(3).to_markdown(index=False), "",
          "Frozen transfer z-scores each feature within the cohort (a cohort-level bridge between "
          "platforms) and applies the O8 deployment models; features absent from the array are set "
          "to the training mean.", "",
          "## AUROC per stratum (primary sets)", "", T.round(3).to_markdown(index=False), ""]
    (ROOT / "docs" / "reports" / "O10b_microarray.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
