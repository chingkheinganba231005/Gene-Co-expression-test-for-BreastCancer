"""P3: freeze Model A v2 (form chosen by the P3.4 rule), its panel version and the clinical comparator K2.

Usage:
    python -m coexpr.phase3.freeze
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.special import expit

from coexpr.evaluate.benchmark import calibration
from coexpr.phase3 import develop as dv
from coexpr.phase3.cohorts import CUR, EXPR, OUT, ROOT
from coexpr.phase3.features import gene_sets
from coexpr.phase3.scorer import FrozenModelV2

FROZEN = ROOT / "frozen" / "model_A_v2"
SUBS = ["HER2+", "HR+/HER2-", "TNBC"]


def chosen_form() -> str:
    D = pd.read_csv(CUR / "p3_model_comparisons.tsv", sep="\t").set_index("comparison")
    form = "V0"
    if D.loc["V1 - V0, overall (V1 rule)", "ci_low"] > 0:
        form = "V1"
    if D.loc["V2 - V1, HER2+ (V2 rule)", "ci_low"] > 0 and D.loc["V2 - V1, overall (V2 guard: >= -0.005)", "estimate"] >= -0.005:
        form = "V2"
    k = "V3 - V2, overall (V3 rule)"
    if k in D.index and form == "V2" and D.loc[k, "ci_low"] > 0:
        form = "V3"
    return form


def raw_features(C: pd.DataFrame, kind: str) -> pd.DataFrame:
    f = {"transcriptome": "features_v2.parquet", "panel": "features_panel_rank.parquet"}[kind]
    F = pd.read_parquet(OUT / f).loc[C.index]
    mf = OUT / "network_v2_hubscores.parquet"
    if kind == "transcriptome" and mf.exists():
        F = F.join(pd.read_parquet(mf))
    return F


def design(C, F, feats):
    Fc = F - F.groupby(C.stratum.to_numpy()).transform("mean")
    K = C[dv.CLIN].astype(float)
    # clinical columns centred then missing -> 0, exactly as develop.load (K2 passes them in F as well)
    Fc = Fc.drop(columns=[c for c in dv.CLIN if c in Fc.columns])
    Fc = Fc.join((K - K.groupby(C.stratum.to_numpy()).transform("mean")).fillna(0.0))
    for f in feats:
        if "|" in f:
            b, s = f.split("|")
            Fc[f] = Fc[b] * (C.subtype == s).to_numpy()
    return Fc[feats]


def calibration_tau(C, F, feats, covs) -> tuple[pd.DataFrame, float]:
    rows = []
    for k in sorted(C.cohort.unique()):
        tr, te = C.index[C.cohort != k], C.index[C.cohort == k]
        Ctr = C.loc[tr]
        X = design(Ctr, F.loc[tr], feats)
        m = dv.Model().fit(X, Ctr[covs], Ctr.stratum, Ctr.label.to_numpy(), dv.tune(Ctr, X, covs, tr))
        base = [f.split("|")[0] for f in feats]
        ctr = F.loc[tr, base].groupby([C.platform.loc[tr], C.subtype.loc[tr]]).mean()
        sctr = F.loc[tr, base].groupby(C.subtype.loc[tr]).mean()
        Fte = F.loc[te].copy()
        for (plat, s), g in C.loc[te].groupby(["platform", "subtype"]):
            ref = ctr.loc[(plat, s)] if (plat, s) in ctr.index else sctr.loc[s]
            Fte.loc[g.index, base] = F.loc[g.index, base] - ref
        Xte = Fte.copy()
        Kte = C.loc[te, dv.CLIN].astype(float)
        Xte = Xte.join((Kte - Kte.mean()).fillna(0.0)) if any(c in feats for c in dv.CLIN) else Xte
        for f in feats:
            if "|" in f:
                b, s = f.split("|")
                Xte[f] = Fte[b] * (C.subtype.loc[te] == s).to_numpy()
        b = pd.Series({s: np.mean([v for st, v in m.b_strata.items() if st.endswith("|" + s)]) for s in SUBS})
        lp = b.loc[C.subtype.loc[te]].to_numpy() + m.lp(Xte[feats], C.loc[te, covs])
        if k == "GSE280902":          # balanced design (as P2)
            continue
        y = C.label.loc[te].to_numpy()
        r = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lp).fit()
        i, sl = calibration(y, expit(lp))
        rows.append({"cohort": k, "n": len(te), "observed_RD": y.mean(), "mean_predicted": expit(lp).mean(),
                     "calib_intercept": i, "intercept_se": float(r.bse[0]), "calib_slope": sl})
    R = pd.DataFrame(rows)
    w = 1 / R.intercept_se ** 2
    mu = (w * R.calib_intercept).sum() / w.sum()
    q = (w * (R.calib_intercept - mu) ** 2).sum()
    return R, float(np.sqrt(max(0.0, (q - (len(R) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))))


def spec_for(name, C, F, feats, covs, sets, tau, extra=None) -> dict:
    X = design(C, F, feats)
    c = dv.tune(C, X, covs, C.index)
    m = dv.Model().fit(X, C[covs], C.stratum, C.label.to_numpy(), c)
    core = pd.Series(m.lp(X, C[covs]), index=C.index)
    base = sorted({f.split("|")[0] for f in feats})
    centres = {}
    for (plat, s), g in F[base].groupby([C.platform, C.subtype]):
        centres.setdefault(plat, {})[s] = g.mean().to_dict()
    uni = ROOT / "data/curation/gene_universe_A.tsv"
    return {
        "model": "Model A: residual disease after neoadjuvant therapy (label 1) vs pCR (0)", "version": name,
        "created": dt.date.today().isoformat(),
        "code_commit": subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip(),
        "coef": m.w.to_dict(), "cov_coef": m.b_cov.to_dict(), "C": c,
        "subtype_intercepts": {s: float(np.mean([v for st, v in m.b_strata.items() if st.endswith("|" + s)])) for s in SUBS},
        "tau": tau, "centres": centres,
        "subtype_centres": {s: g.mean().to_dict() for s, g in F[base].groupby(C.subtype)},
        "training_core": {s: sorted(core[C.subtype == s].tolist()) for s in SUBS},
        "gene_sets": {k: v for k, v in sets.items() if k in base},
        "universe_file": str(uni.relative_to(ROOT)), "universe_sha256": hashlib.sha256(uni.read_bytes()).hexdigest(),
        "training": {"patients": int(len(C)), "cohorts": int(C.cohort.nunique()), "platforms": sorted(C.platform.unique())},
        **(extra or {})}


def verify(spec, C, F) -> str:
    fm = FrozenModelV2(spec)
    worst = 0.0
    rng = np.random.default_rng(7)
    for k in ["GSE32646", "GSE240671", "I-SPY2"]:
        X = pd.read_parquet(EXPR / f"{k}.parquet").astype(float)
        it = "rnaseq_counts" if C.platform[C.cohort == k].iloc[0] == "RNA-seq" else "microarray_log2"
        for s in rng.choice(C.index[C.cohort == k].to_numpy(), 10, replace=False):
            x = np.exp2(X[[s]]) - 1 if it == "rnaseq_counts" else X[[s]]
            f = fm.compute_features(x, it)
            worst = max(worst, float((f.loc[s, list(fm.sets)] - F.loc[s, list(fm.sets)]).abs().max()))
    return f"30 samples from 3 cohorts scored alone by the frozen scorer: max |feature difference| = {worst:.1e}"


def main() -> None:
    C, _ = dv.load()
    form = chosen_form()
    feats, covs = dv.cands()[form]
    sets = gene_sets()
    mods = json.loads((OUT / "network_v2_features.json").read_text()) if (OUT / "network_v2_features.json").exists() else {}
    sets.update(mods.get("gene_sets", {}))
    FROZEN.mkdir(parents=True, exist_ok=True)
    out = {}
    F = raw_features(C, "transcriptome")
    R, tau = calibration_tau(C, F, feats, covs)
    R.to_csv(CUR / "p3_calibration.tsv", sep="\t", index=False)
    out["A_v2"] = spec_for("A_v2", C, F, feats, covs, sets, tau, {"form": form})
    # panel version (same form without modules; ranks over the codeset genes)
    codeset = pd.read_csv(CUR / "p3_tryphaena_codeset.tsv", sep="\t")
    endo = codeset.loc[(codeset.GENE_CLASS == "ENDOGENOUS") & codeset.ensembl_gene_id.notna(), "ensembl_gene_id"].tolist()
    from coexpr.phase3.panel import panel_sets
    psets, _ = panel_sets()
    pfeats = [f for f in dv.cands()["V2"][0]]
    Fp = raw_features(C, "panel")
    out["A_v2_panel"] = spec_for("A_v2_panel", C, Fp, pfeats, covs, psets, tau, {"form": "V2 (panel)", "rank_genes": endo})
    # clinical comparator (never deployed)
    out["K2"] = spec_for("K2", C, C[dv.CLIN].astype(float).fillna(C[dv.CLIN].astype(float).mean()), dv.CLIN, covs, {}, tau,
                         {"form": "K2 clinical only"})
    for k, v in out.items():
        (FROZEN / f"{k}.json").write_text(json.dumps(v, indent=1, default=float))
        print(k, "C =", v["C"], {a: round(b, 3) for a, b in v["coef"].items()}, {a: round(b, 2) for a, b in v["cov_coef"].items()})
    print("form:", form, "tau:", round(tau, 3))
    print(verify(out["A_v2"], C, F))


if __name__ == "__main__":
    main()
