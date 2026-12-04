"""Model B v1 (relapse, research only) for the app: bundle spec and single-patient reference scorer.

The frozen Cox models (frozen/model_B_v1/B.json) were fitted with every variable centred within
cohort x subtype. A single patient has no cohort, so the app centres:
  * signatures (prolif, immune, er, her2amp) on development centres for platform x subtype
    (RNA-seq: SCAN-B + TCGA; GPL96; GPL570), falling back to the subtype centre over all platforms;
  * clinical values on the subtype centre over all development patients; a value the user leaves
    unknown is set to the centre (contributes 0), as missing values were in development.
The risk is shown only as a percentile among development patients of the same subtype, scored the
same way. Absolute relapse probabilities are not shown (the baseline hazard differs by cohort).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
FROZEN = ROOT / "frozen" / "model_B_v1" / "B.json"
CUR = ROOT / "data" / "curation"
SIG = ["prolif", "immune", "er", "her2amp"]
CLIN = ["age", "T", "N", "grade", "chemo", "endocrine", "anti_her2"]


def clinical(age=None, T=None, N=None, grade=None, chemo=None, endocrine=None, anti_her2=None) -> dict:
    """User inputs: age in years; T 1-3; N 0-2; grade 1-3; treatments 1/0; None = unknown."""
    return {"age": None if age is None else age / 10, "T": T, "N": N, "grade": grade,
            "chemo": chemo, "endocrine": endocrine, "anti_her2": anti_her2}


def build_spec() -> dict:
    from coexpr.modelb.develop import OUT
    B = json.loads(FROZEN.read_text())
    a = pd.read_csv(CUR / "mb_samples.tsv", sep="\t", index_col=0)
    a["platform"] = "RNA-seq"
    b = pd.read_csv(CUR / "mb_samples_arrays.tsv", sep="\t", index_col=0)
    S = pd.concat([a, b])
    S = S[S.include]
    F = pd.concat([pd.read_parquet(OUT / "features.parquet"), pd.read_parquet(OUT / "features_arrays.parquet")])
    F = F.loc[S.index, SIG]
    cen = {}
    for (p, sub), g in F.groupby([S.platform, S.subtype]):
        cen.setdefault(p, {})[sub] = {k: float(v) for k, v in g.mean().items()}
    scen = {sub: {k: float(v) for k, v in g.mean().items()} for sub, g in F.groupby(S.subtype)}
    ccen = {sub: {k: float(v) for k, v in g[CLIN].astype(float).mean().items()} for sub, g in S.groupby("subtype")}
    spec = {"version": "B_v1", "created": B["created"],
            "models": {k: {"coef": v["coef"]} for k, v in B["models"].items()},
            "centres": cen, "subtype_centres": scen, "clinical_centres": ccen}
    # reference: development patients scored exactly as the app scores one patient
    ref = {"B0": {}, "B1": {}}
    for sub, idx in S.groupby("subtype").groups.items():
        r0, r1 = [], []
        for s in idx:
            row = S.loc[s]
            clin = {k: (None if pd.isna(row[k]) else float(row[k])) for k in CLIN}
            out = score(spec, F.loc[s].to_dict(), sub, row.platform, clin)
            r0.append(out["lp_B0"])
            r1.append(out["lp_B1"])
        ref["B0"][sub], ref["B1"][sub] = sorted(r0), sorted(r1)
    qs = np.linspace(0, 1, 201)
    spec["reference"] = {m: {sub: [float(v) for v in np.quantile(x, qs)] for sub, x in d.items()} for m, d in ref.items()}
    spec["reference_patients"] = {sub: int(n) for sub, n in S.subtype.value_counts().items()}
    spec["evidence"] = {"development_dC": [0.0129, -0.0042, 0.0300], "metabric_dC": [0.0228, 0.0140, 0.0314],
                        "metabric_C_B0": 0.619, "metabric_C_B1": 0.642, "metabric_patients": 1965,
                        "metabric_events": 664}
    return spec


def percentile(q: list[float], v: float) -> float:
    """Position of v in the reference quantiles (linear interpolation), 0-1."""
    return float(np.interp(v, q, np.linspace(0, 1, len(q))))


def score(spec: dict, F: dict, subtype: str, platform: str, clin: dict) -> dict:
    has = subtype in spec["centres"].get(platform, {})
    fc = spec["centres"][platform][subtype] if has else spec["subtype_centres"][subtype]
    cc = spec["clinical_centres"][subtype]
    parts: dict[str, dict[str, float]] = {}
    for m, mdl in spec["models"].items():
        p = {}
        for k, w in mdl["coef"].items():
            if k in SIG:
                p[k] = w * (F[k] - fc[k])
            else:
                v = clin.get(k)
                p[k] = 0.0 if v is None or (isinstance(v, float) and np.isnan(v)) else w * (v - cc[k])
        parts[m] = p
    out = {"lp_B0": float(sum(parts["B0"].values())), "lp_B1": float(sum(parts["B1"].values())),
           "parts": {k: float(v) for k, v in parts["B1"].items()},
           "platform_centre": "platform" if has else "subtype (platform not in Model B development)"}
    if "reference" in spec:
        out["percentile_B1"] = percentile(spec["reference"]["B1"][subtype], out["lp_B1"])
        out["percentile_B0"] = percentile(spec["reference"]["B0"][subtype], out["lp_B0"])
    return out
