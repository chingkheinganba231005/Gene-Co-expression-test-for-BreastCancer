"""P3.4 single-sample features for every v2 development patient (docs/P3_model_protocol.md).

RNA-seq cohorts: counts representation + singscore (as the frozen scorer); arrays: within-sample ranks + singscore.

Usage:
    python -m coexpr.phase3.features
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from coexpr.features.extract import representation, singscore
from coexpr.phase2.scorer import microarray_features
from coexpr.phase3.cohorts import CUR, EXPR, OUT, ROOT, universe

NEW_SETS = {"her2amp": ["ERBB2", "GRB7", "STARD3", "PGAP3", "MIEN1"],
            "er": ["ESR1", "PGR", "GATA3", "FOXA1", "XBP1", "TFF1", "CA12", "NAT1", "SLC39A6", "MAPT"]}


def gene_sets(extra: dict[str, list[str]] | None = None) -> dict[str, list[str]]:
    c1 = json.loads((ROOT / "frozen/model_A_v1/C1.json").read_text())
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t")
    sym = dict(zip(u.iloc[:, [c for c in range(u.shape[1]) if "symbol" in u.columns[c].lower()][0]], u.ensembl_gene_id))
    sets = {k: v for k, v in c1["gene_sets"].items()}
    for k, v in {**NEW_SETS, **(extra or {})}.items():
        miss = [g for g in v if g not in sym]
        assert not miss, (k, miss)
        sets[k] = [sym[g] for g in v]
    return sets


def compute(X: pd.DataFrame, platform: str, sets: dict, uni: list[str]) -> tuple[pd.DataFrame, dict]:
    cov = {k: int(X.reindex(v).notna().all(axis=1).sum()) for k, v in sets.items()}
    if platform.startswith("RNA-seq"):
        Xc = np.exp2(X.astype(float)) - 1
        R, _ = representation(Xc, uni, "counts")
        return pd.DataFrame({k: singscore(R, g) for k, g in sets.items()}), cov
    keep = {k: v for k, v in sets.items() if cov[k] >= 0.5 * len(v)}
    F = microarray_features(X.astype(float), uni, keep)
    return F.reindex(columns=list(sets)), cov


def main() -> None:
    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    uni, sets = universe(), gene_sets()
    feats, covs = [], []
    for c in sorted(S.cohort.unique()):
        X = pd.read_parquet(EXPR / f"{c}.parquet")
        plat = S.platform[S.cohort == c].iloc[0]
        if plat == "RNA-seq log2":
            plat = "RNA-seq"
        F, cov = compute(X, plat, sets, uni)
        feats.append(F)
        covs.append({"cohort": c, **{k: f"{v}/{len(sets[k])}" for k, v in cov.items()}})
        print(c, F.shape, flush=True)
    F = pd.concat(feats)
    F.index = F.index.astype(str)
    F.index.name = "sample"
    F.to_parquet(OUT / "features_v2.parquet")
    pd.DataFrame(covs).to_csv(CUR / "p3_feature_coverage.tsv", sep="\t", index=False)
    inc = S.index[S.include]
    print("missing among included:", F.reindex(inc)[["prolif", "immune", "her2amp", "er"]].isna().sum().to_dict())


if __name__ == "__main__":
    main()
