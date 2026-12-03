"""Frozen single-sample scorer for Model A v2 (and its panel and clinical comparators).

A patient is scored from their own sample plus subtype, platform and planned treatment.
Features ending in "|HER2+" are the base feature, used for HER2+ patients only.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

from coexpr.features.extract import representation, singscore
from coexpr.phase2.scorer import PLATFORM_ALIAS, Z, log2_to_counts_like, microarray_features

ROOT = Path(__file__).resolve().parents[3]
COVS = ["no_taxane", "her2_no_antiher2", "platinum", "immunotherapy", "her2_dual", "her2_tdm1"]


def covariates(subtype: str, taxane: bool = True, platinum: bool = False, immunotherapy: bool = False,
               anti_her2: str = "single") -> dict:
    """anti_her2: none | single | dual | tdm1 (ignored unless HER2+)."""
    h = subtype == "HER2+"
    return {"no_taxane": float(not taxane), "her2_no_antiher2": float(h and anti_her2 == "none"),
            "platinum": float(platinum), "immunotherapy": float(immunotherapy),
            "her2_dual": float(h and anti_her2 == "dual"), "her2_tdm1": float(h and anti_her2 == "tdm1")}


class FrozenModelV2:
    def __init__(self, spec: dict):
        self.spec = spec
        self.base = sorted({f.split("|")[0] for f in spec["coef"]})
        self.sets = {k: v for k, v in spec["gene_sets"].items() if k in self.base}
        self.universe = pd.read_csv(ROOT / spec["universe_file"], sep="\t").ensembl_gene_id.tolist()
        self.rank_genes = spec.get("rank_genes")          # panel model: ranks over the codeset genes only

    @classmethod
    def load(cls, path) -> "FrozenModelV2":
        return cls(json.loads(Path(path).read_text()))

    def compute_features(self, expr: pd.DataFrame, input_type: str) -> pd.DataFrame:
        if self.rank_genes is not None:
            return microarray_features(expr.astype(float), self.rank_genes, self.sets)
        if input_type == "microarray_log2":
            return microarray_features(expr, self.universe, self.sets)
        x = log2_to_counts_like(expr) if input_type == "rnaseq_log2" else expr
        R, _ = representation(x, self.universe, "counts")
        return pd.DataFrame({k: singscore(R, g) for k, g in self.sets.items()})

    def core(self, f: pd.Series, subtype: str, platform: str, cov: dict) -> float:
        cent = self.spec["centres"].get(PLATFORM_ALIAS.get(platform, platform), {}).get(subtype) or self.spec["subtype_centres"][subtype]
        z = 0.0
        for name, w in self.spec["coef"].items():
            b, _, only = name.partition("|")
            if only and subtype != only:
                continue
            z += w * (f[b] - cent[b])
        return z + sum(self.spec["cov_coef"][k] * cov.get(k, 0.0) for k in self.spec["cov_coef"])

    def score(self, f: pd.Series, subtype: str, platform: str, cov: dict) -> dict:
        c = self.core(f, subtype, platform, cov)
        lp = self.spec["subtype_intercepts"][subtype] + c
        tau, ref = self.spec["tau"], np.asarray(self.spec["training_core"][subtype])
        return {"core": c, "lp": lp, "p_resistance": float(expit(lp)), "p_site_low": float(expit(lp - Z * tau)),
                "p_site_high": float(expit(lp + Z * tau)),
                "percentile_in_subtype": float(np.searchsorted(ref, c, side="right") / len(ref))}
