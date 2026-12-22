"""Frozen single-sample scorer for Phase 4 Model A v3 (CoExpr-Clinical 124-gene panel model).

Scores a single patient from their own biopsy expression profile + clinical subtype + platform +
planned neoadjuvant regimen. Works identically across bulk RNA-seq counts, RNA-seq log2/TPM,
microarrays (Affymetrix, Agilent, Illumina), and targeted FFPE clinical panels (NanoString / RT-qPCR).
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

from coexpr.phase2.scorer import Z
from coexpr.phase3.scorer import covariates
from coexpr.phase4.develop import compute_edge_features
from coexpr.phase4.features import extract_panel_features

PLATFORM_ALIAS_V3 = {
    "GPL571": "GPL96",
    "GPL6480": "Agilent",
    "GPL20078": "Agilent",
    "GPL30493": "Agilent",
    "GPL6947": "GPL6884",
    "GPL10558": "GPL6884",
}


class FrozenModelV3:
    def __init__(self, spec: dict):
        self.spec = spec
        self.panel_spec = spec["panel_spec"]
        self.edges = spec["diff_coexpr_edges"]
        self.x_cols = spec["feature_names"]
        self.w_by_subtype = spec["coef_by_subtype"]
        self.cov_coef = spec["cov_coef"]

    @classmethod
    def load(cls, path: str | Path) -> "FrozenModelV3":
        return cls(json.loads(Path(path).read_text()))

    def compute_features(self, expr: pd.DataFrame, input_type: str) -> pd.DataFrame:
        """Compute all 1st-order, 2nd-order co-expression, and frozen DiffCoExpr edge features per sample."""
        if input_type not in ("rnaseq_counts", "rnaseq_cpm_log2", "rnaseq_log2", "microarray_log2", "nanostring_log2"):
            raise ValueError(f"Unsupported input_type: {input_type}")
        Fp4, Rp4 = extract_panel_features(expr, input_type, self.panel_spec)
        R_endo = Rp4[self.panel_spec["endogenous_genes"]]
        if self.edges:
            E = compute_edge_features(R_endo, self.edges)
            # Strip '|SUBTYPE' suffix from raw edge values; subtype routing is handled in w_by_subtype
            Fp4 = Fp4.join(E)
        return Fp4[self.x_cols]

    def score_sample(self, f: pd.Series, subtype: str, platform: str, cov: dict) -> dict:
        plat = PLATFORM_ALIAS_V3.get(platform, platform)
        has_plat = subtype in self.spec["centres"].get(plat, {})
        cent = self.spec["centres"][plat][subtype] if has_plat else self.spec["subtype_centres"][subtype]
        w_map = self.w_by_subtype[subtype]

        drivers: dict[str, float] = {}
        core_bio = 0.0
        for col in self.x_cols:
            w = float(w_map.get(col, 0.0))
            if w == 0.0:
                continue
            val = float(w * (float(f[col]) - float(cent[col])))
            drivers[col] = val
            core_bio += val

        cov_parts: dict[str, float] = {}
        cov_sum = 0.0
        for k, wk in self.cov_coef.items():
            v = float(cov.get(k, 0.0))
            if v:
                cov_parts[k] = float(wk * v)
                cov_sum += float(wk * v)

        core = core_bio + cov_sum
        lp = float(self.spec["subtype_intercepts"][subtype]) + core
        tau = float(self.spec["tau"])
        ref = np.asarray(self.spec["training_core"][subtype], dtype=float)
        pct = float(np.searchsorted(ref, core, side="right") / len(ref))
        return {
            "core": core,
            "core_bio": core_bio,
            "lp": lp,
            "p_resistance": float(expit(lp)),
            "p_site_low": float(expit(lp - Z * tau)),
            "p_site_high": float(expit(lp + Z * tau)),
            "percentile_in_subtype": pct,
            "platform_centre": "platform" if has_plat else "subtype (universal panel)",
            "drivers": drivers,
            "covariates": cov_parts,
        }
