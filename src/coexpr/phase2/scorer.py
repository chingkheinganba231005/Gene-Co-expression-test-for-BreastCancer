"""Frozen single-sample scorer for Model A (shared by the locked test and the app).

A patient is scored from their own expression profile plus subtype, platform and treatment;
nothing is pooled across patients. The frozen model is a JSON file written by
`coexpr.phase2.freeze`.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

from coexpr.features.extract import representation, singscore

ROOT = Path(__file__).resolve().parents[3]
INPUT_TYPES = ("rnaseq_counts", "rnaseq_log2", "microarray_log2")
PLATFORM_ALIAS = {"GPL571": "GPL96"}     # U133A 2.0 carries the U133A probe set
Z = 1.96


def log2_to_counts_like(x: pd.DataFrame) -> pd.DataFrame:
    """log2 abundance -> linear; each sample's minimum value is treated as unexpressed (0)."""
    v = np.exp2(x)
    return v.mask(x.eq(x.min(axis=0), axis=1), 0.0).fillna(0.0)


def microarray_features(X: pd.DataFrame, universe: list[str], sets: dict[str, list[str]],
                        min_cov: float = 0.5) -> pd.DataFrame:
    """Singscore on within-sample ranks over the universe genes present (NaN excluded)."""
    X = X.loc[X.index.intersection(universe)]
    R = X.rank(axis=0)
    N = R.notna().sum(axis=0)
    out = {}
    for name, genes in sets.items():
        present = [g for g in genes if g in R.index]
        if len(present) < min_cov * len(genes):
            raise ValueError(f"{name}: only {len(present)}/{len(genes)} genes present")
        sub = R.loc[present]
        n = sub.notna().sum(axis=0)
        lo, hi = (n + 1) / 2, (2 * N - n + 1) / 2
        out[name] = (sub.mean(axis=0) - lo) / (hi - lo) - 0.5
    return pd.DataFrame(out)


class FrozenModel:
    def __init__(self, spec: dict):
        self.spec = spec
        self.features = spec["features"]
        self.w = pd.Series(spec["coef"])[self.features]
        self.cov_coef = spec["cov_coef"]
        self.universe = pd.read_csv(ROOT / spec["universe_file"], sep="\t").ensembl_gene_id.tolist()
        self.sets = {k: v for k, v in spec["gene_sets"].items() if k in self.features}

    @classmethod
    def load(cls, path: Path | str) -> "FrozenModel":
        return cls(json.loads(Path(path).read_text()))

    # -------------------------------------------------------------- features
    def compute_features(self, expr: pd.DataFrame, input_type: str) -> pd.DataFrame:
        """expr: Ensembl genes x samples. Each column is processed on its own."""
        if input_type not in INPUT_TYPES:
            raise ValueError(input_type)
        if input_type == "microarray_log2":
            return microarray_features(expr, self.universe, self.sets)
        x = log2_to_counts_like(expr) if input_type == "rnaseq_log2" else expr
        R, _ = representation(x, self.universe, "counts")
        return pd.DataFrame({k: singscore(R, g) for k, g in self.sets.items()})

    # -------------------------------------------------------------- score
    def score(self, F: pd.DataFrame, subtype: pd.Series, platform: str,
              no_taxane: pd.Series | None = None, her2_no_antiher2: pd.Series | None = None) -> pd.DataFrame:
        plat = PLATFORM_ALIAS.get(platform, platform)
        cent = self.spec["centres"].get(plat)
        idx = F.index
        sub = subtype.reindex(idx)
        cov = pd.DataFrame({"no_taxane": (no_taxane if no_taxane is not None else pd.Series(0.0, index=idx)).reindex(idx),
                            "her2_no_antiher2": (her2_no_antiher2 if her2_no_antiher2 is not None
                                                 else pd.Series(0.0, index=idx)).reindex(idx)}).astype(float)
        rows = []
        for i in idx:
            s = sub.loc[i]
            c = pd.Series(cent[s] if cent and s in cent else self.spec["subtype_centres"][s])[self.features]
            core = float((F.loc[i, self.features] - c) @ self.w) + \
                float(sum(self.cov_coef[k] * cov.loc[i, k] for k in self.cov_coef))
            lp = self.spec["subtype_intercepts"][s] + core
            ref = np.asarray(self.spec["training_core"][s])
            tau = self.spec["tau"]
            rows.append({"lp": lp, "p_resistance": expit(lp), "p_site_low": expit(lp - Z * tau),
                         "p_site_high": expit(lp + Z * tau),
                         "percentile_in_subtype": float(np.searchsorted(ref, core, side="right") / len(ref)),
                         "platform_centre": "platform" if cent and s in cent else "subtype (platform not in training)"})
        return pd.DataFrame(rows, index=idx)
