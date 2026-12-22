"""Single-sample expression representation (online-safe).

Everything here operates on ONE sample at a time given frozen references (gene universe,
gene lengths); no statistic is pooled across patients.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]


def load_lengths() -> pd.Series:
    p = ROOT / "data/reference/ensembl116_gene_lengths.tsv"
    if p.exists():
        return pd.read_csv(p, sep="\t", index_col=0).union_exon_length
    import json
    u = json.loads((ROOT / "app/public/bundle/universe.json").read_text())
    return pd.Series(u["length"], index=u["ensembl"], name="union_exon_length")


def length_normalize(counts: pd.DataFrame, lengths: pd.Series) -> pd.DataFrame:
    """counts / gene length. Per-sample scaling (as in TPM) does not change within-sample ranks."""
    return counts.div(lengths.reindex(counts.index), axis=0)


def within_sample_ranks(x: pd.DataFrame) -> pd.DataFrame:
    """Ranks within each sample (column), ties averaged, scaled to (0, 1]."""
    return x.rank(axis=0, method="average") / x.shape[0]


def log2_to_linear(x: pd.DataFrame) -> pd.DataFrame:
    return np.exp2(x)


def length_bins(lengths: pd.Series, n_bins: int = 50) -> np.ndarray:
    """Frozen quantile bin edges of log10 gene length over the gene universe."""
    return np.quantile(np.log10(lengths.to_numpy(dtype=float)), np.linspace(0, 1, n_bins + 1))


def remove_length_trend(x: pd.DataFrame, lengths: pd.Series, edges: np.ndarray) -> pd.DataFrame:
    """Single-sample removal of the rank-vs-gene-length trend.

    For each sample: rank length-normalized expression; among EXPRESSED genes (value > 0) take
    the median rank per frozen length bin, interpolate that trend at each gene's log length, and
    subtract it. Unexpressed genes stay tied below every expressed gene (no artificial ordering
    of zeros by length). Returns residual scores; downstream code re-ranks them within sample.
    """
    loglen = np.log10(lengths.reindex(x.index).to_numpy(dtype=float))
    b = np.clip(np.searchsorted(edges, loglen, side="right") - 1, 0, len(edges) - 2)
    centers = np.array([np.median(loglen[b == k]) for k in range(len(edges) - 1)])
    out = np.empty(x.shape, dtype=float)
    vals = x.to_numpy(dtype=float)
    for j in range(vals.shape[1]):
        v = vals[:, j]
        expressed = v > 0
        r = pd.Series(v).rank(method="average").to_numpy() / len(v)
        med = np.array([np.median(r[(b == k) & expressed]) if ((b == k) & expressed).any() else np.nan
                        for k in range(len(centers))])
        ok = ~np.isnan(med)
        trend = np.interp(loglen, centers[ok], med[ok])
        res = r - trend
        res[~expressed] = (res[expressed].min() if expressed.any() else 0.0) - 1.0
        out[:, j] = res
    return pd.DataFrame(out, index=x.index, columns=x.columns)
