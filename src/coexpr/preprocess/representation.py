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
    return pd.read_csv(ROOT / "data/reference/ensembl116_gene_lengths.tsv", sep="\t",
                       index_col=0).union_exon_length


def length_normalize(counts: pd.DataFrame, lengths: pd.Series) -> pd.DataFrame:
    """counts / gene length. Per-sample scaling (as in TPM) does not change within-sample ranks."""
    return counts.div(lengths.reindex(counts.index), axis=0)


def within_sample_ranks(x: pd.DataFrame) -> pd.DataFrame:
    """Ranks within each sample (column), ties averaged, scaled to (0, 1]."""
    return x.rank(axis=0, method="average") / x.shape[0]


def log2_to_linear(x: pd.DataFrame) -> pd.DataFrame:
    return np.exp2(x)
