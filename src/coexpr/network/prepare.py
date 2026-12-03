"""O5 inputs: representation matrices, LODO folds, inside-fold gene filter (label-blind).

Writes data/processed/o5/<fold>/<GSE>.tsv.gz  (samples x genes, per-gene ranks across the
study's samples, i.e. Spearman-ready) and genes.tsv for every fold:
  fold "lodo_<GSE>" = all training studies except <GSE>;  fold "all" = every training study.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.preprocess.representation import (length_bins, length_normalize, load_lengths,
                                              remove_length_trend, within_sample_ranks)

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data/curation"
OUT = ROOT / "data/processed/o5"
REP_DIR = ROOT / "data/processed/representation"

MIN_EXPRESSED_FRAC = 0.5
N_GENES = 5000


def representation(gse: str, gsm: list[str], universe: list[str], kind: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Returns (features genes x samples, raw expression on universe for the expressed filter)."""
    x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet").reindex(universe)[gsm]
    lengths = load_lengths().reindex(universe)
    tpm = length_normalize(x, lengths)
    if kind == "length_trend_removed":
        z = remove_length_trend(tpm, lengths, length_bins(lengths))
    elif kind == "length_normalized":
        z = tpm
    else:
        z = x
    return within_sample_ranks(z), x


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="A")
    args = ap.parse_args()
    kind = (CUR / f"representation_{args.model}.txt").read_text().strip()
    universe = pd.read_csv(CUR / f"gene_universe_{args.model}.tsv", sep="\t").ensembl_gene_id.tolist()
    s = pd.read_csv(CUR / f"samples_{args.model}.tsv", sep="\t")
    train = s[(s.role == "train") & s.include]
    studies = sorted(train.gse.unique())

    rep, raw = {}, {}
    REP_DIR.mkdir(parents=True, exist_ok=True)
    for gse in studies:
        rep[gse], raw[gse] = representation(gse, train[train.gse == gse].gsm.tolist(), universe, kind)
        rep[gse].to_parquet(REP_DIR / f"{gse}.parquet")

    folds = {f"lodo_{g}": [x for x in studies if x != g] for g in studies}
    folds["all"] = studies
    for fold, members in folds.items():
        expressed = np.logical_and.reduce([(raw[g] > 0).mean(axis=1) >= MIN_EXPRESSED_FRAC for g in members])
        var = pd.concat([rep[g].var(axis=1) for g in members], axis=1).median(axis=1)
        genes = var[expressed].sort_values(ascending=False).index[:N_GENES]
        d = OUT / fold
        d.mkdir(parents=True, exist_ok=True)
        pd.Series(genes, name="ensembl_gene_id").to_csv(d / "genes.tsv", sep="\t", index=False)
        for g in members:
            # per-gene ranks across the study's samples -> Pearson on these = Spearman
            m = rep[g].loc[genes].T.rank(axis=0, method="average")
            m.to_csv(d / f"{g}.tsv.gz", sep="\t")
        print(f"{fold}: studies={members} expressed={int(expressed.sum())} kept={len(genes)}")


if __name__ == "__main__":
    main()
