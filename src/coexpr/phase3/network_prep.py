"""P3.5: network v2 inputs (docs/P3_model_protocol.md). Label-free.

Writes data/processed/phase3/network/all/{genes.tsv, <set>.tsv.gz}: samples x genes, per-gene ranks across the
cohort's samples after within-sample ranking and cohort x subtype centring. Set names start with "GSE" for the R script
(I-SPY2 -> GSE194040).

Usage:
    python -m coexpr.phase3.network_prep
"""
from __future__ import annotations

import pandas as pd

from coexpr.phase3.cohorts import CUR, EXPR, OUT

NET = OUT / "network" / "all"
MIN_N, N_GENES = 80, 5000


def main() -> None:
    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    S = S[S.include]
    allc = sorted(S.cohort.unique())
    X = {c: pd.read_parquet(EXPR / f"{c}.parquet")[S.index[S.cohort == c]] for c in allc}
    common = set.intersection(*[set(x.index[x.notna().all(axis=1)]) for x in X.values()])
    common = sorted(common)
    sets = [c for c in allc if (S.cohort == c).sum() >= MIN_N]
    rep, var = {}, {}
    for c in sets:
        r = X[c].loc[common].rank(axis=0)                               # within-sample ranks
        sub = S.subtype.reindex(r.columns)
        r = r - r.T.groupby(sub.to_numpy()).transform("mean").T          # cohort x subtype centring
        rep[c], var[c] = r, r.var(axis=1)
    v = pd.DataFrame(var).median(axis=1).sort_values(ascending=False)
    genes = v.index[:N_GENES].tolist()
    NET.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"ensembl_gene_id": genes}).to_csv(NET / "genes.tsv", sep="\t", index=False)
    for c in sets:
        name = "GSE194040" if c == "I-SPY2" else c
        rep[c].loc[genes].T.rank(axis=0).to_csv(NET / f"{name}.tsv.gz", sep="\t")
    print(f"{len(common)} genes on all platforms; {len(sets)} sets; kept {len(genes)}")


if __name__ == "__main__":
    main()
