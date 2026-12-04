"""P3.5 network v2: stability filter, hub-score features and report (docs/P3_model_protocol.md).

Inputs : data/processed/phase3/network/all/result/{modules,hubs,kme,run_info}.tsv and
         bootstrap_jaccard*.tsv (main run + worker runs of consensus_wgcna_v2.R).
Outputs: data/processed/phase3/network/all/result/stability.tsv
         data/processed/phase3/network_v2_features.json   {"stable": [...], "gene_sets": {M: [ensembl]}}
         data/processed/phase3/network_v2_hubscores.parquet   Model A v2 development samples
         data/processed/mb/network_v2_hubscores.parquet       Model B development samples
         docs/reports/P3_network.md, data/curation/p3_network_modules.tsv

Usage:
    python -m coexpr.phase3.network_v2 [--min-boot 20]
"""
from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

from coexpr.phase3.cohorts import CUR, EXPR, OUT, ROOT, universe
from coexpr.phase3.features import compute

NET = OUT / "network" / "all"
RES = NET / "result"
MB = ROOT / "data" / "processed" / "mb"
MIN_HUBS, STABLE = 10, 0.5


def stability(min_boot: int) -> pd.DataFrame:
    parts = [pd.read_csv(p, sep="\t") for p in sorted(RES.glob("bootstrap_jaccard*.tsv"))]
    J = pd.concat(parts).drop_duplicates("resample").set_index("resample").sort_index()
    assert len(J) >= min_boot, f"only {len(J)} resamples finished"
    st = pd.DataFrame({"module": [int(c[1:]) for c in J.columns], "median_jaccard": J.median().to_numpy(),
                       "q25": J.quantile(0.25).to_numpy(), "n_resamples": len(J)})
    st["unstable"] = st.median_jaccard < STABLE
    st.to_csv(RES / "stability.tsv", sep="\t", index=False)
    return st


def hub_sets(mods: list[int]) -> dict[str, list[str]]:
    hubs = pd.read_csv(RES / "hubs.tsv", sep="\t")
    kme = pd.read_csv(RES / "kme.tsv", sep="\t")
    out = {}
    for m in mods:
        h = hubs[hubs.module == m].ensembl_gene_id.tolist()
        if len(h) < MIN_HUBS:  # O7 fallback: top MIN_HUBS by consensus kME
            k = kme[kme.module == m].sort_values("kME_consensus", ascending=False)
            h = k.ensembl_gene_id.head(MIN_HUBS).tolist()
        out[f"M{m}"] = h
    return out


def score_store(sets: dict, samples: pd.DataFrame, expr_dir, platform_of) -> pd.DataFrame:
    uni, feats = universe(), []
    for c in sorted(samples.cohort.unique()):
        X = pd.read_parquet(expr_dir / f"{c}.parquet")
        F, _ = compute(X, platform_of(c), sets, uni)
        F.index = X.columns
        feats.append(F)
    F = pd.concat(feats)
    F.index = F.index.astype(str)
    F.index.name = "sample"
    return F


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-boot", type=int, default=20)
    a = ap.parse_args()
    mods = pd.read_csv(RES / "modules.tsv", sep="\t")
    info = pd.read_csv(RES / "run_info.tsv", sep="\t").set_index("key").value
    st = stability(a.min_boot)
    stable = [int(m) for m in st.module[~st.unstable]]
    sets_all = hub_sets(sorted(st.module))
    sets = {f"M{m}": sets_all[f"M{m}"] for m in stable}
    (OUT / "network_v2_features.json").write_text(json.dumps({"stable": list(sets), "gene_sets": sets}, indent=1))

    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str})
    plat = S.groupby("cohort").platform.first().replace({"RNA-seq log2": "RNA-seq"})
    F = score_store(sets, S, EXPR, plat.get)
    F.to_parquet(OUT / "network_v2_hubscores.parquet")
    if (MB / "expr").exists():
        M = pd.read_csv(CUR / "mb_samples.tsv", sep="\t", index_col=0)
        Fb = score_store(sets, M, MB / "expr", lambda c: "RNA-seq")
        Fb.to_parquet(MB / "network_v2_hubscores.parquet")

    # ---------------------------------------------------------------- report
    ann_p = CUR / "module_annotation_A_v2.tsv"
    ann = pd.read_csv(ann_p, sep="\t").set_index("module") if ann_p.exists() else None
    size = mods[mods.module > 0].module.value_counts()
    rows = []
    for r in st.itertuples():
        m = f"M{r.module}"
        rows.append({"module": m, "genes": int(size.get(r.module, 0)), "hubs": len(sets_all[m]),
                     "median Jaccard": round(r.median_jaccard, 2), "q25": round(r.q25, 2),
                     "kept": "yes" if not r.unstable else "no",
                     "label": ann.label.get(m, "") if ann is not None else "",
                     "top hubs": ann.top_hubs.get(m, "") if ann is not None else ""})
    T = pd.DataFrame(rows)
    T.to_csv(CUR / "p3_network_modules.tsv", sep="\t", index=False)
    base = pd.read_parquet(OUT / "features_v2.parquet")
    inc = S[S.include].set_index("sample")
    j = F.join(base[["prolif", "immune", "er", "her2amp"]]).loc[inc.index]
    jc = j - j.groupby((inc.cohort + "|" + inc.subtype).to_numpy()).transform("mean")
    corr = jc.corr(method="spearman").loc[list(sets), ["prolif", "immune", "er", "her2amp"]].round(2)
    md = ["# P3.5 — network v2", "",
          "Protocol: `docs/P3_model_protocol.md` (network v2). No outcome was used.", "",
          f"- Sets: {len(info['studies'].split(','))} cohorts ({info['studies']}).",
          f"- Genes: {int(info['n_genes']):,}; modules: {int(info['n_modules'])}; "
          f"unassigned (grey): {int(info['n_grey']):,}.",
          f"- Soft-threshold powers: {info['powers']}.",
          f"- Stability: {int(st.n_resamples.iloc[0])} resamples (cohorts with replacement, then patients "
          f"within each drawn cohort); a module is kept if its median best-match Jaccard ≥ {STABLE}.",
          f"- **Kept: {len(stable)} of {len(st)} modules.**", "",
          T.to_markdown(index=False), "",
          "## Hub scores of the kept modules vs the existing signatures",
          "Spearman correlation across included v2 development patients, after centring within "
          "cohort × subtype. A module that is mostly a copy of proliferation or immune cannot add much.", "",
          corr.to_markdown(), ""]
    (ROOT / "docs" / "reports" / "P3_network.md").write_text("\n".join(md) + "\n")
    print(T.to_string(index=False))
    print(corr)


if __name__ == "__main__":
    main()
