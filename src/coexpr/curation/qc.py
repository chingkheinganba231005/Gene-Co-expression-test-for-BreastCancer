"""O2 (final): pre-declared sample QC and cross-study duplicate check.

Rules are documented in docs/curation_rules.md ("Sample QC rule") and are label-blind.
Reads   data/curation/samples_<model>.tsv, data/processed/counts_ensembl/<GSE>.parquet,
        data/curation/gene_universe_<model>.tsv
Writes  data/curation/samples_<model>.tsv        (updated include / reason / role + QC metrics)
        data/curation/qc_<model>_duplicates.tsv  top cross-study sample pairs

Usage:
    python -m coexpr.curation.qc --registry config/model_a_studies.yaml \
        --extra-dup-check GSE191127:GSE191127_readcounts_prepost.txt.gz:_B_
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .build_cohort import download, read_counts
from .gene_mapping import GeneMapper, harmonize

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"

MIN_DEPTH = 1_000_000          # counts assigned to universe genes
MIN_DETECTED_FRAC = 0.50       # universe genes with count >= 1
OUTLIER_MAD = 5.0              # robust z threshold on median within-study correlation


def ranks(x: pd.DataFrame) -> np.ndarray:
    """Within-sample ranks (genes x samples), centred and scaled so that X.T @ X / n = Spearman."""
    r = np.array(x.rank(axis=0, method="average"), dtype=float, copy=True)
    r -= r.mean(axis=0)
    r /= np.sqrt((r ** 2).sum(axis=0))
    return r


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", default="config/model_a_studies.yaml")
    ap.add_argument("--extra-dup-check", nargs="*", default=[],
                    help="GSE:file:column_substring for excluded studies to include in the duplicate check")
    args = ap.parse_args()
    reg = yaml.safe_load(open(ROOT / args.registry))
    model = reg["model"]
    samples = pd.read_csv(CUR / f"samples_{model}.tsv", sep="\t")
    universe = pd.read_csv(CUR / f"gene_universe_{model}.tsv", sep="\t").ensembl_gene_id.tolist()

    # candidates = samples excluded only (if at all) by the provisional keep-first replicate rule
    cand = samples[samples.include | (samples.reason == "REPLICATE")].copy()
    exprs, metrics = {}, []
    for gse, grp in cand.groupby("gse"):
        x = pd.read_parquet(ROOT / "data/processed/counts_ensembl" / f"{gse}.parquet")
        x = x.reindex(universe).loc[:, grp.gsm]
        missing_genes = int(x.isna().all(axis=1).sum())
        if missing_genes:
            print(f"{gse}: {missing_genes} universe genes absent (ranked as 0 for QC only)")
        x = x.fillna(0)
        exprs[gse] = x
        is_counts = reg["studies"][gse]["counts_type"] != "log2_processed"
        m = pd.DataFrame({"gsm": x.columns})
        m["universe_depth"] = x.sum().to_numpy() if is_counts else np.nan
        m["detected_frac"] = (x >= 1).mean().to_numpy() if is_counts else np.nan
        r = ranks(x)
        c = r.T @ r
        np.fill_diagonal(c, np.nan)
        med = np.nanmedian(c, axis=1)
        mad = np.median(np.abs(med - np.median(med))) * 1.4826
        m["median_within_corr"] = med
        m["outlier_z"] = (med - np.median(med)) / mad if mad > 0 else 0.0
        metrics.append(m)
    met = pd.concat(metrics)
    samples = samples.drop(columns=[c for c in met.columns if c != "gsm" and c in samples],
                           errors="ignore").merge(met, on="gsm", how="left")

    # ---- apply pre-declared rules to candidates
    is_cand = samples.gsm.isin(cand.gsm)
    samples.loc[is_cand, ["include", "reason"]] = [True, ""]
    def fail(mask, code):
        m = is_cand & mask & samples.include
        samples.loc[m, ["include", "reason"]] = [False, code]
        # training samples that fail QC become the stress-test set; locked test samples never move
        samples.loc[m & (samples.role == "train"), "role"] = "quarantine"
    fail(samples.universe_depth < MIN_DEPTH, "QC_DEPTH")
    fail(samples.detected_frac < MIN_DETECTED_FRAC, "QC_COMPLEXITY")
    fail(samples.outlier_z < -OUTLIER_MAD, "QC_OUTLIER")
    # replicates: keep the largest library (log2 cohorts: first) among QC-passing samples
    keep = (samples[is_cand & samples.include]
            .sort_values("universe_depth", ascending=False, na_position="last")
            .drop_duplicates(["gse", "patient"]).gsm)
    rep = is_cand & samples.include & ~samples.gsm.isin(keep)
    samples.loc[rep, ["include", "reason"]] = [False, "REPLICATE"]
    samples.to_csv(CUR / f"samples_{model}.tsv", sep="\t", index=False)

    # ---- cross-study duplicate check (all candidate samples + extra studies)
    pool = {g: exprs[g] for g in exprs}
    mapper = None
    for spec in args.extra_dup_check:
        gse, fname, sub = spec.split(":")
        mapper = mapper or GeneMapper()
        path, _ = download(gse, fname)
        raw = read_counts(path)
        raw = raw.loc[:, [c for c in raw.columns if sub in c]]
        mapped, _ = harmonize(raw, mapper)
        pool[gse] = mapped.reindex(universe).fillna(0)
    names = [(g, s) for g, x in pool.items() for s in x.columns]
    r = np.hstack([ranks(x) for x in pool.values()])
    c = r.T @ r
    study = np.array([g for g, _ in names])
    cross = study[:, None] != study[None, :]
    iu = np.triu_indices(len(names), 1)
    pairs = pd.DataFrame({"a": [names[i] for i in iu[0]], "b": [names[j] for j in iu[1]],
                          "spearman": c[iu], "cross_study": cross[iu]})
    within_nn = pd.Series({names[i]: np.nanmax(np.where(~cross[i] & (np.arange(len(names)) != i),
                                                        c[i], np.nan)) for i in range(len(names))})
    xs = pairs[pairs.cross_study].sort_values("spearman", ascending=False)
    bg = xs.spearman
    xs["robust_z_vs_cross_background"] = (xs.spearman - bg.median()) / (
        1.4826 * np.median(np.abs(bg - bg.median())))
    xs["a_within_study_nearest"] = xs.a.map(within_nn)
    xs.head(200).to_csv(CUR / f"qc_{model}_duplicates.tsv", sep="\t", index=False)

    print(samples[is_cand].groupby(["gse", "include", "reason"]).size().to_string())
    print("\nQC metrics (candidates):")
    print(samples[is_cand].groupby("gse")[["universe_depth", "detected_frac", "median_within_corr"]]
          .describe().loc[:, (slice(None), ["min", "50%"])].round(3).to_string())
    print(f"\ncross-study Spearman: median {bg.median():.3f}, 99.9th pct {bg.quantile(.999):.3f}")
    print("top cross-study pairs:")
    print(xs.head(12)[["a", "b", "spearman", "robust_z_vs_cross_background",
                       "a_within_study_nearest"]].to_string(index=False))


if __name__ == "__main__":
    main()
