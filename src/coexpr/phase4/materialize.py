"""Materialize all 24 Phase-3 development cohorts and historical Phase-3 benchmark cohorts from NCBI GEO.

Preserves all tracked curation tables in data/curation/ unchanged and verifies exact sample coverage
against data/curation/p3_samples.tsv (4,305 included development patients across 24 cohorts).

Usage:
    python -m coexpr.phase4.materialize [--jobs 6] [--include-p3-benchmark]
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
from pathlib import Path
import subprocess
import yaml

import numpy as np
import pandas as pd

from coexpr.curation.build_cohort import match_columns, read_counts, sample_table
from coexpr.curation.gene_mapping import GeneMapper, harmonize
from coexpr.curation.geo_search import series_dir
from coexpr.evaluate.microarray import _collapse, _series_meta, load_gse25066, load_ispy2
from coexpr.phase2.cohorts import read_matrix, to_genes
from coexpr.phase3.cohorts import EXPR, log2cpm, universe
from coexpr.phase3.newdata import symbols_to_ensembl

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data" / "raw"
CUR = ROOT / "data" / "curation"

PLATFORMS = ["GPL96", "GPL570", "GPL571", "GPL1352", "GPL6884", "GPL6480"]
P2_SERIES = ["GSE16446", "GSE20194", "GSE20271", "GSE22093", "GSE23988", "GSE32646", "GSE34138", "GSE50948", "GSE66305"]
P3B_ARRAYS = [("GSE37946", "GPL96"), ("GSE42822", "GPL96"), ("GSE41656", "GPL6884"),
              ("GSE231629", "GPL570"), ("GSE4779", "GPL1352")]


def gpl_url(gpl: str) -> str:
    num = gpl[3:]
    stub = "GPL" + (num[:-3] + "nnn" if len(num) > 3 else "nnn")
    return f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub}/{gpl}/annot/{gpl}.annot.gz"


def matrix_url(gse: str, suffix: str = "") -> str:
    name = f"{gse}{suffix}_series_matrix.txt.gz"
    return f"{series_dir(gse)}/matrix/{name}"


def suppl_url(gse: str, fname: str) -> str:
    return f"{series_dir(gse)}/suppl/{fname}"


def fetch_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    subprocess.run(["curl", "-sfL", "--retry", "5", "--retry-delay", "2", "-o", str(tmp), url], check=True)
    tmp.replace(dest)
    return dest


def build_download_plan(include_p3_bench: bool) -> list[tuple[str, Path]]:
    plan: list[tuple[str, Path]] = []
    for gpl in PLATFORMS:
        plan.append((gpl_url(gpl), RAW / "microarray" / f"{gpl}.annot.gz"))

    reg = yaml.safe_load((ROOT / "config/model_a_studies.yaml").read_text())
    for gse, cfg in reg["studies"].items():
        url = cfg.get("counts_url") or suppl_url(gse, cfg["counts_file"])
        plan.append((url, RAW / gse / cfg["counts_file"]))

    # Microarray cohorts: GSE25066, GSE41998, I-SPY2 (GSE194040), P2 arrays, P3 Part B
    plan.append((matrix_url("GSE25066"), RAW / "microarray" / "GSE25066_series_matrix.txt.gz"))
    plan.append((matrix_url("GSE41998"), RAW / "microarray" / "locked" / "GSE41998_series_matrix.txt.gz"))
    plan.append((suppl_url("GSE194040", "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz"),
                 RAW / "microarray" / "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz"))
    plan.append((matrix_url("GSE194040", "-GPL20078"), RAW / "microarray" / "GSE194040-GPL20078_series_matrix.txt.gz"))
    plan.append((matrix_url("GSE194040", "-GPL30493"), RAW / "microarray" / "GSE194040-GPL30493_series_matrix.txt.gz"))

    for gse in P2_SERIES:
        plan.append((matrix_url(gse), RAW / "microarray" / "p2" / f"{gse}_series_matrix.txt.gz"))
    for gse, _ in P3B_ARRAYS:
        plan.append((matrix_url(gse), RAW / "p3" / f"{gse}_series_matrix.txt.gz"))

    # P3 Part B RNA-seq: GSE243375, GSE123845
    plan.append((matrix_url("GSE243375"), RAW / "p3" / "GSE243375_series_matrix.txt.gz"))
    plan.append((suppl_url("GSE243375", "GSE243375_All_Sample_Raw_Counts.csv.gz"),
                 RAW / "p3" / "GSE243375_All_Sample_Raw_Counts.csv.gz"))
    plan.append((matrix_url("GSE123845"), RAW / "p3" / "GSE123845_series_matrix.txt.gz"))
    plan.append((suppl_url("GSE123845", "GSE123845_exp_tpm_matrix.csv.gz"),
                 RAW / "p3" / "GSE123845_exp_tpm_matrix.csv.gz"))

    if include_p3_bench:
        plan.append((matrix_url("GSE230881"), RAW / "p3" / "locked" / "GSE230881_series_matrix.txt.gz"))
        plan.append((matrix_url("GSE130786"), RAW / "p3" / "locked" / "GSE130786_series_matrix.txt.gz"))
        plan.append((suppl_url("GSE130786", "GSE130786_RAW.tar"), RAW / "p3" / "locked" / "GSE130786_RAW.tar"))
        plan.append((matrix_url("GSE109710"), RAW / "p3" / "locked" / "GSE109710_series_matrix.txt.gz"))
        plan.append((suppl_url("GSE109710", "GSE109710_raw_data.txt.gz"), RAW / "p3" / "locked" / "GSE109710_raw_data.txt.gz"))
    return plan


def save_expr(name: str, X: pd.DataFrame, uni: list[str]) -> None:
    EXPR.mkdir(parents=True, exist_ok=True)
    out = X.reindex(uni).astype("float32")
    out.columns = out.columns.astype(str)
    out.to_parquet(EXPR / f"{name}.parquet")


def materialize_rnaseq_registry(mapper: GeneMapper, uni: list[str], S: pd.DataFrame) -> None:
    reg = yaml.safe_load((ROOT / "config/model_a_studies.yaml").read_text())
    dst_ens = ROOT / "data" / "processed" / "counts_ensembl"
    dst_ens.mkdir(parents=True, exist_ok=True)
    for gse, cfg in reg["studies"].items():
        ens_p = dst_ens / f"{gse}.parquet"
        if not ens_p.exists():
            raw_p = RAW / gse / cfg["counts_file"]
            counts = read_counts(raw_p, cfg.get("gene_id_field"))
            meta_p = CUR / "metadata_raw" / f"{gse}.tsv"
            meta = pd.read_csv(meta_p, sep="\t", dtype=str) if meta_p.exists() else sample_table(gse)
            col2gsm = match_columns(counts, meta, cfg.get("id_regex"))
            matched_cols = [c for c in counts.columns if c in col2gsm]
            counts = counts.loc[:, matched_cols].rename(columns=col2gsm)
            if cfg["counts_type"] == "log2_processed":
                counts = 2 ** counts
            mapped, _ = harmonize(counts, mapper)
            if cfg["counts_type"] == "log2_processed":
                mapped = np.log2(mapped)
            mapped.to_parquet(ens_p)
        else:
            mapped = pd.read_parquet(ens_p)

        want = [s for s in S.index[S.cohort == gse] if s in mapped.columns]
        sub = mapped[want]
        if cfg["counts_type"] == "log2_processed":
            save_expr(gse, sub, uni)
        else:
            save_expr(gse, log2cpm(sub), uni)
        print(f"  [RNA-seq] {gse}: {len(want)} samples materialized", flush=True)


def materialize_all_dev(mapper: GeneMapper, uni: list[str]) -> None:
    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    materialize_rnaseq_registry(mapper, uni, S)

    # GSE41998
    p41 = RAW / "microarray" / "locked" / "GSE41998_series_matrix.txt.gz"
    g41 = to_genes(read_matrix(p41), "GPL571", mapper)
    want = [s for s in S.index[S.cohort == "GSE41998"] if s in g41.columns]
    save_expr("GSE41998", g41[want], uni)
    print(f"  [Array] GSE41998: {len(want)} samples", flush=True)

    # GSE25066
    X25, _, _ = load_gse25066(mapper)
    save_expr("GSE25066", X25, uni)
    print(f"  [Array] GSE25066: {X25.shape[1]} samples", flush=True)

    # I-SPY2
    Xis, _, _ = load_ispy2(mapper)
    save_expr("I-SPY2", Xis, uni)
    print(f"  [Array] I-SPY2: {Xis.shape[1]} samples", flush=True)

    # P2 GEO microarrays
    for gse in P2_SERIES:
        if gse not in set(S.cohort):
            continue
        p = RAW / "microarray" / "p2" / f"{gse}_series_matrix.txt.gz"
        plat = S.loc[S.cohort == gse, "platform"].iloc[0]
        ge = to_genes(read_matrix(p), plat, mapper)
        save_expr(gse, ge, uni)
        print(f"  [Array] {gse} ({plat}): {ge.shape[1]} samples", flush=True)

    # P3 Part B microarrays
    for gse, plat in P3B_ARRAYS:
        p = RAW / "p3" / f"{gse}_series_matrix.txt.gz"
        ge = to_genes(read_matrix(p), plat, mapper)
        save_expr(gse, ge, uni)
        print(f"  [Array] {gse} ({plat}): {ge.shape[1]} samples", flush=True)

    # GSE243375
    m, _ = _series_meta(RAW / "p3" / "GSE243375_series_matrix.txt.gz")
    titles = next(l for l in gzip.open(RAW / "p3" / "GSE243375_series_matrix.txt.gz", "rt")
                  if l.startswith("!Sample_title"))
    m["title"] = [t.strip().strip('"') for t in titles.split("\t")[1:]]
    pre = m.loc[m.index.intersection(S.index[S.cohort == "GSE243375"])]
    cnt = pd.read_csv(RAW / "p3" / "GSE243375_All_Sample_Raw_Counts.csv.gz", index_col=0)
    cnt.columns = [c[1:] if c.startswith("X") else c for c in cnt.columns]
    cnt.columns = [c.replace("site_", "site").replace("_core_", "_core") for c in cnt.columns]
    x = symbols_to_ensembl(cnt[pre.title.tolist()].set_axis(pre.index, axis=1), mapper)
    save_expr("GSE243375", log2cpm(x), uni)
    print(f"  [RNA-seq] GSE243375: {x.shape[1]} samples", flush=True)

    # GSE123845
    m, _ = _series_meta(RAW / "p3" / "GSE123845_series_matrix.txt.gz")
    titles = next(l for l in gzip.open(RAW / "p3" / "GSE123845_series_matrix.txt.gz", "rt")
                  if l.startswith("!Sample_title"))
    m["title"] = [t.strip().strip('"') for t in titles.split("\t")[1:]]
    m = m.loc[m.index.intersection(S.index[S.cohort == "GSE123845"])]
    tpm = pd.read_csv(RAW / "p3" / "GSE123845_exp_tpm_matrix.csv.gz", index_col=0)
    x = symbols_to_ensembl(tpm[m.title.tolist()].set_axis(m.index, axis=1), mapper)
    save_expr("GSE123845", np.log2(x + 1), uni)
    print(f"  [RNA-seq] GSE123845: {x.shape[1]} samples", flush=True)

    # Verify 100% coverage of all 4,305 included samples
    inc = S[S.include]
    missing = 0
    for coh, grp in inc.groupby("cohort"):
        p = EXPR / f"{coh}.parquet"
        assert p.exists(), f"Missing parquet for {coh}"
        cols = set(pd.read_parquet(p).columns.astype(str))
        miss = set(grp.index.astype(str)) - cols
        if miss:
            print(f"  WARNING {coh} missing {len(miss)} samples: {list(miss)[:5]}")
            missing += len(miss)
    assert missing == 0, f"Total missing included samples: {missing}"
    print(f"VERIFIED: All {len(inc)} included development samples across {inc.cohort.nunique()} cohorts materialized!", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--include-p3-benchmark", action="store_true")
    args = ap.parse_args()

    plan = build_download_plan(args.include_p3_benchmark)
    print(f"Downloading {len(plan)} raw expression / annotation files with {args.jobs} workers...", flush=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(fetch_file, url, dest): dest.name for url, dest in plan}
        for i, f in enumerate(as_completed(futs), 1):
            p = f.result()
            if i % 5 == 0 or i == len(plan):
                print(f"  downloaded {i}/{len(plan)} (latest: {p.name}, {p.stat().st_size / 1e6:.1f} MB)", flush=True)

    mapper, uni = GeneMapper(), universe()
    materialize_all_dev(mapper, uni)
    if args.include_p3_benchmark:
        from coexpr.phase3.locked_test import curate as curate_p3_bench
        curate_p3_bench()


if __name__ == "__main__":
    main()
