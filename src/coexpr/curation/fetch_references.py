"""Fetch and pin the reference tables used by gene_mapping (written to data/reference/).

  hgnc_complete_set.txt        HGNC approved symbols, previous symbols, aliases, Ensembl IDs
  ensembl<R>_genes.tsv         gene_id, gene_name, biotype, seqname for Ensembl release R
  ncbi_gene2ensembl_human.tsv  Entrez GeneID -> Ensembl gene (resolves LOC<id> symbols)

A manifest with sha256, size and retrieval date of each file is written to
data/curation/gene_mapping/reference_manifest.tsv (tracked in git), so every mapping run
records exactly which reference snapshot it used.

Usage:
    python -m coexpr.curation.fetch_references [--force]
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import re
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
REF = ROOT / "data" / "reference"
MANIFEST = ROOT / "data" / "curation" / "gene_mapping" / "reference_manifest.tsv"
ENSEMBL_RELEASE = 116

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
ENSEMBL_GTF = (f"https://ftp.ensembl.org/pub/release-{ENSEMBL_RELEASE}/gtf/homo_sapiens/"
               f"Homo_sapiens.GRCh38.{ENSEMBL_RELEASE}.chr_patch_hapl_scaff.gtf.gz")
GENE2ENSEMBL_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz"


def _stream_lines(url: str, grep: str | None = None):
    """Yield decompressed lines via curl | zcat (robust for large files)."""
    cmd = f"curl -sfL --retry 5 '{url}' | zcat" + (f" | grep -E '{grep}'" if grep else "")
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait() not in (0, 1):  # grep exits 1 when nothing matched
        raise RuntimeError(f"stream failed: {url}")


def fetch_hgnc(out: Path) -> None:
    subprocess.run(["curl", "-sfL", "--retry", "5", "-o", str(out), HGNC_URL], check=True)


def fetch_ensembl_genes(out: Path) -> None:
    rows = []
    for line in _stream_lines(ENSEMBL_GTF, grep="\tgene\t"):
        f = line.rstrip("\n").split("\t")
        a = f[8]
        gid = re.search(r'gene_id "([^"]+)"', a).group(1)
        nm = re.search(r'gene_name "([^"]+)"', a)
        bt = re.search(r'gene_biotype "([^"]+)"', a)
        rows.append((gid, nm.group(1) if nm else "", bt.group(1) if bt else "", f[0]))
    if len(rows) < 60000:
        raise RuntimeError(f"only {len(rows)} genes parsed from {ENSEMBL_GTF}")
    pd.DataFrame(rows, columns=["gene_id", "gene_name", "biotype", "seqname"]).to_csv(
        out, sep="\t", index=False)


def fetch_gene_lengths(out: Path) -> None:
    """Union-of-exons length per gene (bp), the standard gene length for length normalization."""
    exons: dict[str, list[tuple[int, int]]] = {}
    for line in _stream_lines(ENSEMBL_GTF, grep="\texon\t"):
        f = line.split("\t")
        gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        exons.setdefault(gid, []).append((int(f[3]), int(f[4])))
    rows = []
    for gid, iv in exons.items():
        iv.sort()
        total, cs, ce = 0, iv[0][0], iv[0][1]
        for a, b in iv[1:]:
            if a > ce + 1:
                total += ce - cs + 1
                cs, ce = a, b
            else:
                ce = max(ce, b)
        rows.append((gid, total + ce - cs + 1))
    pd.DataFrame(rows, columns=["gene_id", "union_exon_length"]).to_csv(out, sep="\t", index=False)


def fetch_gene2ensembl(out: Path) -> None:
    rows = set()
    for line in _stream_lines(GENE2ENSEMBL_URL, grep="^9606\t"):
        f = line.split("\t")
        rows.add((f[1], f[2]))
    pd.DataFrame(sorted(rows), columns=["entrez_id", "ensembl_gene_id"]).to_csv(
        out, sep="\t", index=False)


def write_manifest() -> pd.DataFrame:
    rows = []
    for name, url in (("hgnc_complete_set.txt", HGNC_URL),
                      (f"ensembl{ENSEMBL_RELEASE}_genes.tsv", ENSEMBL_GTF),
                      ("ncbi_gene2ensembl_human.tsv", GENE2ENSEMBL_URL),
                      (f"ensembl{ENSEMBL_RELEASE}_gene_lengths.tsv", ENSEMBL_GTF)):
        p = REF / name
        rows.append({"file": name, "source_url": url, "bytes": p.stat().st_size,
                     "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                     "retrieved": dt.date.fromtimestamp(p.stat().st_mtime).isoformat()})
    hg = pd.read_csv(REF / "hgnc_complete_set.txt", sep="\t", dtype=str,
                     usecols=["date_modified"], low_memory=False)
    rows[0]["snapshot_note"] = f"latest HGNC date_modified in file: {hg.date_modified.max()}"
    rows[1]["snapshot_note"] = f"Ensembl release {ENSEMBL_RELEASE} (GRCh38)"
    m = pd.DataFrame(rows)
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    m.to_csv(MANIFEST, sep="\t", index=False)
    return m


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="re-download even if files exist")
    force = ap.parse_args().force
    REF.mkdir(parents=True, exist_ok=True)
    for name, fn in (("hgnc_complete_set.txt", fetch_hgnc),
                     (f"ensembl{ENSEMBL_RELEASE}_genes.tsv", fetch_ensembl_genes),
                     ("ncbi_gene2ensembl_human.tsv", fetch_gene2ensembl),
                     (f"ensembl{ENSEMBL_RELEASE}_gene_lengths.tsv", fetch_gene_lengths)):
        if force or not (REF / name).exists():
            print(f"fetching {name}", flush=True)
            fn(REF / name)
    print(write_manifest().to_string())


if __name__ == "__main__":
    main()
