"""Fetch reference tables used by gene_mapping (all written to data/reference/).

  ensembl_old_names.tsv : gene_id, gene_name, release  for older Ensembl releases
                          (resolves retired IDs and clone-based names such as RP11-...)
  ncbi_gene2ensembl_human.tsv : Entrez GeneID -> Ensembl gene (resolves LOC<id> symbols)

Usage:
    python -m coexpr.curation.fetch_references --releases 65-115
"""
from __future__ import annotations

import argparse
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

REF = Path(__file__).resolve().parents[3] / "data" / "reference"
FTP = "https://ftp.ensembl.org/pub"


def gtf_url(release: int) -> str:
    asm = "GRCh37" if release <= 75 else "GRCh38"
    idx = requests.get(f"{FTP}/release-{release}/gtf/homo_sapiens/", timeout=60).text
    names = re.findall(rf'href="(Homo_sapiens\.{asm}\.{release}\.gtf\.gz)"', idx)
    if not names:
        names = re.findall(r'href="(Homo_sapiens\.[^"]+\.gtf\.gz)"', idx)
        names = [n for n in names if "abinitio" not in n and "chr" not in n] or names
    return f"{FTP}/release-{release}/gtf/homo_sapiens/{names[0]}"


def _stream_lines(url: str, grep: str | None = None):
    """Yield decompressed lines via curl | zcat (robust for large files); retried by callers."""
    cmd = f"curl -sfL --retry 5 '{url}' | zcat" + (f" | grep -E '{grep}'" if grep else "")
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    yield from p.stdout
    if p.wait() not in (0, 1):  # grep exits 1 when nothing matched
        raise RuntimeError(f"stream failed: {url}")


def gene_names(release: int) -> pd.DataFrame:
    out = REF / "old_releases" / f"genes_{release}.tsv"
    if out.exists():
        return pd.read_csv(out, sep="\t", dtype=str)
    for attempt in range(4):
        try:
            rows = {}
            # releases < 75 have no 'gene' feature lines; every exon line carries gene_id/gene_name
            feature = "gene" if release >= 75 else "exon"
            for line in _stream_lines(gtf_url(release), grep=f"\t{feature}\t"):
                attrs = line.split("\t")[8]
                gid = re.search(r'gene_id "([^"]+)"', attrs).group(1)
                nm = re.search(r'gene_name "([^"]+)"', attrs)
                rows.setdefault(gid, nm.group(1) if nm else "")
            if len(rows) < 30000:
                raise RuntimeError(f"release {release}: only {len(rows)} genes")
            break
        except Exception as e:  # noqa: BLE001
            print(f"release {release} attempt {attempt + 1} failed: {e}", flush=True)
            time.sleep(10 * (attempt + 1))
    else:
        raise RuntimeError(f"release {release} failed")
    df = pd.DataFrame({"gene_id": list(rows), "gene_name": list(rows.values())})
    df["release"] = str(release)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, sep="\t", index=False)
    print(f"release {release}: {len(df)} genes", flush=True)
    return df


def gene2ensembl() -> None:
    out = REF / "ncbi_gene2ensembl_human.tsv"
    if out.exists():
        return
    rows = set()
    url = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2ensembl.gz"
    for line in _stream_lines(url, grep="^9606\t"):
        f = line.split("\t")
        rows.add((f[1], f[2]))
    pd.DataFrame(sorted(rows), columns=["entrez_id", "ensembl_gene_id"]).to_csv(
        out, sep="\t", index=False)
    print(f"gene2ensembl: {len(rows)} human pairs", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--releases", default="65-115")
    a, b = map(int, ap.parse_args().releases.split("-"))
    with ThreadPoolExecutor(4) as ex:
        fut = ex.submit(gene2ensembl)
        frames = list(ex.map(gene_names, range(a, b + 1)))
        fut.result()
    pd.concat(frames).to_csv(REF / "ensembl_old_names.tsv", sep="\t", index=False)
    print("done", flush=True)


if __name__ == "__main__":
    main()
