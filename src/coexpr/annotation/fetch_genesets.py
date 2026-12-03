"""O6: fetch and pin the gene-set sources named in docs/O6_annotation_protocol.md.

Files go to data/reference/annotation/ (not tracked); sha256, size, retrieval date and the
source's own version string go to data/curation/annotation_manifest.tsv (tracked).

Usage:
    python -m coexpr.annotation.fetch_genesets [--force]
"""
from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import re
import subprocess
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[3]
DIR = ROOT / "data" / "reference" / "annotation"
MANIFEST = ROOT / "data" / "curation" / "annotation_manifest.tsv"
MSIGDB_RELEASE = "2026.2.Hs"

SOURCES = {
    f"h.all.v{MSIGDB_RELEASE}.symbols.gmt":
        f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_RELEASE}/"
        f"h.all.v{MSIGDB_RELEASE}.symbols.gmt",
    "Ensembl2Reactome_All_Levels.txt": "https://reactome.org/download/current/Ensembl2Reactome_All_Levels.txt",
    "goa_human.gaf.gz": "https://current.geneontology.org/annotations/goa_human.gaf.gz",
    "go-basic.obo": "https://current.geneontology.org/ontology/go-basic.obo",
}


def version_of(name: str) -> str:
    p = DIR / name
    if name.startswith("h.all"):
        return f"MSigDB {MSIGDB_RELEASE}"
    if name.startswith("Ensembl2Reactome"):
        try:
            v = requests.get("https://reactome.org/ContentService/data/database/version", timeout=30).text
            return f"Reactome release {v.strip()}"
        except requests.RequestException:
            return "Reactome (version lookup failed)"
    if name.endswith(".gaf.gz"):
        with gzip.open(p, "rt") as fh:
            for line in fh:
                if not line.startswith("!"):
                    break
                m = re.match(r"!\s*date-generated:\s*(\S+)", line)
                if m:
                    return f"GOA human, generated {m.group(1)}"
        return "GOA human"
    if name.endswith(".obo"):
        with open(p) as fh:
            for line in fh:
                if line.startswith("data-version:"):
                    return "GO " + line.split(":", 1)[1].strip()
                if line.startswith("[Term]"):
                    break
    return ""


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    force = ap.parse_args().force
    DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, url in SOURCES.items():
        p = DIR / name
        if force or not p.exists():
            print(f"fetching {name}", flush=True)
            subprocess.run(["curl", "-sfL", "--retry", "5", "-o", str(p), url], check=True)
        rows.append({"file": name, "source_url": url, "version": version_of(name),
                     "bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                     "retrieved": dt.date.fromtimestamp(p.stat().st_mtime).isoformat()})
    m = pd.DataFrame(rows)
    m.to_csv(MANIFEST, sep="\t", index=False)
    print(m.drop(columns="sha256").to_string())


if __name__ == "__main__":
    main()
