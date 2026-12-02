"""O1: discover candidate GEO series (breast cancer, human, RNA-seq) with treatment outcomes.

For each candidate series we download only the series-matrix *header* (sample
annotations, no expression values) and screen it against the curation rules:
  - outcome label present (pCR / RCB / response / relapse / recurrence / RFS / DFS ...)
  - tumour tissue (not cell lines, xenografts, organoids)
  - enough patients
  - raw data available (supplementary counts and/or SRA reads)

Output: a screening table (one row per series) with a decision and reason.

Usage:
    python -m coexpr.curation.geo_search --out data/curation/geo_screen.tsv
"""
from __future__ import annotations

import argparse
import gzip
import io
import re
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import requests

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"

QUERY = (
    '(breast cancer[All Fields] OR breast carcinoma[All Fields] OR breast neoplasms[MeSH Terms]) '
    'AND "Homo sapiens"[Organism] '
    'AND "expression profiling by high throughput sequencing"[DataSet Type] '
    'AND gse[Entry Type] '
    'AND (neoadjuvant OR chemotherapy OR recurrence OR relapse OR resistance OR resistant '
    'OR "complete response" OR pCR OR "residual cancer burden" OR "treatment response" '
    'OR tamoxifen OR trastuzumab OR endocrine OR survival OR outcome)'
)

OUTCOME_PAT = re.compile(
    r"\b(pcr|p\.?c\.?r\.?|pathologic(al)?[ _]complete|complete[ _]response|rcb|residual[ _]cancer"
    r"|response|responder|resist|sensitiv|relapse|recurren|rfs|dfs|dmfs|drfs|efs|ibcfs|event"
    r"|metasta(sis|tic)[ _]free|progression|outcome)\b",
    re.I,
)
NON_TUMOUR_PAT = re.compile(
    r"\b(cell[ _]?line|mcf-?7|t-?47d|mda-?mb|sk-?br|bt-?474|hcc\d+|zr-?75|xenograft|pdx"
    r"|organoid|mouse|murine|ipsc|hek293|in vitro|cultured)\b",
    re.I,
)
SINGLE_CELL_PAT = re.compile(r"single[ -]?cell|scrna|10x genomics|chromium|snrna|spatial", re.I)


def esearch(query: str, retmax: int = 5000) -> list[str]:
    r = requests.get(f"{EUTILS}/esearch.fcgi",
                     params={"db": "gds", "term": query, "retmax": retmax, "retmode": "json"},
                     timeout=60)
    r.raise_for_status()
    return r.json()["esearchresult"]["idlist"]


def esummary(ids: list[str]) -> list[dict]:
    out = []
    for i in range(0, len(ids), 200):
        r = requests.post(f"{EUTILS}/esummary.fcgi",
                          data={"db": "gds", "id": ",".join(ids[i:i + 200]), "retmode": "json"},
                          timeout=120)
        r.raise_for_status()
        res = r.json()["result"]
        out += [res[u] for u in res["uids"]]
        time.sleep(0.4)
    return out


def series_dir(gse: str) -> str:
    return f"{GEO_FTP}/{gse[:-3]}nnn/{gse}"


def fetch_matrix_header(gse: str) -> tuple[list[str], str | None]:
    """Return the '!' header lines of the series matrix (stops at the data table)."""
    url = f"{series_dir(gse)}/matrix/{gse}_series_matrix.txt.gz"
    try:
        r = requests.get(url, timeout=120, stream=True)
        if r.status_code != 200:
            # multi-platform series use GSExxx-GPLyyy_series_matrix.txt.gz
            idx = requests.get(f"{series_dir(gse)}/matrix/", timeout=60)
            files = re.findall(r'href="(GSE[^"]+_series_matrix\.txt\.gz)"', idx.text)
            if not files:
                return [], f"no series matrix (HTTP {r.status_code})"
            r = requests.get(f"{series_dir(gse)}/matrix/{files[0]}", timeout=120, stream=True)
        lines = []
        with gzip.GzipFile(fileobj=io.BufferedReader(r.raw)) as gz:
            for raw in gz:
                line = raw.decode("utf-8", "replace").rstrip("\n")
                if line.startswith("!series_matrix_table_begin"):
                    break
                lines.append(line)
        r.close()
        return lines, None
    except Exception as e:  # noqa: BLE001
        return [], f"matrix header error: {e}"


def parse_characteristics(lines: list[str]) -> dict[str, list[str]]:
    """Map characteristic key -> list of per-sample values ('key: value' cells)."""
    fields: dict[str, list[str]] = {}
    for line in lines:
        if not (line.startswith("!Sample_characteristics") or line.startswith("!Sample_source_name")
                or line.startswith("!Sample_title")):
            continue
        cells = [c.strip('"') for c in line.split("\t")[1:]]
        if line.startswith("!Sample_characteristics"):
            for c in cells:
                if ":" in c:
                    k, v = c.split(":", 1)
                    fields.setdefault(k.strip().lower(), []).append(v.strip())
        else:
            fields.setdefault(line.split("\t")[0].lstrip("!").lower(), []).extend(cells)
    return fields


def screen(summary: dict, min_patients: int) -> dict:
    gse = summary["accession"]
    n = int(summary.get("n_samples") or 0)
    text = f"{summary.get('title', '')} {summary.get('summary', '')}"
    supp = summary.get("suppfile", "") or ""
    row = {
        "gse": gse, "title": summary.get("title", ""), "n_samples": n,
        "platforms": ";".join("GPL" + p for p in summary.get("gpl", "").split(";") if p),
        "pubmed": ";".join(map(str, summary.get("pubmedids", []))),
        "supp_files": supp, "has_sra": any(
            r.get("relationtype") == "SRA" for r in summary.get("extrelations", [])),
        "date": summary.get("pdat", ""),
    }
    reasons = []
    if SINGLE_CELL_PAT.search(text):
        reasons.append("single-cell/spatial")
    if n < min_patients:
        reasons.append(f"too few samples ({n}<{min_patients})")
    if not supp and not row["has_sra"]:
        reasons.append("no raw data (no supp files, no SRA)")

    lines, err = fetch_matrix_header(gse)
    chars = parse_characteristics(lines) if lines else {}
    outcome_keys = [k for k in chars if OUTCOME_PAT.search(k)]
    # also detect outcome in values when keys are generic (e.g. 'group: responder')
    if not outcome_keys:
        outcome_keys = [k for k, v in chars.items()
                        if sum(bool(OUTCOME_PAT.search(x)) for x in v) >= max(3, len(v) // 4)]
    all_vals = " ".join(" ".join(v) for v in chars.values()) + " " + text
    nontumour_hits = Counter(m.group(0).lower() for m in NON_TUMOUR_PAT.finditer(all_vals))

    row["outcome_fields"] = " | ".join(
        f"{k} {dict(Counter(chars[k]).most_common(4))}" for k in outcome_keys)[:600]
    row["char_keys"] = "; ".join(chars)[:600]
    row["nontumour_hits"] = ",".join(f"{k}:{v}" for k, v in nontumour_hits.most_common(5))
    if err:
        reasons.append(err)
    if not outcome_keys:
        reasons.append("no treatment-outcome field")
    if nontumour_hits:
        reasons.append("possible non-tumour material (check)")

    hard = [r for r in reasons if not r.endswith("(check)")]
    row["decision"] = "candidate" if not hard else ("review" if outcome_keys and not
                                                     any(r.startswith(("too few", "single", "no raw"))
                                                         for r in hard) else "exclude")
    if row["decision"] == "candidate" and nontumour_hits:
        row["decision"] = "review"
    row["reasons"] = "; ".join(reasons)
    return row


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="data/curation/geo_screen.tsv")
    ap.add_argument("--min-patients", type=int, default=30)
    args = ap.parse_args()

    ids = esearch(QUERY)
    print(f"GEO search hits: {len(ids)}", flush=True)
    sums = esummary(ids)
    rows = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(screen, s, args.min_patients) for s in sums]
        for i, f in enumerate(as_completed(futs), 1):
            rows.append(f.result())
            if i % 25 == 0:
                print(f"  screened {i}/{len(sums)}", flush=True)
    df = pd.DataFrame(rows).sort_values(["decision", "n_samples"], ascending=[True, False])
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, sep="\t", index=False)
    print(df["decision"].value_counts().to_string())


if __name__ == "__main__":
    main()
