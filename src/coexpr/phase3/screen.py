"""P3.D: screen GEO for pre-treatment breast cancer neoadjuvant series with pCR/RCB (any platform).

Reads only series-matrix headers (sample annotations), never expression values.

Usage:
    python -m coexpr.phase3.screen
"""
from __future__ import annotations

import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from coexpr.curation.geo_search import esearch, esummary, fetch_matrix_header, parse_characteristics

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data" / "curation" / "p3_geo_screen.tsv"
QUERY = ('(breast[Title] OR breast[Description]) AND (neoadjuvant OR preoperative OR "primary systemic") '
         'AND (pCR OR "pathologic complete" OR "pathological complete" OR "residual disease" OR RCB OR "residual cancer burden" OR response) '
         'AND "Homo sapiens"[Organism] AND gse[ETYP]')
PCR = re.compile(r"pcr|path.*complete|residual|rcb|response|responder", re.I)
KNOWN = {"GSE16446", "GSE192341", "GSE20194", "GSE20271", "GSE22093", "GSE240671", "GSE25066", "GSE280902",
         "GSE32646", "GSE34138", "GSE341672", "GSE50948", "GSE66305", "GSE194040", "GSE164458", "GSE41998",
         "GSE163882", "GSE23988", "GSE191127", "GSE130788"}


def one(s: dict) -> dict:
    gse = s["accession"]
    lines, err = fetch_matrix_header(gse)
    ch = parse_characteristics(lines) if lines else {}
    keys = [k for k in ch if PCR.search(k)] or [k for k, v in ch.items() if sum(bool(PCR.search(x)) for x in v) >= 5]
    return {"gse": gse, "known": gse in KNOWN, "n": int(s.get("n_samples") or 0),
            "platforms": ";".join("GPL" + p for p in s.get("gpl", "").split(";") if p), "date": s.get("pdat", ""),
            "title": s.get("title", "")[:160],
            "outcome": " | ".join(f"{k} {dict(Counter(ch[k]).most_common(4))}" for k in keys)[:500],
            "keys": "; ".join(list(ch)[:25])[:400], "err": err or ""}


def main() -> None:
    ids = esearch(QUERY, 2000)
    summ = [s for s in esummary(ids) if s.get("accession", "").startswith("GSE") and int(s.get("n_samples") or 0) >= 25]
    print(len(ids), "hits;", len(summ), "with >= 25 samples")
    with ThreadPoolExecutor(4) as ex:
        rows = list(ex.map(one, summ))
    df = pd.DataFrame(rows).sort_values(["known", "n"], ascending=[True, False])
    df.to_csv(OUT, sep="\t", index=False)
    print(df[df.outcome != ""][["gse", "n", "platforms", "date", "title"]].to_string(max_colwidth=90))


if __name__ == "__main__":
    main()
