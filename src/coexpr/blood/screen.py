"""Model B blood phase B5.1: GEO screen for breast cancer blood transcriptome series with response or relapse.

Reads only series-matrix headers (sample annotations), never expression values.

Usage:
    python -m coexpr.blood.screen
"""
from __future__ import annotations

import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from coexpr.curation.geo_search import esearch, esummary, fetch_matrix_header, parse_characteristics

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data" / "curation" / "mb_blood_screen.tsv"
QUERY = ('breast AND (blood OR PBMC OR "peripheral blood" OR plasma OR "circulating" OR cfRNA OR exosome '
         'OR "extracellular vesicle" OR platelet) AND (neoadjuvant OR pCR OR response OR relapse OR recurrence '
         'OR survival OR prognosis) AND "Homo sapiens"[Organism] AND gse[ETYP]')
OUTC = re.compile(r"pcr|path.*complete|residual|rcb|respon|relapse|recurr|surviv|event|dfs|rfs|status", re.I)
BLOOD = re.compile(r"blood|pbmc|plasma|serum|platelet|circulat|cfrna|exosom|vesicle|leukocyte", re.I)


def one(s: dict) -> dict:
    gse = s["accession"]
    lines, err = fetch_matrix_header(gse)
    ch = parse_characteristics(lines) if lines else {}
    text = " ".join(lines or [])[:200000]
    keys = [k for k in ch if OUTC.search(k)]
    return {"gse": gse, "n": int(s.get("n_samples") or 0),
            "platforms": ";".join("GPL" + p for p in s.get("gpl", "").split(";") if p), "date": s.get("pdat", ""),
            "title": s.get("title", "")[:160], "blood": bool(BLOOD.search(s.get("title", "") + " " + text)),
            "outcome": " | ".join(f"{k} {dict(Counter(ch[k]).most_common(4))}" for k in keys)[:500],
            "keys": "; ".join(list(ch)[:25])[:400], "err": err or ""}


def main() -> None:
    ids = esearch(QUERY, 3000)
    summ = [s for s in esummary(ids) if s.get("accession", "").startswith("GSE") and int(s.get("n_samples") or 0) >= 20]
    print(len(ids), "hits;", len(summ), "with >= 20 samples")
    with ThreadPoolExecutor(4) as ex:
        rows = list(ex.map(one, summ))
    df = pd.DataFrame(rows).sort_values("n", ascending=False)
    df.to_csv(OUT, sep="\t", index=False)
    keep = df[df.blood & (df.outcome != "")]
    print(len(keep), "blood series with an outcome-like field")
    print(keep[["gse", "n", "platforms", "date", "title"]].to_string(max_colwidth=90))


if __name__ == "__main__":
    main()
