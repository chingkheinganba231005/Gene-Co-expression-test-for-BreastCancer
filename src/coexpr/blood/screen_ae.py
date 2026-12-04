"""Model B blood phase B5.1, extension: ArrayExpress / BioStudies screen.

GEO was screened by `coexpr.blood.screen`. ArrayExpress mirrors most GEO series (E-GEOD-*), so this
keeps only native ArrayExpress studies (E-MTAB-*, E-MEXP-*, ...) whose title names breast cancer and
a blood compartment. Reads titles and sample counts only.

Usage:
    python -m coexpr.blood.screen_ae
"""
from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data" / "curation" / "mb_blood_screen_arrayexpress.tsv"
API = "https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search"
TERMS = ["breast cancer blood", "breast cancer peripheral blood", "breast cancer PBMC", "breast cancer whole blood",
         "breast cancer plasma RNA", "breast cancer serum", "breast cancer circulating RNA",
         "breast cancer extracellular vesicles", "breast cancer platelets RNA", "breast cancer leukocytes",
         "breast cancer neoadjuvant blood", "breast cancer immune cells blood response"]
BREAST = re.compile(r"breast|mammary", re.I)
BLOOD = re.compile(r"blood|pbmc|plasma|serum|platelet|circulat|cfrna|exosom|vesicle|leukocyte|lymphocyte|monocyte", re.I)


def search(q: str, pages: int = 4) -> list[dict]:
    out = []
    for p in range(1, pages + 1):
        url = API + "?" + urllib.parse.urlencode({"query": q, "pageSize": 100, "page": p})
        with urllib.request.urlopen(url, timeout=60) as r:
            hits = json.load(r)["hits"]
        out += hits
        if len(hits) < 100:
            break
    return out


def main() -> None:
    seen: dict[str, dict] = {}
    for q in TERMS:
        for h in search(q):
            seen.setdefault(h["accession"], {"accession": h["accession"], "title": h.get("title", ""),
                                             "files": h.get("files"), "release": h.get("release_date", ""),
                                             "query": q})
    D = pd.DataFrame(seen.values())
    D["native"] = ~D.accession.str.startswith("E-GEOD")
    D["breast"] = D.title.str.contains(BREAST)
    D["blood"] = D.title.str.contains(BLOOD)
    D.to_csv(OUT, sep="\t", index=False)
    keep = D[D.native & D.breast & D.blood]
    print(f"{len(D)} unique studies; native ArrayExpress with breast + blood in the title: {len(keep)}")
    print(keep[["accession", "files", "title"]].to_string(index=False))


if __name__ == "__main__":
    main()
