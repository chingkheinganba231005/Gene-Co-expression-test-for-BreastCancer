"""Model B: download TCGA-BRCA primary-tumour STAR counts from the GDC (docs/MB_protocol.md).

Keeps unstranded counts of the frozen gene universe only, in batches, so the raw archives never
pile up. Resumable: finished batches are kept as parquet parts.

Usage:
    python -m coexpr.modelb.tcga_fetch
"""
from __future__ import annotations

import io
import tarfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data/raw/mb"
PARTS = RAW / "tcga_parts"
API = "https://api.gdc.cancer.gov"
CLIN = {"clinical_patient": "8162d394-8b64-4da2-9f5b-d164c54b9608",
        "clinical_drug": "1e6b79ff-9787-4cbe-b19d-ebabb6b43589",
        "clinical_radiation": "0a40467f-9495-4c5b-b56e-3347a3ee0572"}


def parse(text: str, uni: set[str]) -> pd.Series:
    d = pd.read_csv(io.StringIO(text), sep="\t", comment="#", usecols=["gene_id", "unstranded"])
    d = d[d.gene_id.str.startswith("ENSG")]
    d["g"] = d.gene_id.str.split(".").str[0]
    d = d[d.g.isin(uni) & ~d.gene_id.str.endswith("_PAR_Y")]
    return d.groupby("g").unstranded.sum()


def main(batch: int = 60) -> None:
    PARTS.mkdir(exist_ok=True)
    for name, fid in CLIN.items():
        p = RAW / f"tcga_{name}.txt"
        if not p.exists():
            p.write_bytes(requests.get(f"{API}/data/{fid}", timeout=300).content)
    uni = set(pd.read_csv(ROOT / "data/curation/gene_universe_A.tsv", sep="\t").ensembl_gene_id)
    F = pd.read_csv(RAW / "tcga_brca_star_files.tsv", sep="\t")
    name2sample = dict(zip(F.file_name, F["sample"]))
    def one(i: int) -> None:
        out = PARTS / f"part{i // batch:03d}.parquet"
        if out.exists():
            return
        ids = F.file_id.iloc[i:i + batch].tolist()
        for attempt in range(4):
            try:
                r = requests.post(f"{API}/data", json={"ids": ids}, timeout=900)
                r.raise_for_status()
                break
            except Exception as e:  # noqa: BLE001
                print("retry", i, e, flush=True)
        cols = {}
        with tarfile.open(fileobj=io.BytesIO(r.content), mode="r:gz") as tf:
            for m in tf.getmembers():
                base = m.name.split("/")[-1]
                if m.isfile() and base in name2sample:
                    cols[name2sample[base]] = parse(tf.extractfile(m).read().decode(), uni)
        assert len(cols) == len(ids), (i, len(cols))
        pd.DataFrame(cols).astype("float32").to_parquet(out)
        print("batch", i // batch, len(cols), flush=True)

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(one, range(0, len(F), batch)))
    X = pd.concat([pd.read_parquet(p) for p in sorted(PARTS.glob("part*.parquet"))], axis=1)
    X = X.loc[:, ~X.columns.duplicated()]  # a few aliquots of the same sample were sequenced twice
    X.to_parquet(RAW / "tcga_brca_counts.parquet")
    print("done", X.shape)


if __name__ == "__main__":
    main()
