"""O10b: load the microarray validation cohorts (GSE25066, I-SPY2 GSE194040) onto Ensembl genes.

Single-sample gene summarisation: probes/rows mapped to the same Ensembl gene are averaged on the
log2 scale within each sample; ambiguous or unmapped identifiers are dropped and counted.
"""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data" / "raw" / "microarray"


def _series_meta(path: Path) -> tuple[pd.DataFrame, list[str]]:
    """Per-sample characteristics parsed by key ('key: value'), robust to misaligned rows."""
    rows, gsm = {}, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                gsm = [v.strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                for j, v in enumerate(line.rstrip("\n").split("\t")[1:]):
                    v = v.strip('"')
                    if ":" in v:
                        k, val = v.split(":", 1)
                        rows.setdefault(gsm[j], {})[k.strip()] = val.strip()
            elif line.startswith("!series_matrix_table_begin"):
                break
    return pd.DataFrame.from_dict(rows, orient="index").reindex(gsm), gsm


def _collapse(expr: pd.DataFrame, ids: pd.Series) -> tuple[pd.DataFrame, dict]:
    """Average rows mapped to the same Ensembl gene (log2 scale), per sample."""
    ok = ids.notna()
    out = expr[ok.to_numpy()].groupby(ids[ok].to_numpy()).mean()
    return out, {"rows": len(expr), "rows_mapped": int(ok.sum()), "genes": out.shape[0]}


def load_gse25066(mapper: GeneMapper) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    path = RAW / "GSE25066_series_matrix.txt.gz"
    meta, gsm = _series_meta(path)
    expr = pd.read_csv(path, sep="\t", comment="!", index_col=0)
    expr.index = expr.index.astype(str)
    ann = pd.read_csv(RAW / "GPL96.annot.gz", sep="\t", skiprows=27, dtype=str).set_index("ID")
    gene_id = ann["Gene ID"].reindex(expr.index)
    single = gene_id.where(gene_id.notna() & ~gene_id.fillna("").str.contains("///"))  # multi-gene probes dropped
    m = mapper.map_entrez_ids([g for g in single.dropna().unique()])
    ens = single.map(lambda g: m[g][0] if isinstance(g, str) else None)
    out, st = _collapse(expr, ens)
    st["rows_multi_gene"] = int(gene_id.fillna("").str.contains("///").sum())
    # clinical
    er, pr, her2 = meta["er_status_ihc"], meta["pr_status_ihc"], meta["her2_status"]
    clin = pd.DataFrame(index=meta.index)
    clin["cohort"] = "GSE25066"
    clin["source"] = meta["source"]
    clin["label"] = meta["pathologic_response_pcr_rd"].map({"RD": 1, "pCR": 0})
    clin["subtype"] = np.select([her2 == "P", (er == "N") & (pr == "N") & (her2 == "N"),
                                 ((er == "P") | (pr == "P")) & (her2 == "N")],
                                ["HER2+", "TNBC", "HR+/HER2-"], "unknown")
    clin["arm"] = "taxane-anthracycline"
    return out, clin, st


def load_ispy2(mapper: GeneMapper) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    expr = pd.read_csv(RAW / "GSE194040_ISPY2ResID_AgilentGeneExp_990_FrshFrzn_meanCol_geneLevel_n988.txt.gz",
                       sep="\t", index_col=0)
    expr.columns = expr.columns.astype(str)
    # patient 629606 was profiled on both platforms: keep the GPL20078 (majority-platform) profile
    expr = expr.drop(columns=["629606-GPL16233"]).rename(columns={"629606-GPL20078": "629606"})
    sym = pd.Series(expr.index.astype(str), index=expr.index)
    m = {s: mapper.map_symbol(s)[0] for s in sym.unique()}
    out, st = _collapse(expr, sym.map(m))
    metas = [_series_meta(RAW / f)[0] for f in ("GSE194040-GPL20078_series_matrix.txt.gz",
                                                  "GSE194040-GPL30493_series_matrix.txt.gz")]
    meta = pd.concat(metas)
    meta.index.name = "gsm"
    meta = meta.reset_index().drop_duplicates("patient id").set_index("patient id")
    meta.index = meta.index.astype(str)
    meta = meta.reindex(out.columns)
    clin = pd.DataFrame(index=out.columns)
    clin["cohort"] = "GSE194040"
    clin["gsm"] = meta["gsm"]
    clin["label"] = 1 - meta["pcr"].astype(float)          # pcr 1 -> label 0 (sensitive)
    hr, her2 = meta["hr"], meta["her2"]
    clin["subtype"] = np.select([her2 == "1", (hr == "0") & (her2 == "0"), (hr == "1") & (her2 == "0")],
                                ["HER2+", "TNBC", "HR+/HER2-"], "unknown")
    clin["arm"] = meta["arm"]
    clin["adjustment"] = meta["adjustment method"]
    return out, clin, st
