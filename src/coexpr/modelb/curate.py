"""Model B curation: SCAN-B (GSE202203) and TCGA-BRCA development cohorts (docs/MB_protocol.md).

Outputs:
  data/processed/mb/expr/<cohort>.parquet   frozen universe x samples, log2 CPM
  data/curation/mb_samples.tsv              one row per sample: endpoint, subtype, clinical factors,
                                            adjuvant treatment, exclusion reason
  data/processed/mb/features.parquet        prolif, immune, er, her2amp (single-sample, as Model A v2)

METABRIC (the locked test) is never read here.

Usage:
    python -m coexpr.modelb.curate
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.phase3.cohorts import log2cpm, universe
from coexpr.phase3.features import compute, gene_sets

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data/raw/mb"
OUT = ROOT / "data/processed/mb"
CUR = ROOT / "data/curation"
HORIZON = 10.0  # years
COLS = ["cohort", "subtype", "time", "event", "age", "T", "N", "grade", "chemo", "endocrine",
        "anti_her2", "include", "reason"]


def _num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


# ------------------------------------------------------------------ SCAN-B
def scanb_meta() -> pd.DataFrame:
    rows: dict[str, list[str]] = {}
    for f in sorted(RAW.glob("GSE202203-GPL*_series_matrix.txt.gz")):
        lines = [l.rstrip("\n").split("\t") for l in gzip.open(f, "rt") if l.startswith("!Sample_")]
        for r in lines:
            if r[0] == "!Sample_title":
                rows.setdefault("sample", []).extend(x.strip('"') for x in r[1:])
            elif r[0] == "!Sample_characteristics_ch1":
                k = r[1].strip('"').split(":")[0]
                rows.setdefault(k, []).extend(x.strip('"').split(": ", 1)[1] for x in r[1:])
    m = pd.DataFrame(rows).replace("NA", np.nan).set_index("sample")
    sub = m["clinical groups"].map({"ERpHER2n": "HR+/HER2-", "TNBC": "TNBC",
                                    "ERpHER2p": "HER2+", "ERnHER2p": "HER2+"}).fillna("unknown")
    size = _num(m["tumor size"])
    d = pd.DataFrame({
        "cohort": "SCANB", "subtype": sub,
        "time": _num(m["relapse free interval years"]), "event": _num(m["relapse free interval event"]),
        "age": _num(m["age at diagnosis"]) / 10,
        "T": np.select([size <= 20, size <= 50, size > 50], [1.0, 2.0, 3.0], np.nan),
        "N": m["lymph node status"].map({"NodeNegative": 0.0, "SubMicroMet": 0.0, "1to3": 1.0, "4toX": 2.0}),
        "grade": m["nhg"].map({"G1": 1.0, "G2": 2.0, "G3": 3.0}),
        "chemo": _num(m["chemo treated"]), "endocrine": _num(m["endocrine treated"]),
        # not recorded; in Sweden HER2+ patients given chemotherapy receive trastuzumab. Constant
        # within HER2+ strata, so it does not enter the stratified model.
        "anti_her2": np.nan,
    }, index=m.index)
    d["case"] = m["scanb external id"].str.split(".").str[1]
    return d


def scanb_expr(uni: list[str]) -> pd.DataFrame:
    X = pd.read_csv(RAW / "GSE202203_RawCounts_gene_3207.tsv.gz", sep="\t", index_col=0)
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t")
    sym2ens = dict(zip(u.symbol, u.ensembl_gene_id))
    lib = X.sum(axis=0)
    X = X[X.index.isin(sym2ens)]
    X.index = X.index.map(sym2ens)
    X = X.groupby(level=0).sum()
    c = X / lib * 1e6  # CPM on the full library, then the universe
    return np.log2(c + 1).reindex(uni)


# ------------------------------------------------------------------ TCGA
def _tcga_tables(path: str) -> pd.DataFrame:
    return pd.read_csv(RAW / path, sep="\t", skiprows=[1, 2], dtype=str)


def tcga_meta() -> pd.DataFrame:
    p = _tcga_tables("tcga_clinical_patient.txt").set_index("bcr_patient_barcode")
    cdr = pd.read_excel(RAW / "TCGA-CDR-SupplementalTableS1.xlsx", sheet_name=0)
    cdr = cdr[cdr.type == "BRCA"].set_index("bcr_patient_barcode")
    drug = _tcga_tables("tcga_clinical_drug.txt")
    files = pd.read_csv(RAW / "tcga_brca_star_files.tsv", sep="\t").sort_values("sample")

    er = p.er_status_by_ihc.eq("Positive"), p.er_status_by_ihc.eq("Negative")
    pr = p.pr_status_by_ihc.eq("Positive"), p.pr_status_by_ihc.eq("Negative")
    ihc, fish = p.her2_status_by_ihc, p.her2_fish_status
    hpos = ihc.eq("Positive") | fish.eq("Positive")
    hneg = ~hpos & (ihc.eq("Negative") | fish.eq("Negative"))
    sub = np.select([hpos, hneg & (er[0] | pr[0]), hneg & er[1] & pr[1]],
                    ["HER2+", "HR+/HER2-", "TNBC"], "unknown")
    t = p.ajcc_tumor_pathologic_pt.str.extract(r"T(\d)")[0].astype(float).clip(upper=3)
    n = p.ajcc_nodes_pathologic_pn.str.extract(r"N(\d)")[0].astype(float)
    nn = np.where(n == 0, 0.0, np.where(n == 1, 1.0, np.where(n >= 2, 2.0, np.nan)))

    ty = drug.pharmaceutical_therapy_type.fillna("")
    nm = drug.pharmaceutical_therapy_drug_name.fillna("").str.lower()
    has = lambda mask: set(drug.bcr_patient_barcode[mask])  # noqa: E731
    any_rec = set(drug.bcr_patient_barcode)
    chemo, endo = has(ty.eq("Chemotherapy")), has(ty.eq("Hormone Therapy"))
    her2 = has(nm.str.contains(r"trastuzumab|herceptin|lapatinib|tykerb|pertuzumab", regex=True))
    known = set(p.index[p.pharmaceutical_tx_adjuvant.eq("NO")]) | any_rec

    def flag(s: set) -> pd.Series:
        return pd.Series([1.0 if b in s else (0.0 if b in known else np.nan) for b in p.index], p.index)

    d = pd.DataFrame({
        "cohort": "TCGA", "subtype": sub,
        "age": _num(p.age_at_diagnosis) / 10, "T": t, "N": nn, "grade": np.nan,
        "chemo": flag(chemo), "endocrine": flag(endo), "anti_her2": flag(her2),
    }, index=p.index)
    d["time"] = _num(cdr["PFI.time"]).reindex(d.index) / 365.25
    d["event"] = _num(cdr["PFI"]).reindex(d.index)
    d["neoadj"] = p.history_neoadjuvant_treatment
    d["M1"] = p.ajcc_metastasis_pathologic_pm.fillna("").str.startswith("M1")
    d["male"] = p.gender.eq("MALE")
    # one primary-tumour sample per patient (first by barcode: -01A before -01B)
    first = files.drop_duplicates("case").set_index("case")["sample"]
    d = d[d.index.isin(first.index)]
    d.index = d.index.map(first)
    d["case"] = d.index.str[:12]
    return d


def tcga_expr(uni: list[str]) -> pd.DataFrame:
    X = pd.read_parquet(RAW / "tcga_brca_counts.parquet")
    return log2cpm(X).reindex(uni)  # CPM over universe genes (STAR file totals not kept)


# ------------------------------------------------------------------ shared
def finish(d: pd.DataFrame) -> pd.DataFrame:
    reason = pd.Series("", index=d.index)
    for cond, why in [
        (d.get("neoadj", pd.Series("No", d.index)).eq("Yes"), "neoadjuvant therapy"),
        (d.get("M1", pd.Series(False, d.index)).astype(bool), "metastatic at diagnosis (M1)"),
        (d.get("male", pd.Series(False, d.index)).astype(bool), "male"),
        (d.subtype.eq("unknown"), "subtype unknown"),
        (d.time.isna() | d.event.isna(), "endpoint missing"),
        (d.time <= 0, "no follow-up"),
    ]:
        reason = reason.where((reason != "") | ~cond.fillna(False), why)
    d = d.copy()
    d["include"] = reason.eq("")
    d["reason"] = reason
    over = d.time > HORIZON
    d.loc[over, "event"] = 0.0
    d.loc[over, "time"] = HORIZON
    return d


def main() -> None:
    uni = universe()
    sets = gene_sets()
    (OUT / "expr").mkdir(parents=True, exist_ok=True)
    metas, feats = [], []
    for name, meta, expr in [("SCANB", scanb_meta, scanb_expr), ("TCGA", tcga_meta, tcga_expr)]:
        d = finish(meta())
        X = expr(uni)
        X.columns = X.columns.astype(str)
        d = d[d.index.isin(X.columns)]
        X = X[d.index]
        X.astype("float32").to_parquet(OUT / "expr" / f"{name}.parquet")
        F, cov = compute(X, "RNA-seq", sets, uni)
        F.index = X.columns
        print(name, X.shape, cov, flush=True)
        metas.append(d)
        feats.append(F)
    S = pd.concat(metas)
    S.index.name = "sample"
    S[COLS + ["case"]].to_csv(CUR / "mb_samples.tsv", sep="\t")
    F = pd.concat(feats)
    F.index.name = "sample"
    F.to_parquet(OUT / "features.parquet")
    inc = S[S.include]
    print(S.groupby("cohort").include.value_counts().unstack())
    print(S[~S.include].groupby(["cohort", "reason"]).size())
    print(inc.groupby(["cohort", "subtype"]).agg(n=("event", "size"), events=("event", "sum")))


if __name__ == "__main__":
    main()
