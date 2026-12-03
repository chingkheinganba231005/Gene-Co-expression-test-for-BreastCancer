"""P3 Part B: new GEO development cohorts (docs/P3_data_protocol.md), onto the phase-3 store.

Usage:
    python -m coexpr.phase3.newdata
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.microarray import _collapse, _series_meta
from coexpr.phase2.cohorts import dedupe, erbb2_call, platform_of, read_matrix, subtype, to_genes
from coexpr.phase3.cohorts import COLS, CUR, LOCKED_V2, ROOT, code, log2cpm, save, universe

RAW = ROOT / "data" / "raw" / "p3"
P2RAW = ROOT / "data" / "raw" / "microarray"


def symbols_to_ensembl(x: pd.DataFrame, mapper: GeneMapper) -> pd.DataFrame:
    sym = pd.Series(x.index.astype(str), index=x.index)
    m = {s: mapper.map_symbol(s)[0] for s in sym.unique()}
    out, _ = _collapse(x, sym.map(m))
    return out


def frame(idx, cohort, platform, label, sub, tr_rows, **extra) -> pd.DataFrame:
    tr = pd.DataFrame(tr_rows, index=idx)
    C = pd.DataFrame({"cohort": cohort, "platform": platform, "label": np.asarray(label, float), "subtype": np.asarray(sub)},
                     index=idx)
    C = pd.concat([C, tr], axis=1)
    for k, v in extra.items():
        C[k] = v
    C.index = C.index.astype(str)
    return C.reindex(columns=COLS)


def main() -> None:
    mapper, uni = GeneMapper(), universe()
    rows, gpl96 = [], {}

    # ---- GSE37946: MDACC, HER2+, trastuzumab-based chemotherapy (GPL96)
    p = RAW / "GSE37946_series_matrix.txt.gz"; m, _ = _series_meta(p); pr = read_matrix(p)
    gpl96["GSE37946"] = pr; save("GSE37946", to_genes(pr, "GPL96", mapper), uni)
    rows.append(frame(m.index, "GSE37946", "GPL96", m.path_response.map({"RD": 1, "pCR": 0}), "HER2+",
                      [code("anthracycline_taxane", "", "yes", "HER2+")] * len(m), reason="",
                      age=pd.to_numeric(m.age, errors="coerce") / 10))

    # ---- GSE42822: MDACC/US Oncology, FEC/TX +/- trastuzumab (GPL96)
    p = RAW / "GSE42822_series_matrix.txt.gz"; m, _ = _series_meta(p); pr = read_matrix(p)
    gpl96["GSE42822"] = pr; save("GSE42822", to_genes(pr, "GPL96", mapper), uni)
    b = lambda col: m[col].astype(str).str[-1].map({"1": True, "0": False})  # noqa: E731
    sub = subtype(b(m.columns[m.columns.str.startswith("er.status")][0]), b(m.columns[m.columns.str.startswith("pr.status")][0]),
                  b(m.columns[m.columns.str.startswith("her2.status")][0]))
    anti = np.where(m["treatment.type"].str.contains(r"\+H"), "yes", "no")
    rows.append(frame(m.index, "GSE42822", "GPL96", m["pcr (1) vs rd (0)"].map({"1": 0, "0": 1}), sub,
                      [code("anthracycline_taxane", "", a, s) for a, s in zip(anti, sub)], reason="",
                      cT=pd.to_numeric(m["prechemo t"], errors="coerce"),
                      cN=m["prechemo n"].map({"N0": 0.0, "N1": 1.0, "N2": 1.0, "N3": 1.0}),
                      grade=m["bmn.grade"].map({"G3": 3.0, "G1/2": 2.0}), age=pd.to_numeric(m.age, errors="coerce") / 10))

    # ---- GSE41656: NKI, HER2+, paclitaxel-trastuzumab-carboplatin (GPL6884)
    p = RAW / "GSE41656_series_matrix.txt.gz"; m, _ = _series_meta(p); pr = read_matrix(p)
    save("GSE41656", to_genes(pr, "GPL6884", mapper), uni)
    lab = m.response.str.extract(r"^(\w+)")[0].map({"CR": 0, "NOCR": 1, "PD": 1})   # 'CR+kl' (ypN+) -> residual
    lab[m.response.str.startswith("CR+kl")] = 1
    t = code("taxane", "", "yes", "HER2+"); t["platinum"] = 1.0
    rows.append(frame(m.index, "GSE41656", "GPL6884", lab, "HER2+", [t] * len(m), reason=np.where(lab.isna(), "NO_OUTCOME", "")))

    # ---- GSE231629: ER+ HER2-normal, RCB (GPL570); regimen not given
    p = RAW / "GSE231629_series_matrix.txt.gz"; m, _ = _series_meta(p); pr = read_matrix(p)
    save("GSE231629", to_genes(pr, "GPL570", mapper), uni)
    rows.append(frame(m.index, "GSE231629", "GPL570", (m["rcb status"] != "0").astype(float), "HR+/HER2-",
                      [code("", "", "na", "HR+/HER2-")] * len(m), reason="",
                      cN=m["node status pre-nact"].map({"Pos": 1.0, "Neg": 0.0})))

    # ---- GSE4779: FEC (X3P, GPL1352); HER2 from ERBB2 expression
    p = RAW / "GSE4779_series_matrix.txt.gz"; m, _ = _series_meta(p); pr = read_matrix(p)
    save("GSE4779", to_genes(pr, "GPL1352", mapper), uni)
    her2 = erbb2_call(pr, "GPL1352").reindex(m.index)
    sub = subtype(m["Estrogen Receptor"].map({"Ep": True, "En": False}),
                  m["Progesterone Receptor"].map({"Pp": True, "Pn": False}), her2)
    rows.append(frame(m.index, "GSE4779", "GPL1352", m.Label.map({"npCR": 1, "pCR": 0}), sub,
                      [code("anthracycline", "", "unknown", s) for s in sub], reason="",
                      cT=m.Size.map({"T1": 1.0, "T2": 2.0, "T3": 3.0}), cN=m.Node.map({"N0": 0.0, "N1": 1.0, "N2": 1.0})))

    # ---- GSE243375: HER2+, T-DM1 + pertuzumab (RNA-seq counts); first pre-treatment core per patient
    m, _ = _series_meta(RAW / "GSE243375_series_matrix.txt.gz")
    import gzip
    titles = next(l for l in gzip.open(RAW / "GSE243375_series_matrix.txt.gz", "rt") if l.startswith("!Sample_title"))
    titles = [t.strip().strip('"') for t in titles.split("\t")[1:]]
    m["title"] = titles
    pre = m[m.treatment == "Pre-treatment"].sort_values("title")
    pre = pre[~pre["patient id"].duplicated()]
    cnt = pd.read_csv(RAW / "GSE243375_All_Sample_Raw_Counts.csv.gz", index_col=0)
    cnt.columns = [c[1:] if c.startswith("X") else c for c in cnt.columns]
    cnt.columns = [c.replace("site_", "site").replace("_core_", "_core") for c in cnt.columns]
    col = pre.title.map(lambda t: t if t in cnt.columns else None)
    pre = pre[col.notna()]
    x = symbols_to_ensembl(cnt[pre.title.tolist()].set_axis(pre.index, axis=1), mapper)
    save("GSE243375", log2cpm(x), uni)
    t = code("", "", "na", "HER2+"); t.update(taxane=0.0, anthracycline=0.0, anti_her2="tdm1")
    rows.append(frame(pre.index, "GSE243375", "RNA-seq", pre.pcr.map({"Yes": 0, "No": 1}), "HER2+", [t] * len(pre),
                      reason=np.where(pre.pcr.isin(["Yes", "No"]), "", "NO_OUTCOME")))

    # ---- GSE123845: Samsung, pre-treatment (T1) samples only (RNA-seq TPM)
    m, _ = _series_meta(RAW / "GSE123845_series_matrix.txt.gz")
    titles = next(l for l in gzip.open(RAW / "GSE123845_series_matrix.txt.gz", "rt") if l.startswith("!Sample_title"))
    m["title"] = [t.strip().strip('"') for t in titles.split("\t")[1:]]
    m = m[m.time == "T1"]
    tpm = pd.read_csv(RAW / "GSE123845_exp_tpm_matrix.csv.gz", index_col=0)
    m = m[m.title.isin(tpm.columns)]
    x = symbols_to_ensembl(tpm[m.title.tolist()].set_axis(m.index, axis=1), mapper)
    save("GSE123845", np.log2(x + 1), uni)
    st = m.subtype_ihc.map({"ER+": "HR+/HER2-", "TN": "TNBC", "ER+HER2+": "HER2+", "HER2+": "HER2+"})
    drug = m.nac_drug
    reg = drug.map({"AC+T": "anthracycline_taxane", "AC+T+Trastuzumab": "anthracycline_taxane", "TCHP": "taxane", "Others": ""})
    tr = []
    for r, d, s in zip(reg, drug, st):
        t = code(r, "", "yes" if "Trastuzumab" in d else "no", s)
        if d == "TCHP":
            t.update(platinum=1.0, anthracycline=0.0, anti_her2="dual" if s == "HER2+" else "na")
        tr.append(t)
    tn = m.tnm_stage_clinical.str.extract(r"cT(\d)")[0].astype(float)
    nn = m.tnm_stage_clinical.str.extract(r"N(\d)")[0].astype(float)
    rows.append(frame(m.index, "GSE123845", "RNA-seq", pd.to_numeric(m.pcr_status), st, tr, reason="",
                      cT=tn, cN=(nn > 0).astype(float).where(nn.notna()),
                      grade=pd.to_numeric(m.histological_grade, errors="coerce").where(lambda v: v < 4),
                      age=pd.to_numeric(m.age, errors="coerce") / 10))

    # ---- duplicates against the P2 U133A cohorts (same rule as P2)
    from coexpr.phase2.cohorts import P2
    base = {"GSE25066": read_matrix(P2RAW / "GSE25066_series_matrix.txt.gz")}
    for g in ["GSE20194", "GSE20271", "GSE22093"]:
        base[g] = read_matrix(P2 / f"{g}_series_matrix.txt.gz")
    order = ["GSE25066", "GSE20194", "GSE20271", "GSE22093", "GSE42822", "GSE37946"]
    dups = dedupe({**base, **gpl96}, order)
    S = pd.concat(rows)
    for g in ["GSE42822", "GSE37946"]:
        S.loc[S.index.isin(dups[g]) & (S.cohort == g), "reason"] = "DUPLICATE"
    S["reason"] = S.reason.fillna("")
    S.loc[(S.reason == "") & S.label.isna(), "reason"] = "NO_OUTCOME"
    S.loc[(S.reason == "") & (S.subtype == "unknown"), "reason"] = "NO_SUBTYPE"
    S.index.name = "sample"
    S.to_csv(CUR / "p3_samples_b.tsv", sep="\t")
    print({g: len(v) for g, v in dups.items()})
    inc = S[S.reason == ""]
    print(inc.groupby(["cohort", "platform", "subtype"]).agg(n=("label", "size"), rd=("label", "mean")).to_string())


if __name__ == "__main__":
    main()
