"""P3: curate the v2 development set onto one gene-level store (docs/P3_data_protocol.md).

Part A (this file): every cohort already on disk — the 14 P2 development cohorts, the two
cohorts opened in P2.5, all I-SPY2 arms and GSE163882. Part B (`newdata.py`) adds new GEO series.

Outputs:
  data/processed/phase3/expr/<cohort>.parquet   genes (frozen 18,030 universe) x samples, log2 scale
  data/curation/p3_samples.tsv                  one row per sample: outcome, subtype, treatment coding,
                                                clinical factors, exclusion reason

Never reads the v2 locked sets (GSE230881, GSE130786 inside GSE130788, GSE109710).

Usage:
    python -m coexpr.phase3.cohorts
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.microarray import _series_meta, load_gse25066, load_ispy2
from coexpr.phase2.cohorts import P2, RAW, dedupe, geo_cohort, read_matrix, to_genes

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
OUT = ROOT / "data" / "processed" / "phase3"
EXPR = OUT / "expr"
LOCKED_V2 = {"GSE230881", "GSE130786", "GSE130788", "GSE109710"}
COLS = ["cohort", "platform", "label", "subtype", "taxane", "anthracycline", "platinum", "anti_her2",
        "immunotherapy", "other_agent", "arm", "cT", "cN", "grade", "age", "reason"]


def universe() -> list[str]:
    return pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()


def save(name: str, X: pd.DataFrame, uni: list[str]) -> None:
    assert name not in LOCKED_V2, name
    EXPR.mkdir(parents=True, exist_ok=True)
    X = X.reindex(uni).astype("float32")
    X.columns = X.columns.astype(str)
    X.to_parquet(EXPR / f"{name}.parquet")


def log2cpm(counts: pd.DataFrame) -> pd.DataFrame:
    c = counts.astype(float)
    return np.log2(c / c.sum(axis=0) * 1e6 + 1)


# ------------------------------------------------------------------ treatment coding
def code(regimen: str = "", arm: str = "", anti: str = "na", subtype: str = "") -> dict:
    """Treatment indicators from the curated regimen/arm strings. NaN = unknown."""
    r, a = (regimen or "").lower(), (arm or "").lower()
    t = {"taxane": np.nan, "anthracycline": np.nan, "platinum": 0.0, "immunotherapy": 0.0, "other_agent": ""}
    if r in ("anthracycline", "anthracycline_based"):
        t.update(taxane=0.0 if r == "anthracycline" else np.nan, anthracycline=1.0)
    elif r in ("anthracycline_taxane", "taxane_then_ac", "paclitaxel_then_ac"):
        t.update(taxane=1.0, anthracycline=1.0)
    elif r == "taxane":
        t.update(taxane=1.0, anthracycline=0.0)
    elif r == "carboplatin_paclitaxel_then_ac":
        t.update(taxane=1.0, anthracycline=1.0, platinum=1.0)
    elif r == "veliparib_carboplatin_paclitaxel_then_ac":
        t.update(taxane=1.0, anthracycline=1.0, platinum=1.0, other_agent="veliparib")
    elif r == "olaparib_durvalumab_window_then_standard_nac":
        t.update(immunotherapy=1.0, other_agent="olaparib")
    elif r.startswith("ac-"):                                     # GSE41998
        t.update(anthracycline=1.0, taxane=1.0 if "paclitaxel" in r else 0.0,
                 other_agent="ixabepilone" if "ixabepilone" in r else "")
    # I-SPY2 arms: paclitaxel (or T-DM1) then AC, plus the arm's agents
    if a:
        t.update(taxane=0.0 if a.startswith("t-dm1") else 1.0, anthracycline=1.0)
        if "carboplatin" in a:
            t["platinum"] = 1.0
        if "pembrolizumab" in a:
            t["immunotherapy"] = 1.0
        for k, v in [("abt 888", "veliparib"), ("veliparib", "veliparib"), ("amg", "trebananib"), ("ganetespib", "ganetespib"),
                     ("ganitumab", "ganitumab"), ("mk-2206", "MK-2206")]:
            if k in a:
                t["other_agent"] = v
        if "neratinib" in a and subtype != "HER2+":
            t["other_agent"] = "neratinib"
    # anti-HER2
    if subtype != "HER2+":
        t["anti_her2"] = "na"
    elif a:
        t["anti_her2"] = ("tdm1" if "t-dm1" in a else "dual" if "pertuzumab" in a
                          else "single" if ("trastuzumab" in a or "neratinib" in a) else "none")
    else:
        t["anti_her2"] = {"yes": "single", "no": "none", "na": "unknown", "unknown": "unknown"}.get(anti, anti)
    return t


# ------------------------------------------------------------------ part A
def part_a(mapper: GeneMapper, uni: list[str]) -> pd.DataFrame:
    p2 = pd.read_csv(CUR / "p2_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    clin = pd.read_csv(CUR / "p2_clinical.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    rows = []

    def add(C: pd.DataFrame) -> None:
        C = C.copy()
        C.index = C.index.astype(str)
        for k in ["cT", "cN", "grade", "age"]:
            C[k] = clin[k].reindex(C.index) if k not in C else C[k]
        rows.append(C.reindex(columns=COLS))

    # RNA-seq: P2 development cohorts + GSE163882 + BrighTNess
    s = pd.read_csv(CUR / "samples_A.tsv", sep="\t").set_index("gsm")
    for g in ["GSE192341", "GSE240671", "GSE280902", "GSE341672", "GSE163882"]:
        cnt = pd.read_parquet(ROOT / "data/processed/counts_ensembl" / f"{g}.parquet")
        if g == "GSE163882":
            c = s[s.gse == g]
            base = pd.DataFrame({"label": c.label, "subtype": c.subtype, "regimen": c.regimen,
                                 "anti_her2": np.where(c.subtype == "HER2+", c.anti_her2.fillna("unknown"), "na"),
                                 "reason": np.where(c.include, "", c.reason.fillna("EXCLUDED_O2"))}, index=c.index)
        else:
            base = p2[p2.cohort == g][["label", "subtype", "regimen", "anti_her2", "reason"]].copy()
        cnt = cnt[[x for x in base.index if x in cnt.columns]]
        save(g, log2cpm(cnt), uni)
        tr = pd.DataFrame([code(r.regimen, "", r.anti_her2, r.subtype) for r in base.itertuples()], index=base.index)
        add(pd.concat([base.drop(columns=["regimen", "anti_her2"]), tr], axis=1)
            .assign(cohort=g, platform="RNA-seq", arm="", reason=base.reason.fillna("").reindex(base.index)
                    .where(base.index.isin(cnt.columns), "NO_EXPRESSION")))
        print(g, cnt.shape, flush=True)

    b = pd.read_csv(ROOT / "data/processed/phase2/locked/GSE164458_clinical.tsv", sep="\t").set_index("gsm")
    x = pd.read_parquet(ROOT / "data/processed/counts_ensembl/GSE164458.parquet")[b.index]
    save("GSE164458", x, uni)                                    # already log2 (processed by the authors)
    arm = b.arm.map({"A": "veliparib_carboplatin_paclitaxel_then_AC", "B": "carboplatin_paclitaxel_then_AC",
                     "C": "paclitaxel_then_AC"})
    tr = pd.DataFrame([code(r, "", "na", "TNBC") for r in arm], index=b.index)
    add(pd.concat([b[["label", "subtype"]], tr], axis=1).assign(cohort="GSE164458", platform="RNA-seq log2",
                                                                 arm=b.arm, reason=""))

    # GSE41998 (opened in P2.5)
    g = pd.read_csv(ROOT / "data/processed/phase2/locked/GSE41998_clinical.tsv", sep="\t", index_col=0)
    path = RAW / "locked" / "GSE41998_series_matrix.txt.gz"
    meta, _ = _series_meta(path)
    probes = read_matrix(path)
    save("GSE41998", to_genes(probes, "GPL571", mapper)[g.index], uni)
    age = pd.to_numeric(meta.get("age"), errors="coerce").reindex(g.index) / 10
    tmap = {"< 2 cm": 1.0, "2 - 5 cm": 2.0, "> 5 cm": 3.0}
    tr = pd.DataFrame([code(str(a), "", "no" if s_ == "HER2+" else "na", s_) for a, s_ in zip(g.arm, g.subtype)], index=g.index)
    add(pd.concat([g[["label", "subtype"]], tr], axis=1).assign(
        cohort="GSE41998", platform="GPL571", arm=g.arm, reason="",
        cT=meta.get("basetms").reindex(g.index).map(tmap), age=age))

    # GSE25066
    X, C, _ = load_gse25066(mapper)
    save("GSE25066", X, uni)
    base = p2[p2.cohort == "GSE25066"].reindex(X.columns.astype(str))
    tr = pd.DataFrame([code("anthracycline_taxane", "", "na", st) for st in base.subtype], index=base.index)
    add(pd.concat([base[["label", "subtype", "reason"]], tr], axis=1).assign(cohort="GSE25066", platform="GPL96", arm=""))

    # I-SPY2: all arms
    X, C, _ = load_ispy2(mapper)
    C["arm"] = C.arm.str.replace("AMG-386", "AMG 386", regex=False)
    save("I-SPY2", X, uni)
    tr = pd.DataFrame([code("", a, "", st) for a, st in zip(C.arm, C.subtype)], index=C.index.astype(str))
    reason = np.where(C.label.isna(), "NO_OUTCOME", np.where(C.subtype == "unknown", "NO_SUBTYPE", ""))
    add(pd.concat([C[["label", "subtype"]].set_axis(tr.index), tr], axis=1)
        .assign(cohort="I-SPY2", platform="Agilent", arm=C.arm.to_numpy(), reason=reason))

    # P2 GEO microarray cohorts (same curation and duplicate rules as P2)
    probe_sets = {}
    for gse in ["GSE16446", "GSE20194", "GSE20271", "GSE22093", "GSE23988", "GSE32646", "GSE34138", "GSE50948", "GSE66305"]:
        pr, ge, cl = geo_cohort(gse, mapper)
        probe_sets[gse] = pr
        save(gse, ge, uni)
        base = p2[p2.cohort == gse].reindex(ge.columns.astype(str))
        arm = pd.Series("", index=base.index)
        if gse == "GSE66305":
            meta, _ = _series_meta(P2 / f"{gse}_series_matrix.txt.gz")
            am = meta["cher-lob arm"].reindex(base.index).map({"A": "trastuzumab", "B": "lapatinib", "C": "trastuzumab+lapatinib"})
            arm = am.fillna("")
        tr = pd.DataFrame([code(r.regimen, "", r.anti_her2, r.subtype) for r in base.itertuples()], index=base.index)
        if gse == "GSE66305":
            tr["anti_her2"] = np.where(arm.str.contains(r"\+"), "dual", "single")
        add(pd.concat([base[["label", "subtype", "reason", "platform"]], tr], axis=1).assign(cohort=gse, arm=arm))
        print(gse, ge.shape, flush=True)
    return pd.concat(rows)


def main() -> None:
    mapper, uni = GeneMapper(), universe()
    S = part_a(mapper, uni)
    S.index.name = "sample"
    S["reason"] = S.reason.fillna("")
    S.loc[(S.reason == "") & S.label.isna(), "reason"] = "NO_OUTCOME"
    S.loc[(S.reason == "") & (S.subtype == "unknown"), "reason"] = "NO_SUBTYPE"
    S["include"] = S.reason == ""
    assert S.index.is_unique, S.index[S.index.duplicated()][:5]
    OUT.mkdir(parents=True, exist_ok=True)
    S.to_csv(CUR / "p3_samples_a.tsv", sep="\t")
    inc = S[S.include]
    print(inc.groupby(["cohort", "platform"]).agg(n=("label", "size"), rd=("label", "sum")).to_string())
    print(len(inc), "included")


if __name__ == "__main__":
    main()
