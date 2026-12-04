"""Model B Amendment 2: curate the long-follow-up Affymetrix cohorts (docs/MB_protocol.md, A2.1-A2.2).

Rules applied here (written before any endpoint value was summarised):
  * A2.1 cohort check: >= 100 tumour samples in the series, a relapse-type endpoint with time, and
    at least two of T (or size), N, grade recorded -- "recorded" = present for >= 50% of the
    patients left after duplicate and endpoint exclusions (the threshold used for clinical cohorts
    in P3). A series that fails is excluded whole, with the reason.
  * Endpoint DMFS > RFS/DFS > DSS, in years, censored at 10 years (finish() of curate.py).
  * Subtype: ER (and PR) as recorded; HER2 from IHC/FISH where recorded, else the ERBB2 RNA
    mixture call within the cohort (P2 rule). ER unknown -> subtype unknown -> excluded.
  * T from size (<= 2 cm 1, <= 5 cm 2, > 5 cm 3); N 0/1 (1-3 or "positive")/2 (>= 4); grade 1-3;
    age / 10. Treatment per cohort from the series description, per patient where recorded.
  * Duplicates: same-platform expression rank r > 0.99 against an earlier series (order below);
    the first copy is kept.

GSE6532 is one series on two platforms; its parts are separate strata ("GSE6532-GPL96",
"GSE6532-GPL570") and are held out together ("loco" = GSE6532).

Outputs:
  data/curation/mb_samples_arrays.tsv          one row per sample, columns as mb_samples.tsv + loco, platform
  data/processed/mb/features_arrays.parquet    prolif, immune, er, her2amp
  data/curation/mb_arrays_notes.md             cohort decisions and exclusion counts (no endpoint values)

Usage:
    python -m coexpr.modelb.arrays
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.modelb.curate import COLS, CUR, OUT, RAW, finish
from coexpr.phase2.cohorts import dedupe, erbb2_call, read_matrix, subtype, to_genes
from coexpr.phase3.cohorts import universe
from coexpr.phase3.features import compute, gene_sets
from coexpr.phase3.locked_test import series

ARR = RAW / "arrays"
SIG = ["prolif", "immune", "er", "her2amp"]
ORDER = {"GPL96": ["GSE7390", "GSE11121", "GSE6532-GPL96", "GSE45255"],
         "GPL570": ["GSE21653", "GSE42568", "GSE6532-GPL570"]}
NOT_ELIGIBLE = {
    "GSE20685": "T and N recorded only for the 83 patients with metastasis (missingness follows the outcome); "
                "grade not recorded; some neoadjuvant chemotherapy",
    "GSE12093": "no T, N or grade in the annotation (fails A2.1)",
    "GSE1456": "grade only (fails A2.1)",
    "GSE17705": "node only (fails A2.1)",
    "GSE58812": "no T, N or grade (fails A2.1)",
    "GSE3494": "no clinical characteristics in the series matrix (fails A2.1)",
}


def num(s) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


def t_from_cm(cm: pd.Series) -> np.ndarray:
    cm = num(cm).where(lambda v: v > 0)
    return np.select([cm <= 2, cm <= 5, cm > 5], [1.0, 2.0, 3.0], np.nan)


def yn(s: pd.Series, pos: str = "1", neg: str = "0") -> pd.Series:
    return s.map({pos: True, neg: False})


def frame(m, cohort, er, pr, her2, time_y, event, age, T, N, grade, chemo, endo, anti, reason=None):
    d = pd.DataFrame({"cohort": cohort, "subtype": subtype(er, pr, her2), "time": np.asarray(time_y, float),
                      "event": np.asarray(event, float), "age": np.asarray(age, float) / 10,
                      "T": np.asarray(T, float), "N": np.asarray(N, float), "grade": np.asarray(grade, float),
                      "chemo": chemo, "endocrine": endo, "anti_her2": anti}, index=m.index)
    d["pre"] = "" if reason is None else reason
    return d


def meta(name: str, probes: pd.DataFrame, platform: str) -> pd.DataFrame:
    m = series(ARR / f"{name}_series_matrix.txt.gz")
    rna_her2 = erbb2_call(probes, platform).reindex(m.index)
    if name == "GSE7390":       # TRANSBIG, node-negative, systemically untreated
        return frame(m, name, yn(m["ch1:er"]), np.nan, rna_her2, num(m["ch1:t.dmfs"]) / 365.25, num(m["ch1:e.dmfs"]),
                     num(m["ch1:age"]), t_from_cm(m["ch1:size"]), 0.0, num(m["ch1:grade"]), 0.0, 0.0, 0.0)
    if name == "GSE11121":      # Mainz, node-negative, untreated; time in months; ER not annotated
        return frame(m, name, np.nan, np.nan, rna_her2, num(m["ch1:t.dmfs"]) / 12, num(m["ch1:e.dmfs"]),
                     np.nan, t_from_cm(m["ch1:size_in_cm"]), 0.0, num(m["ch1:grade"]), 0.0, 0.0, 0.0)
    if name == "GSE21653":      # Marseille IPC, surgery first; DFS in months; adjuvant therapy not annotated
        her2 = yn(m["ch1:erbb2"]).astype(object).where(m["ch1:erbb2"].isin(["0", "1"]), rna_her2)
        pt = m["ch1:pt"].str.extract(r"pT(\d)")[0].astype(float).clip(upper=3)
        return frame(m, name, yn(m["ch1:er ihc"]), yn(m["ch1:pr ihc"]), her2, num(m["ch1:dfs time (months)"]) / 12,
                     num(m["ch1:dfs evt"]), num(m["ch1:age at diagnosis"]), pt, num(m["ch1:pn"]),
                     num(m["ch1:sbr grade"]), np.nan, np.nan, np.nan)
    if name == "GSE42568":      # Dublin; RFS in days; adjuvant therapy not annotated
        normal = m["ch1:tissue"].eq("normal breast")
        return frame(m, name, yn(m["ch1:er_status"]), np.nan, rna_her2,
                     num(m["ch1:relapse free survival time_days"]) / 365.25, num(m["ch1:relapse free survival event"]),
                     num(m["ch1:age"]), t_from_cm(m["ch1:size"]), num(m["ch1:lymph node status"]),
                     num(m["ch1:grade"]), np.nan, np.nan, np.nan, np.where(normal, "normal tissue", ""))
    if name == "GSE45255":      # IJB / JRH / NUH; DMFS in years; treatment per patient
        st = m["ch1:her2 status"].map({"He+": True, "He-": False})
        her2 = st.astype(object).where(st.notna(), rna_her2)
        endo = num(m["ch1:characteristics"].str.extract(r":\s*(\S+)$")[0])
        return frame(m, name, m["ch1:er status"].map({"ER+": True, "ER-": False}),
                     m["ch1:pgr status"].map({"PgR+": True, "PgR-": False}), her2, num(m["ch1:dmfs time"]),
                     num(m["ch1:dmfs event (defined as distant metastasis or death from breast cancer)"]),
                     num(m["ch1:patient age"]), t_from_cm(num(m["ch1:size (mm)"]) / 10),
                     m["ch1:ln status"].map({"LN-": 0.0, "LN+": 1.0}),
                     num(m["ch1:histological grade"].str[1:]), num(m["ch1:chemo? (0=no, 1=yes)"]), endo, np.nan)
    if name.startswith("GSE6532"):  # tamoxifen-treated (OXFT, KIT, GUYT) and untreated (OXFU, KIU) parts
        grp = m.get("ch1:series", pd.Series(np.nan, m.index)).fillna(
            m.get("ch1:sample name", m["title"]).fillna(m["title"]).str.split("_").str[0])
        tam = grp.isin(["OXFT", "KIT", "GUYT"]).astype(float)
        days = num(m["ch1:t.dmfs"])
        ev = num(m["ch1:e.dmfs"])
        if "ch1:distant rfs" in m:   # untreated rows annotated in the other layout
            days = days.fillna(num(m["ch1:time rfs"]))
            ev = ev.fillna(num(m["ch1:distant rfs"]))
        er = m["ch1:er"].map({"1": True, "0": False})
        pgr = m.get("ch1:pgr", pd.Series(np.nan, m.index)).map({"1": True, "0": False})
        node = num(m.get("ch1:node", pd.Series(np.nan, m.index)))
        grade = num(m.get("ch1:grade", pd.Series(np.nan, m.index)))
        d = frame(m, name, er, pgr, rna_her2, days / 365.25, ev, num(m["ch1:age"]), t_from_cm(m["ch1:size"]),
                  node, grade, 0.0, tam, 0.0)
        d["part"] = grp
        return d
    raise ValueError(name)


def main() -> None:
    uni, sets = universe(), gene_sets()
    sets = {k: sets[k] for k in SIG}
    mapper = GeneMapper()
    notes = ["# Model B Amendment 2 — array cohort curation", "",
             "Generated by `coexpr.modelb.arrays`. Cohort decisions use annotation fields only; no endpoint "
             "values are summarised here.", "", "## Series not eligible (A2.1)", ""]
    notes += [f"- {k}: {v}" for k, v in NOT_ELIGIBLE.items()]
    probes, metas = {}, {}
    for plat, names in ORDER.items():
        for n in names:
            probes[n] = read_matrix(ARR / f"{n}_series_matrix.txt.gz")
            metas[n] = meta(n, probes[n], plat)
    # tumour samples only for the duplicate check
    tum = {n: probes[n][metas[n].index[metas[n].pre.eq("")]] for n in probes}
    dups = {}
    for plat, names in ORDER.items():
        dups.update(dedupe({n: tum[n] for n in names}, names))

    out, feats, rows = [], [], []
    for plat, names in ORDER.items():
        for n in names:
            d = metas[n].copy()
            d.loc[d.index.isin(dups[n]) & d.pre.eq(""), "pre"] = "duplicate of an earlier series"
            d = finish(d)
            d["reason"] = d.pre.where(d.pre.ne(""), d.reason)
            d["include"] = d.reason.eq("")
            d["platform"] = plat
            d["loco"] = n.split("-")[0]
            d["case"] = d.index
            out.append(d)
            G = to_genes(tum[n], plat, mapper).reindex(uni)
            F, cov = compute(G, plat, sets, uni)
            F.index = G.columns
            feats.append(F)
            rows.append({"cohort": n, "platform": plat, "samples": len(d),
                         "duplicates": int(d.reason.eq("duplicate of an earlier series").sum()),
                         "included": int(d.include.sum()),
                         **{f"cov_{k}": f"{cov[k]}/{len(sets[k])}" for k in sets}})
    S = pd.concat(out)
    # A2.1 recorded check on included patients, per series
    inc = S[S.include]
    rec = inc[["T", "N", "grade"]].notna().groupby(inc.loco).mean()
    n_ok = (rec >= 0.5).sum(axis=1)
    size = S[S.reason.ne("normal tissue")].groupby("loco").size()
    fail = [g for g in rec.index if n_ok[g] < 2 or size[g] < 100]
    for g in fail:
        S.loc[S.loco.eq(g) & S.include, "reason"] = "series fails A2.1 (clinical factors / size)"
    S["include"] = S.reason.eq("")
    S.index.name = "sample"
    S[COLS + ["case", "loco", "platform"]].to_csv(CUR / "mb_samples_arrays.tsv", sep="\t")
    F = pd.concat(feats)
    F.index.name = "sample"
    F.to_parquet(OUT / "features_arrays.parquet")

    notes += ["", "## Eligible series", "", pd.DataFrame(rows).to_markdown(index=False), "",
              "Fraction of included patients with each clinical factor recorded (A2.1 needs >= 2 at >= 50%):", "",
              rec.round(2).to_markdown(), "",
              f"Series failing the check after exclusions: {fail or 'none'}", "",
              "## Exclusions", "", S[~S.include].groupby(["cohort", "reason"]).size().rename("n").to_frame().to_markdown(), "",
              "## Included patients by stratum (counts only)", "",
              S[S.include].groupby(["loco", "cohort", "subtype"]).size().rename("n").to_frame().to_markdown(), "",
              "Treatment: GSE7390, GSE11121 and the OXFU/KIU parts of GSE6532 untreated; OXFT/KIT/GUYT parts of "
              "GSE6532 tamoxifen only; GSE45255 chemotherapy and endocrine therapy per patient; GSE21653 and "
              "GSE42568 not annotated (missing -> stratum mean).", ""]
    (CUR / "mb_arrays_notes.md").write_text("\n".join(notes))
    print("\n".join(notes))


if __name__ == "__main__":
    main()
