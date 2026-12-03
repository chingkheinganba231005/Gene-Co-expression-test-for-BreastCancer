"""O11: reduced-scope drug-evidence layer (docs/O11_drug_layer_protocol.md).

    python -m coexpr.drugs.o11            # marker levels, validation, drug evidence, frozen reference, report
"""
from __future__ import annotations

import datetime as dt
import html
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.benchmark import auc, ci
from coexpr.evaluate.microarray import load_gse25066, load_ispy2
from coexpr.features.extract import representation
from coexpr.phase2.cohorts import geo_cohort, read_matrix, to_genes
from coexpr.phase2.scorer import PLATFORM_ALIAS, log2_to_counts_like

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
RAW = ROOT / "data" / "raw"
LOCK = ROOT / "data" / "processed" / "phase2" / "locked"
FROZEN = ROOT / "frozen" / "model_A_v1"
MARKERS = {"ERBB2": "ENSG00000141736", "ESR1": "ENSG00000091831", "PGR": "ENSG00000082175",
           "AR": "ENSG00000169083", "CD274": "ENSG00000120217", "TACSTD2": "ENSG00000184292"}
NO_T1 = {"GSE22093", "GSE16446"}          # HER2 call derived from ERBB2 RNA (circularity rule)
TARGETS = {"ERBB2": (0.85, 0.80), "ESR1": (0.90, 0.85)}
SEED = 2026


# ------------------------------------------------------------------ single-sample marker level
def microarray_levels(X: pd.DataFrame, universe: list[str]) -> pd.DataFrame:
    """Rank among universe genes present / number present (per sample)."""
    X = X.loc[X.index.intersection(universe)]
    R = X.rank(axis=0) / X.notna().sum(axis=0)
    return R.reindex(list(MARKERS.values())).T.set_axis(list(MARKERS), axis=1)


def rnaseq_levels(x: pd.DataFrame, universe: list[str], log2: bool = False) -> pd.DataFrame:
    R, _ = representation(log2_to_counts_like(x) if log2 else x, universe, "counts")
    return R.reindex(list(MARKERS.values())).T.set_axis(list(MARKERS), axis=1)


def development_clinical() -> pd.DataFrame:
    """All development patients since P2.5: included Phase 2 patients + the two former locked cohorts."""
    smp = pd.read_csv(CUR / "p2_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    clin = smp[smp.include][["cohort", "subtype", "platform"]].copy()
    for name in ("GSE164458", "GSE41998"):
        c = pd.read_csv(LOCK / f"{name}_clinical.tsv", sep="\t", index_col=0)
        clin = pd.concat([clin, c[["cohort", "subtype", "platform"]]])
    return clin


def iter_expression(clin: pd.DataFrame, mapper: GeneMapper):
    """Yield (cohort, input_type, genes x samples expression) for every development cohort."""
    for gse in clin[clin.platform == "RNA-seq"].cohort.unique():
        if gse == "GSE164458":
            continue
        x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet")
        yield gse, "rnaseq_counts", x[clin.index[clin.cohort == gse]]
    X, _, _ = load_gse25066(mapper)
    yield "GSE25066", "microarray_log2", X[clin.index[clin.cohort == "GSE25066"]]
    X, _, _ = load_ispy2(mapper)
    yield "I-SPY2", "microarray_log2", X[clin.index[clin.cohort == "I-SPY2"]]
    for gse in clin[~clin.cohort.isin(["GSE25066", "I-SPY2", "GSE41998"]) & (clin.platform != "RNA-seq")].cohort.unique():
        _, genes, _ = geo_cohort(gse, mapper)
        print(gse, flush=True)
        yield gse, "microarray_log2", genes[clin.index[clin.cohort == gse]]
    b = clin.index[clin.cohort == "GSE164458"]
    meta = pd.read_csv(CUR / "metadata_raw" / "GSE164458.tsv", sep="\t", dtype=str).set_index("gsm")
    x = pd.read_csv(RAW / "GSE164458" / "GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz",
                    sep="\t", index_col=0)
    x.columns = [str(c) for c in x.columns]
    x = x.rename(columns={t.split("_")[0]: g for g, t in meta.sample_title.items()})[b]
    ens = pd.Series({s: mapper.map_symbol(s)[0] for s in x.index}).reindex(x.index)
    yield "GSE164458", "rnaseq_log2", x[ens.notna().to_numpy()].groupby(ens.dropna().to_numpy()).mean()
    g = read_matrix(RAW / "microarray" / "locked" / "GSE41998_series_matrix.txt.gz")
    yield "GSE41998", "microarray_log2", to_genes(g, "GPL571", mapper)[clin.index[clin.cohort == "GSE41998"]]


def all_levels() -> pd.DataFrame:
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    clin = development_clinical()
    parts = []
    for _, kind, X in iter_expression(clin, GeneMapper()):
        parts.append(microarray_levels(X, universe) if kind == "microarray_log2"
                     else rnaseq_levels(X, universe, log2=kind == "rnaseq_log2"))
    out = clin.join(pd.concat(parts), how="inner")
    out["ref_platform"] = out.platform.map(lambda p: PLATFORM_ALIAS.get(p, p))
    assert len(out) == len(clin), (len(out), len(clin))
    return out


class MarkerLayer:
    """Single-patient marker levels, percentiles, subtype check and drug context (frozen markers.json)."""

    def __init__(self, spec: dict):
        self.spec = spec
        self.universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()

    @classmethod
    def load(cls, path: Path | str = FROZEN / "markers.json") -> "MarkerLayer":
        return cls(json.loads(Path(path).read_text()))

    def levels(self, expr: pd.DataFrame, input_type: str) -> pd.DataFrame:
        if input_type == "microarray_log2":
            return microarray_levels(expr, self.universe)
        return rnaseq_levels(expr, self.universe, log2=input_type == "rnaseq_log2")

    def report(self, level: pd.Series, subtype: str, platform: str) -> dict:
        p = PLATFORM_ALIAS.get(platform, platform)
        ref, thr = self.spec["reference_quantiles"].get(p, {}), self.spec["subtype_check_thresholds"].get(p, {})
        shown = self.spec["subtype_check_shown"].get(p, {})
        out = {}
        for m in MARKERS:
            q = ref.get(m)
            v = level.get(m)
            r = {"level": None if pd.isna(v) else float(v),
                 "percentile_on_platform": None if (q is None or pd.isna(v)) else
                 float(np.interp(v, q, np.linspace(0, 1, len(q)))), "check": None}
            if m in thr and shown.get(m) and not pd.isna(v):
                pos = subtype == ("HER2+" if m == "ERBB2" else "HR+/HER2-")
                neg = subtype != "HER2+" if m == "ERBB2" else subtype == "TNBC"
                if neg and v > thr[m]["median_pos"]:
                    r["check"] = f"{m} RNA high for the stated subtype: consider confirming"
                elif pos and v < thr[m]["median_neg"]:
                    r["check"] = f"{m} RNA low for the stated subtype: consider confirming"
            r["drugs"] = [d for d in self.spec["drugs"] if d["marker"] == m]
            out[m] = r
        return {"markers": out, "notice": self.spec["notice"]}


# ------------------------------------------------------------------ validation
def pooled_auc(d: pd.DataFrame, marker: str, pos: list[str], neg: list[str], exclude=()) -> tuple[float, pd.DataFrame]:
    d = d[d.subtype.isin(pos + neg) & ~d.cohort.isin(exclude)].assign(y=lambda e: e.subtype.isin(pos).astype(int))
    rows = []
    for c, e in d.groupby("cohort"):
        if e.y.sum() >= 10 and (1 - e.y).sum() >= 10:
            rows.append({"cohort": c, "platform": e.platform.iloc[0], "n": len(e), "pos": int(e.y.sum()),
                         "AUROC": auc(e.y.to_numpy(), e[marker].to_numpy())})
    T = pd.DataFrame(rows)
    return float(np.average(T.AUROC, weights=T.n)), T


def boot_auc(d: pd.DataFrame, marker: str, pos, neg, exclude=(), n=2000) -> tuple[float, float]:
    d = d[d.subtype.isin(pos + neg) & ~d.cohort.isin(exclude)].assign(y=lambda e: e.subtype.isin(pos).astype(int))
    ok = [c for c, e in d.groupby("cohort") if e.y.sum() >= 10 and (1 - e.y).sum() >= 10]
    d = d[d.cohort.isin(ok)].reset_index(drop=True)
    groups = [np.flatnonzero(m) for _, m in pd.get_dummies(d.cohort + "|" + d.y.astype(str)).items()]
    rng = np.random.default_rng(SEED)
    vals = []
    for _ in range(n):
        e = d.iloc[np.concatenate([rng.choice(g, len(g)) for g in groups])]
        vals.append(np.average([auc(f.y.to_numpy(), f[marker].to_numpy()) for _, f in e.groupby("cohort")],
                               weights=[len(f) for _, f in e.groupby("cohort")]))
    return ci(vals)


def subtype_check(L: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    """Per platform medians; flag rules from the protocol."""
    thr, flags = {}, pd.Series(False, index=L.index)
    reason = pd.Series("", index=L.index)
    for p, e in L.groupby("ref_platform"):
        t = {}
        h = e[~e.cohort.isin(NO_T1)]
        if (h.subtype == "HER2+").sum() >= 10 and (h.subtype != "HER2+").sum() >= 10:
            t["ERBB2"] = {"median_pos": float(h.ERBB2[h.subtype == "HER2+"].median()),
                          "median_neg": float(h.ERBB2[h.subtype != "HER2+"].median())}
        if (e.subtype == "HR+/HER2-").sum() >= 10 and (e.subtype == "TNBC").sum() >= 10:
            t["ESR1"] = {"median_pos": float(e.ESR1[e.subtype == "HR+/HER2-"].median()),
                         "median_neg": float(e.ESR1[e.subtype == "TNBC"].median())}
        thr[p] = t
    for i, r in L.iterrows():
        t = thr.get(r.ref_platform, {})
        if "ERBB2" in t and r.cohort not in NO_T1:
            if r.subtype != "HER2+" and r.ERBB2 > t["ERBB2"]["median_pos"]:
                reason[i] = "ERBB2 high for stated HER2−"
            elif r.subtype == "HER2+" and r.ERBB2 < t["ERBB2"]["median_neg"]:
                reason[i] = "ERBB2 low for stated HER2+"
        if "ESR1" in t and not reason[i]:
            if r.subtype == "TNBC" and r.ESR1 > t["ESR1"]["median_pos"]:
                reason[i] = "ESR1 high for stated TNBC"
            elif r.subtype == "HR+/HER2-" and r.ESR1 < t["ESR1"]["median_neg"]:
                reason[i] = "ESR1 low for stated HR+"
    return thr, reason


# ------------------------------------------------------------------ drug evidence
def _get(url: str, data: bytes | None = None) -> str:
    for k in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": "research-pipeline"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode("utf-8", "ignore")
        except Exception:
            if k == 3:
                raise
            time.sleep(2 ** k)
    return ""


def fda_label(name: str) -> dict:
    q = urllib.parse.quote(f'openfda.generic_name:"{name}"')
    try:
        res = json.loads(_get(f"https://api.fda.gov/drug/label.json?search={q}&limit=50"))["results"]
    except Exception:
        return {"fda_found": False}
    nm = name.lower()

    def rank(r):
        gs = [g.lower() for g in r.get("openfda", {}).get("generic_name", [])]
        return 0 if nm in gs else 1 if any(g.startswith(nm) for g in gs) else 2 if any(nm in g for g in gs) else 3
    best = [r for r in res if r.get("indications_and_usage") and rank(r) < 3]
    if not best:
        return {"fda_found": False}
    has_breast = lambda r: bool(re.search("breast", " ".join(r["indications_and_usage"]), re.I))  # noqa: E731
    best.sort(key=lambda r: (rank(r), not has_breast(r), -int(r.get("effective_time", "0") or 0)))
    r = best[0]
    ind = re.sub(r"\s+", " ", " ".join(r["indications_and_usage"]))
    return {"fda_found": True, "fda_brand": ", ".join(r["openfda"].get("brand_name", [])[:2]),
            "fda_label_date": r.get("effective_time", ""), "fda_set_id": r.get("set_id", ""),
            "indications": ind}


FLAGS = {"breast": r"breast", "HER2": r"HER2|ERBB2",
         "HR": r"hormone[- ]receptor|HR[- ]positive|HR\+|estrogen[- ]receptor|ER[- ]positive",
         "PD-L1": r"PD-L1", "TNBC": r"triple[- ]negative|TNBC",
         "DNA marker": r"PIK3CA|AKT1|PTEN|ESR1\s*-?\s*mutat|BRCA"}
NOT_INDICATION = r"insufficient|not been (established|studied|shown)|limitations? of use|not indicated|not recommended"


def breast_sentences(ind: str) -> str:
    """Sentences of the indications text that concern breast cancer and state an indication."""
    s = re.split(r"(?<=[.;])\s+|\s(?=•)", ind)
    return " ".join(x for x in s if re.search(r"breast|TNBC", x, re.I) and not re.search(NOT_INDICATION, x, re.I))


def hk_registry(keyword: str) -> dict:
    data = urllib.parse.urlencode({"keyword": keyword, "searchType": "O", "pageNoRequested": "1", "userType": "E",
                                   "fromLang": "en", "fromSection": "consumer", "perPage": "1000"}).encode()
    t = _get("https://www.drugoffice.gov.hk/eps/drug/productSearchOneFieldAction", data)
    t = re.sub(r"<script.*?</script>|<style.*?</style>", "", t, flags=re.S)
    txt = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", t)))
    regs = sorted(set(re.findall(r"HK-\d{5}", txt)) - {"HK-"})
    upd = re.search(r"Last Updated: (\S+)", txt)
    return {"hk_registered": bool(regs), "hk_products": len(regs), "hk_reg_nos": " ".join(regs[:8]),
            "hk_db_updated": upd.group(1) if upd else ""}


def drug_table() -> pd.DataFrame:
    cfg = yaml.safe_load((ROOT / "config" / "drug_markers.yaml").read_text())["drugs"]
    rows = []
    for d in cfg:
        r = {**d, **fda_label(d["fda"]), **hk_registry(d["hk"])}
        ind = breast_sentences(r.get("indications", "") or "")
        r["breast_indication_text"] = ind[:1500]
        for k, pat in FLAGS.items():
            r[f"mentions_{k}"] = bool(re.search(pat, ind, re.I))
        rows.append(r)
        print(d["drug"], r.get("fda_found"), r["hk_registered"], flush=True)
    T = pd.DataFrame(rows)
    T["shown"] = T.fda_found.fillna(False) & T.mentions_breast

    def wording(r):
        if not r.shown:
            return "not shown (no breast-cancer indication in the current US label)"
        sel = {"ERBB2": r.mentions_HER2, "ESR1": r.mentions_HR, "CD274": r["mentions_PD-L1"]}.get(r.marker, False)
        w = (f"label requires {'HER2' if r.marker == 'ERBB2' else 'hormone-receptor' if r.marker == 'ESR1' else 'PD-L1'}"
             "-positive disease (for at least one indication)") if sel else "breast-cancer label, not selected by this marker"
        if r["mentions_DNA marker"]:
            w += "; label also requires a DNA test for some indications"
        return w
    T["statement"] = T.apply(wording, axis=1)
    T["retrieved"] = dt.date.today().isoformat()
    return T


# ------------------------------------------------------------------ main
def main() -> None:
    import sys
    if "--reuse-levels" in sys.argv and (CUR / "o11_markers.tsv").exists():
        L = pd.read_csv(CUR / "o11_markers.tsv", sep="\t", index_col=0).drop(columns=["subtype_check"], errors="ignore")
    else:
        L = all_levels()
        L.to_csv(CUR / "o11_markers.tsv", sep="\t")
    res, per = {}, {}
    contr = {"ERBB2": (["HER2+"], ["HR+/HER2-", "TNBC"], NO_T1), "ESR1": (["HR+/HER2-"], ["TNBC"], ()),
             "PGR": (["HR+/HER2-"], ["TNBC"], ())}
    for m, (pos, neg, ex) in contr.items():
        est, T = pooled_auc(L, m, pos, neg, ex)
        lo, hi = boot_auc(L, m, pos, neg, ex)
        tgt = TARGETS.get(m)
        res[m] = {"auroc": est, "ci_low": lo, "ci_high": hi, "patients": int(T.n.sum()), "cohorts": len(T),
                  "target": f"≥ {tgt[0]} (lower ≥ {tgt[1]})" if tgt else "none (descriptive)",
                  "pass": bool(est >= tgt[0] and lo >= tgt[1]) if tgt else None}
        per[m] = T
        print(m, res[m], flush=True)
    thr, reason = subtype_check(L)
    for m in ("ERBB2", "ESR1"):
        if not res[m]["pass"]:
            for p in thr:
                thr[p].pop(m, None)
            reason[reason.str.startswith(m)] = ""
    L["subtype_check"] = reason
    L.to_csv(CUR / "o11_markers.tsv", sep="\t")
    guard = display_guard(L, thr)
    D = drug_table()
    D.to_csv(CUR / "o11_drugs.tsv", sep="\t", index=False)
    qs = np.linspace(0, 1, 101)
    ref = {p: {m: (np.quantile(e[m].dropna(), qs).round(5).tolist() if e[m].notna().any() else None)
               for m in MARKERS}
           for p, e in L.groupby("ref_platform")}
    spec = {"version": "A_v1-markers", "created": dt.date.today().isoformat(), "markers": MARKERS,
            "level": "within-sample rank in the fixed universe (RNA-seq: frozen representation; microarray: "
                     "rank among universe genes present / number present)",
            "reference_quantiles": ref, "platform_alias": PLATFORM_ALIAS,
            "reference_patients": L.groupby("ref_platform").size().to_dict(),
            "validation": res, "subtype_check_thresholds": thr,
            "subtype_check_shown": {p: {m: g["shown"] for m, g in v.items()} for p, v in guard.items()},
            "drugs": D[D.shown][["marker", "drug", "fda_brand", "fda_label_date", "statement", "hk_registered",
                                 "hk_products", "hk_db_updated", "retrieved"]].to_dict(orient="records"),
            "notice": "Marker RNA is not the test used to select these drugs (IHC / ISH / sequencing are). "
                      "Hong Kong registration is not an approved indication or reimbursement. Research use only."}
    (FROZEN / "markers.json").write_text(json.dumps(spec, indent=1, ensure_ascii=False))
    write_report(L, res, per, thr, D, guard)


def display_guard(L: pd.DataFrame, thr: dict, max_rate: float = 0.10) -> dict:
    out = {}
    for p, t in thr.items():
        e = L[L.ref_platform == p]
        for m in t:
            groups = (["HER2+", "HER2-"] if m == "ERBB2" else ["HR+/HER2-", "TNBC"])
            rates = {}
            for g in groups:
                sel = e[(e.subtype != "HER2+") if g == "HER2-" else (e.subtype == g)]
                if m == "ERBB2":
                    sel = sel[~sel.cohort.isin(NO_T1)]
                rates[g] = float(sel.subtype_check.str.startswith(m).mean())
            out.setdefault(p, {})[m] = {**{f"flag_rate_{g}": round(v, 3) for g, v in rates.items()},
                                        "shown": bool(max(rates.values()) <= max_rate)}
    return out


def write_report(L, res, per, thr, D, guard) -> None:
    r3 = lambda d: d.round(3).to_markdown(index=False)  # noqa: E731
    V = pd.DataFrame([{"marker": m, **v} for m, v in res.items()])
    fl = L.assign(flag=L.subtype_check != "").groupby(["ref_platform", "subtype"]).flag.agg(["size", "mean"]) \
        .rename(columns={"size": "patients", "mean": "flag_rate"}).reset_index()
    why = L[L.subtype_check != ""].subtype_check.value_counts().rename_axis("flag").reset_index(name="patients")
    cols = ["marker", "drug", "fda_brand", "fda_label_date", "mentions_breast", "mentions_HER2", "mentions_HR",
            "mentions_PD-L1", "mentions_TNBC", "mentions_DNA marker", "shown", "statement", "hk_registered",
            "hk_products", "hk_reg_nos"]
    md = ["# O11 — drug-evidence layer (reduced scope)", "",
          "Protocol: `docs/O11_drug_layer_protocol.md` (committed before any statistic). Context only: nothing here "
          "changes the resistance score or recommends a treatment.", "",
          f"Patients: {len(L)} ({L.cohort.nunique()} cohorts; Phase 2 development + the two former locked cohorts).", "",
          "## Does the RNA level agree with the clinical marker?", "",
          "AUROC within cohort (patient-weighted over cohorts with ≥ 10 per class), bootstrap 95% CI.", "",
          r3(V), ""]
    for m, T in per.items():
        md += [f"<details><summary>{m} by cohort</summary>", "", r3(T), "", "</details>", ""]
    md += ["## Subtype check (descriptive)", "",
           "Flag when the RNA level is past the median of the opposite clinical group on the same platform "
           "(only for markers that passed their target).", "", r3(fl), "", why.to_markdown(index=False), "",
           "### Post-hoc display guard (decided after seeing the flag rates above)", "",
           "Absolute RNA levels shift between studies even on one platform (e.g. ERBB2 ranks near 0.85–0.89 in TNBC on "
           "RNA-seq vs ≈ 0.5 on microarrays; the RNA-seq HER2+ reference is two small cohorts), so a median rule can "
           "flag many patients whose subtype is right. The app shows the subtype check for a marker on a platform only "
           "if it flags ≤ 10% of patients in each clinical group there; otherwise it shows the level alone.", "",
           r3(pd.DataFrame([{"platform": p, "marker": m, **g} for p, v in guard.items() for m, g in v.items()])), "",
           "## Drug evidence", "",
           f"US FDA label indications (openFDA) and Hong Kong Drug Office registered products, retrieved "
           f"{dt.date.today().isoformat()} (HK database last updated {D.hk_db_updated.iloc[0]}). Registration is not an "
           "approved indication or reimbursement.", "", D[cols].to_markdown(index=False), "",
           "Frozen reference for the app: `frozen/model_A_v1/markers.json`.", ""]
    (ROOT / "docs" / "reports" / "O11_drug_layer.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:30]))


if __name__ == "__main__":
    main()
