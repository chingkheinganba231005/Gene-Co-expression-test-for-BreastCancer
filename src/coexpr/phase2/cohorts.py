"""Phase 2 (P2.1): curate the development cohorts onto one table of single-sample features.

Locked and never read here: GSE164458 (BrighTNess), GSE41998.

Outputs: data/curation/p2_samples.tsv (one row per patient, with exclusion reasons),
data/processed/phase2/features.parquet, docs/reports/P2_cohorts.md.

Usage:
    python -m coexpr.phase2.cohorts
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.mixture import GaussianMixture

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.microarray import _collapse, _series_meta, load_gse25066, load_ispy2
from coexpr.evaluate.o10b import CONFORMING, features

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data" / "raw" / "microarray"
P2 = RAW / "p2"
CUR = ROOT / "data" / "curation"
OUT = ROOT / "data" / "processed" / "phase2"
LOCKED = {"GSE164458", "GSE41998"}
DUP_R = 0.99           # rank correlation above which two arrays are the same tumour (O: bimodal, gap 0.96-0.99)
ERBB2_ENTREZ = "2064"


# ------------------------------------------------------------------ platform helpers
def read_annot(platform: str) -> pd.DataFrame:
    path = RAW / f"{platform}.annot.gz"
    with gzip.open(path, "rt") as fh:
        skip = next(i for i, line in enumerate(fh) if line.startswith("ID\t"))
    return pd.read_csv(path, sep="\t", skiprows=skip, dtype=str).set_index("ID")


def read_matrix(path: Path) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t", comment="!", index_col=0)
    x.index = x.index.astype(str)
    x = x.apply(pd.to_numeric, errors="coerce")
    if np.nanmax(x.to_numpy()) > 100:            # linear-scale intensities -> log2
        x = np.log2(x.clip(lower=1))
    return x


def platform_of(path: Path) -> str:
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!Series_platform_id"):
                return line.split("\t")[1].strip().strip('"')
    raise ValueError(path)


def to_genes(probes: pd.DataFrame, platform: str, mapper: GeneMapper) -> pd.DataFrame:
    ann = read_annot(platform)
    gid = ann["Gene ID"].reindex(probes.index)
    single = gid.where(gid.notna() & ~gid.fillna("").str.contains("///"))
    m = mapper.map_entrez_ids(list(single.dropna().unique()))
    ens = single.map(lambda g: m[g][0] if isinstance(g, str) else None)
    out, _ = _collapse(probes, ens)
    return out


def erbb2_call(probes: pd.DataFrame, platform: str) -> pd.Series:
    """HER2 status from ERBB2 expression (2-component Gaussian mixture within the cohort)."""
    ann = read_annot(platform)
    ids = ann.index[ann["Gene ID"] == ERBB2_ENTREZ].intersection(probes.index)
    v = probes.loc[ids].max(axis=0).to_numpy().reshape(-1, 1)
    gm = GaussianMixture(2, random_state=2026).fit(v)
    hi = int(np.argmax(gm.means_.ravel()))
    return pd.Series(gm.predict_proba(v)[:, hi] > 0.5, index=probes.columns)


def subtype(er, pr, her2) -> np.ndarray:
    """er/pr/her2: boolean-or-NaN arrays. HR+ = ER+ or PR+ (PR unknown -> ER decides)."""
    er, pr, her2 = (pd.Series(np.asarray(v, dtype="object")) for v in (er, pr, her2))
    hr = (er == True) | (pr == True)  # noqa: E712
    hr_known = er.notna()
    return np.select([her2 == True, (her2 == False) & hr_known & ~hr, (her2 == False) & hr],  # noqa: E712
                     ["HER2+", "TNBC", "HR+/HER2-"], "unknown")


def clin_frame(gsm, cohort, label, sub, anti_her2, regimen, platform, stratum_cov="") -> pd.DataFrame:
    return pd.DataFrame({"cohort": cohort, "label": label, "subtype": sub, "anti_her2": anti_her2,
                         "regimen": regimen, "platform": platform, "stratum_cov": stratum_cov},
                        index=pd.Index(gsm, name="sample"))


PN = {"P": True, "N": False, "positive": True, "negative": False, "ERpos": True, "ERneg": False}


# ------------------------------------------------------------------ cohorts
def geo_cohort(gse: str, mapper: GeneMapper):
    path = P2 / f"{gse}_series_matrix.txt.gz"
    meta, _ = _series_meta(path)
    platform = platform_of(path)
    probes = read_matrix(path)
    reason = pd.Series("", index=meta.index)
    if gse == "GSE16446":                      # TOP trial: epirubicin; ER-negative by eligibility
        lab = meta.pcr.map({"1": 0, "0": 1})
        her2 = meta.her2fishbin.map({"1": True, "0": False})
        her2 = her2.fillna(meta.erbb2bimod.map({"1": True, "0": False}))
        sub = subtype(np.full(len(meta), False), np.full(len(meta), np.nan), her2)
        clin = clin_frame(meta.index, gse, lab, sub, np.where(sub == "HER2+", "no", "na"), "anthracycline", platform)
    elif gse == "GSE20194":                    # MAQC-II, MDACC
        lab = meta.pcr_vs_rd.map({"RD": 1, "pCR": 0})
        sub = subtype(meta.er_status.map(PN), meta.pr_status.map(PN), meta["her2 status"].map(PN))
        code = meta["treatment code"].fillna("")
        com = meta["treatments comments"].fillna("").str.lower()
        anti = code.str.contains("H") | com.str.contains("herceptin|trastuzumab")
        clin = clin_frame(meta.index, gse, lab, sub, np.where(sub == "HER2+", np.where(anti, "yes", "no"), "na"),
                          "anthracycline_taxane", platform)
        reason[code.isin(["Tonly"])] = "WRONG_TREATMENT"
    elif gse == "GSE20271":                    # FAC vs T/FAC
        lab = meta["pcr or rd"].map({"RD": 1, "pCR": 0})
        sub = subtype(meta["er status"].map(PN), meta["pr status"].map(PN), meta["her 2 status"].map(PN))
        reg = meta["treatment received (1=fac, 2=t/fac)"].map({"1": "anthracycline", "2": "anthracycline_taxane"})
        clin = clin_frame(meta.index, gse, lab, sub, np.where(sub == "HER2+", "no", "na"), reg, platform)
    elif gse == "GSE22093":                    # MDACC FNA; HER2 not reported -> ERBB2 expression call
        lab = meta["pcr.v.rd"].map({"RD": 1, "pCR": 0})
        er = meta["er positive vs negative by immunohistochemistry"].map(PN)
        her2 = erbb2_call(probes, platform)
        sub = subtype(er, np.full(len(meta), np.nan), her2.reindex(meta.index))
        clin = clin_frame(meta.index, gse, lab, sub, np.where(sub == "HER2+", "unknown", "na"),
                          "anthracycline_based", platform)
    elif gse == "GSE23988":
        lab = meta["pcr.v.rd"].map({"RD": 1, "pCR": 0})
        clin = clin_frame(meta.index, gse, lab, "unknown", "na", "anthracycline_based", platform)
    elif gse == "GSE32646":                    # paclitaxel -> FEC
        lab = meta["pathologic response pcr ncr"].map({"nCR": 1, "pCR": 0})
        sub = subtype(meta["er status ihc"].map(PN), meta["pr status ihc"].map(PN), meta["her2 status fish"].map(PN))
        clin = clin_frame(meta.index, gse, lab, sub, np.where(sub == "HER2+", "no", "na"),
                          "anthracycline_taxane", platform)
    elif gse == "GSE34138":                    # NKI, AC; breast response (pCR incl. near-pCR in breast)
        lab = meta["response breast"].map({"PR+NR": 1, "pCR+npCR mamma": 0})
        sub = meta["clinical subtype"].map({"LUM": "HR+/HER2-", "TN": "TNBC"}).fillna("unknown").to_numpy()
        clin = clin_frame(meta.index, gse, lab, sub, "na", "anthracycline", platform)
    elif gse == "GSE50948":                    # NOAH: AT -> CMF +/- trastuzumab
        lab = meta.pcr.map({"RD": 1, "pCR": 0})
        sub = subtype(meta.er.map({"ER+": True, "ER-": False}), meta.pr.map({"PR+": True, "PR-": False}),
                      meta.her2.map({"HER2+": True, "HER2-": False}))
        anti = np.where(meta.arm == "HER2+ CT H", "yes", "no")
        clin = clin_frame(meta.index, gse, lab, sub, np.where(sub == "HER2+", anti, "na"),
                          "anthracycline_taxane", platform)
    elif gse == "GSE66305":                    # CHER-LOB: paclitaxel -> FEC + trastuzumab and/or lapatinib
        lab = meta["pcr (1=yes)"].map({"1": 0, "0": 1})
        clin = clin_frame(meta.index, gse, lab, "HER2+", "yes", "anthracycline_taxane", platform)
    else:
        raise ValueError(gse)
    clin["reason"] = reason
    return probes, to_genes(probes, platform, mapper), clin


def dedupe(probe_sets: dict[str, pd.DataFrame], order: list[str]) -> dict[str, list[str]]:
    """Same-platform duplicates: drop a sample whose rank profile correlates > DUP_R with a kept one."""
    common = sorted(set.intersection(*[set(probe_sets[g].index) for g in order]))
    kept, dups = None, {}
    for g in order:
        r = probe_sets[g].loc[common].rank()
        z = ((r - r.mean()) / r.std()).to_numpy()
        if kept is None:
            kept, dups[g] = z, []
            continue
        c = (z.T @ kept) / (len(common) - 1)
        d = c.max(axis=1) > DUP_R
        dups[g] = list(probe_sets[g].columns[d])
        kept = np.hstack([kept, z[:, ~d]])
    return dups


# ------------------------------------------------------------------ main
def main() -> None:
    mapper = GeneMapper()
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    defn = json.loads((ROOT / "data/processed/features/all/definition.json").read_text())
    sets = {**defn["baselines"], **{f"hub_{m}": g for m, g in defn["hub_sets"].items()}}
    OUT.mkdir(parents=True, exist_ok=True)

    clins, feats, cover = [], [], []

    # RNA-seq development cohorts (O7 features, `all`-fold definitions)
    s = pd.read_csv(CUR / "samples_A.tsv", sep="\t")
    s = s[s.role == "train"].set_index("gsm")
    F = pd.read_parquet(ROOT / "data/processed/features/all/features.parquet")
    c = pd.DataFrame({"cohort": s.gse, "label": s.label, "subtype": s.subtype,
                      "anti_her2": np.where(s.subtype == "HER2+", s.anti_her2, "na"),
                      "regimen": s.regimen, "platform": "RNA-seq", "stratum_cov": "",
                      "reason": np.where(s.include, "", s.reason.fillna("EXCLUDED_O2"))}, index=s.index)
    c.index.name = "sample"
    clins.append(c)
    feats.append(F.loc[F.index.intersection(c.index), list(sets)])

    # GSE25066 and I-SPY2 (O10b loaders)
    X, C, _ = load_gse25066(mapper)
    probes25066 = read_matrix(RAW / "GSE25066_series_matrix.txt.gz")
    C = C.assign(anti_her2=np.where(C.subtype == "HER2+", "no", "na"), regimen="anthracycline_taxane",
                 platform="GPL96", stratum_cov=C.source)
    C["reason"] = np.where(C.label.isna(), "NO_OUTCOME", "")
    gse25066 = (X, C)
    X, C, _ = load_ispy2(mapper)
    C["arm"] = C.arm.str.replace("AMG-386", "AMG 386", regex=False)
    conf = C.arm.isin(CONFORMING) | ((C.arm == "Paclitaxel + Neratinib") & (C.subtype == "HER2+"))
    C = C.assign(cohort="I-SPY2", anti_her2=np.where(C.subtype == "HER2+", np.where(
        C.arm.str.contains("Trastuzumab|T-DM1|Neratinib|Pertuzumab"), "yes", "no"), "na"),
        regimen="taxane_then_AC", platform="Agilent", stratum_cov=C.arm)
    C["reason"] = np.where(C.label.isna(), "NO_OUTCOME", np.where(conf, "", "WRONG_TREATMENT"))
    ispy = (X, C)

    probe_sets, genes = {"GSE25066": probes25066}, {}
    for g in ["GSE16446", "GSE20194", "GSE20271", "GSE22093", "GSE23988", "GSE32646", "GSE34138",
              "GSE50948", "GSE66305"]:
        assert g not in LOCKED
        pr, ge, cl = geo_cohort(g, mapper)
        probe_sets[g], genes[g] = pr, (ge, cl)
        print(g, pr.shape, flush=True)
    dups = dedupe({k: probe_sets[k] for k in ["GSE25066", "GSE20194", "GSE20271", "GSE22093", "GSE23988"]},
                  ["GSE25066", "GSE20194", "GSE20271", "GSE22093", "GSE23988"])

    for name, (X, C) in [("GSE25066", gse25066), ("I-SPY2", ispy)] + list(genes.items()):
        C = C.copy()
        C.index = C.index.astype(str)
        C.index.name = "sample"
        if name in dups:
            C.loc[C.index.isin(dups[name]) & (C.reason == ""), "reason"] = "DUPLICATE"
        C.loc[(C.reason == "") & C.label.isna(), "reason"] = "NO_OUTCOME"
        C.loc[(C.reason == "") & (C.subtype == "unknown"), "reason"] = "NO_SUBTYPE"
        if name == "GSE25066":
            C.loc[(C.reason == "") & (C.subtype == "HER2+"), "reason"] = "TOO_FEW_HER2"   # as in O10b
        Ff, cov = features(X, universe, sets)
        cover.append({"cohort": name, "platform": C.platform.iloc[0], **{k: f"{v[0]}/{v[1]}" for k, v in cov.items()}})
        clins.append(C[["cohort", "label", "subtype", "anti_her2", "regimen", "platform", "stratum_cov", "reason"]])
        feats.append(Ff.loc[C.index])

    clin = pd.concat(clins)
    clin["include"] = clin.reason == ""
    clin.loc[clin.include & (clin.groupby("cohort").include.transform("sum") < 30), "reason"] = "TOO_FEW"
    clin["include"] = clin.reason == ""
    clin.to_csv(CUR / "p2_samples.tsv", sep="\t")
    Fall = pd.concat(feats)
    Fall.index.name = "sample"
    Fall.to_parquet(OUT / "features.parquet")
    write_report(clin, pd.DataFrame(cover), dups)


def write_report(clin: pd.DataFrame, cover: pd.DataFrame, dups: dict) -> None:
    inc = clin[clin.include]
    t = inc.groupby(["cohort", "platform"]).agg(n=("label", "size"), residual_disease=("label", "sum")).reset_index()
    sub = inc.pivot_table(index="cohort", columns="subtype", values="label", aggfunc="size", fill_value=0)
    t = t.join(sub, on="cohort")
    ex = clin[~clin.include].groupby(["cohort", "reason"]).size().unstack(fill_value=0)
    md = ["# P2.1 — development cohorts", "",
          "Built by `python -m coexpr.phase2.cohorts`. Locked and never read: GSE164458 (BrighTNess), GSE41998.",
          "Features are single-sample singscores on the frozen `all`-fold gene sets (≥ 50% of a set's genes "
          "present, otherwise missing).", "",
          f"**Included: {len(inc)} patients in {inc.cohort.nunique()} cohorts** "
          f"({int(inc.label.sum())} residual disease).", "",
          t.to_markdown(index=False), "", "## Exclusions", "", ex.to_markdown(), "",
          "## Same-platform duplicates (U133A, rank correlation > 0.99)", "",
          "\n".join(f"- {g}: {len(v)} samples duplicated in an earlier series" for g, v in dups.items() if v), "",
          "## Feature gene coverage", "", cover.to_markdown(index=False), "",
          "## Curation notes", "",
          "- GSE16446 (TOP): ER-negative by eligibility; HER2 by FISH, else the authors' ERBB2 expression call.",
          "- GSE22093: HER2 not reported → ERBB2 expression call (2-component mixture); PR not reported.",
          "- GSE34138: label = breast response (pCR or near-pCR in the breast vs partial/no response): "
          "a different definition from ypT0/is ypN0.",
          "- GSE20194: trastuzumab use parsed from the treatment code / comments.",
          "- I-SPY2: arms meeting the Model A treatment rule only (as in O10b).",
          "- GSE25066: HER2+ (n = 6) excluded, as in O10b."]
    (ROOT / "docs" / "reports" / "P2_cohorts.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
