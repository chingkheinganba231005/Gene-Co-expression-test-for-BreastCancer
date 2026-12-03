"""P2.5: one-time locked test of the frozen Model A v1 (docs/P2_locked_test_protocol.md).

Step 1 (label-free except class counts):   python -m coexpr.phase2.locked_test --curate
Step 2 (the one-time evaluation):          python -m coexpr.phase2.locked_test --evaluate
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.benchmark import auc, auc_strat, calibration, ci
from coexpr.evaluate.microarray import _series_meta
from coexpr.phase2.cohorts import dedupe, read_matrix, to_genes
from coexpr.phase2.scorer import FrozenModel

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
LOCK = ROOT / "data" / "processed" / "phase2" / "locked"
RAW = ROOT / "data" / "raw"
FROZEN = ROOT / "frozen" / "model_A_v1"
SEED = 2026
GSE41998_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE41nnn/GSE41998/matrix/GSE41998_series_matrix.txt.gz"


# ------------------------------------------------------------------ step 1: curation
def curate_brightness(mapper: GeneMapper, models: dict) -> tuple[pd.DataFrame, dict, list[str]]:
    s = pd.read_csv(CUR / "samples_A.tsv", sep="\t")
    s = s[(s.gse == "GSE164458") & s.include].set_index("gsm")
    meta = pd.read_csv(CUR / "metadata_raw" / "GSE164458.tsv", sep="\t", dtype=str).set_index("gsm")
    x = pd.read_csv(RAW / "GSE164458" / "GSE164458_BrighTNess_RNAseq_log2_Processed_ASTOR.txt.gz",
                    sep="\t", index_col=0)
    x.columns = [str(c) for c in x.columns]
    title_to_gsm = {t.split("_")[0]: g for g, t in meta.sample_title.items()}
    x = x.rename(columns=title_to_gsm)[s.index]
    ens = pd.Series({sym: mapper.map_symbol(sym)[0] for sym in x.index})
    ok = ens.reindex(x.index).notna().to_numpy()
    X = x[ok].groupby(ens.reindex(x.index)[ok].to_numpy()).mean()
    feats = {k: m.compute_features(X, "rnaseq_log2") for k, m in models.items()}
    clin = pd.DataFrame({"cohort": "GSE164458", "label": s.label.astype(int), "subtype": "TNBC",
                         "arm": meta.planned_arm_code.reindex(s.index), "her2_no_antiher2": 0.0,
                         "platform": "RNA-seq"}, index=s.index)
    clin["stratum"] = clin.arm
    notes = [f"BrighTNess: {x.shape[0]} symbols, {int(ok.sum())} mapped to Ensembl, {X.shape[0]} genes; "
             f"{len(clin)} patients"]
    return clin, feats, notes


def _pick(cols, pattern):
    hits = [c for c in cols if re.search(pattern, c, re.I)]
    return hits[0] if hits else None


def _posneg(v: pd.Series) -> pd.Series:
    t = v.astype(str).str.strip().str.lower()
    out = pd.Series(np.nan, index=v.index, dtype=object)
    out[t.str.match(r"^(pos|positive|p|1|yes|\+)")] = True
    out[t.str.match(r"^(neg|negative|n|0|no|-)")] = False
    return out


def curate_gse41998(mapper: GeneMapper, models: dict) -> tuple[pd.DataFrame, dict, list[str]]:
    d = RAW / "microarray" / "locked"
    d.mkdir(parents=True, exist_ok=True)
    path = d / "GSE41998_series_matrix.txt.gz"
    if not path.exists():
        import urllib.request
        urllib.request.urlretrieve(GSE41998_URL, path)
    meta, _ = _series_meta(path)
    cols = list(meta.columns)
    notes = ["GSE41998 characteristic fields and value sets:"]
    for c in cols:
        vc = meta[c].value_counts(dropna=False)
        notes.append(f"- `{c}`: " + (str(dict(vc)) if len(vc) <= 8 else f"{len(vc)} distinct values"))
    f_lab = _pick(cols, r"pcr|pathologic.*resp")
    f_er, f_pr = _pick(cols, r"^er\b|estrogen|^er[ _]"), _pick(cols, r"^pr\b|progesterone|^pr[ _]")
    f_her2, f_arm = _pick(cols, r"her2|erbb2"), _pick(cols, r"arm|treatment|regimen|randomi")
    f_time = _pick(cols, r"time ?point|visit|timing")
    notes.append(f"Chosen fields: label `{f_lab}`, ER `{f_er}`, PR `{f_pr}`, HER2 `{f_her2}`, arm `{f_arm}`, "
                 f"timepoint `{f_time}`")
    lab_raw = meta[f_lab].astype(str).str.strip().str.lower()
    label = pd.Series(np.nan, index=meta.index)
    label[lab_raw.str.match(r"^(pcr|yes|1|y|complete)")] = 0
    label[lab_raw.str.match(r"^(rd|no|n|residual|non)")] = 1   # "0" = not evaluable (amendment A1)
    er, pr, her2 = _posneg(meta[f_er]), (_posneg(meta[f_pr]) if f_pr else None), _posneg(meta[f_her2])
    hr = (er == True) | ((pr == True) if pr is not None else False)  # noqa: E712
    sub = np.select([her2 == True, (her2 == False) & er.notna() & ~hr, (her2 == False) & hr],  # noqa: E712
                    ["HER2+", "TNBC", "HR+/HER2-"], "unknown")
    arm = meta[f_arm].astype(str).str.lower().map(
        lambda v: "AC-ixabepilone" if "ixab" in v else ("AC-paclitaxel" if "paclit" in v or "taxol" in v else v))
    clin = pd.DataFrame({"cohort": "GSE41998", "label": label, "subtype": sub, "arm": arm,
                         "her2_no_antiher2": 0.0, "platform": "GPL571"},   # not recorded (amendment A3)
                        index=meta.index)
    reason = pd.Series("", index=meta.index)
    if f_time:
        pre = meta[f_time].astype(str).str.lower().str.contains(r"pre|baseline|before|screen")
        reason[~pre] = "WRONG_TIMEPOINT"
    reason[(reason == "") & clin.label.isna()] = "NO_OUTCOME"
    reason[(reason == "") & ~clin.arm.isin(["AC-paclitaxel", "AC-ixabepilone"])] = "NOT_RANDOMISED"  # A2
    reason[(reason == "") & (clin.subtype == "unknown")] = "NO_SUBTYPE"
    probes = read_matrix(path)
    dev = {g: read_matrix(RAW / "microarray" / f) for g, f in
           [("GSE25066", "GSE25066_series_matrix.txt.gz"), ("GSE20194", "p2/GSE20194_series_matrix.txt.gz")]}
    dups = dedupe({**dev, "GSE41998": probes}, ["GSE25066", "GSE20194", "GSE41998"])["GSE41998"]
    reason[reason.index.isin(dups) & (reason == "")] = "DUPLICATE"
    notes.append("Exclusions: " + str(reason[reason != ""].value_counts().to_dict()))
    clin = clin[reason == ""]
    clin["stratum"] = clin.subtype + "|" + clin.arm
    genes = to_genes(probes, "GPL571", mapper)[clin.index]
    feats = {k: m.compute_features(genes, "microarray_log2") for k, m in models.items()}
    notes.append(f"GSE41998: {len(clin)} patients included")
    return clin, feats, notes


def curate() -> None:
    LOCK.mkdir(parents=True, exist_ok=True)
    mapper = GeneMapper()
    models = {k: FrozenModel.load(FROZEN / f"{k}.json") for k in ("C1", "C2")}
    notes = []
    for name, fn in (("GSE164458", curate_brightness), ("GSE41998", curate_gse41998)):
        clin, feats, n = fn(mapper, models)
        notes += n
        clin.to_csv(LOCK / f"{name}_clinical.tsv", sep="\t")
        for k, F in feats.items():
            F.to_parquet(LOCK / f"{name}_features_{k}.parquet")
        counts = clin.groupby(["stratum"]).label.agg(n="size", residual_disease="sum")
        notes += [f"{name} strata (class counts only):", counts.to_markdown(), ""]
    (LOCK / "curation_notes.md").write_text("\n".join(notes) + "\n")
    print("\n".join(notes))


# ------------------------------------------------------------------ step 2: evaluation
def ws(d: pd.DataFrame, col: str) -> float:
    return auc_strat(d.label.to_numpy().astype(int), d[col].to_numpy(), (d.cohort + "|" + d.stratum).to_numpy())


def boot(d: pd.DataFrame, n: int):
    rng = np.random.default_rng(SEED)
    groups = [np.flatnonzero(m) for _, m in
              pd.get_dummies(d.cohort + "|" + d.stratum + "|" + d.label.astype(str)).items()]
    for _ in range(n):
        yield np.concatenate([rng.choice(g, len(g), replace=True) for g in groups])


def evaluate(n_boot: int, n_perm: int) -> None:
    models = {k: FrozenModel.load(FROZEN / f"{k}.json") for k in ("C1", "C2")}
    parts = []
    for name in ("GSE164458", "GSE41998"):
        clin = pd.read_csv(LOCK / f"{name}_clinical.tsv", sep="\t", index_col=0)
        d = clin.copy()
        for k, m in models.items():
            F = pd.read_parquet(LOCK / f"{name}_features_{k}.parquet").loc[clin.index]
            sc = m.score(F, clin.subtype, clin.platform.iloc[0], her2_no_antiher2=clin.her2_no_antiher2)
            d[f"lp_{k}"], d[f"p_{k}"] = sc.lp, sc.p_resistance
            if k == "C1":
                d["site_lo"], d["site_hi"], d["pct"] = sc.p_site_low, sc.p_site_high, sc.percentile_in_subtype
        parts.append(d)
    D = pd.concat(parts)
    D["label"] = D.label.astype(int)
    D.to_csv(CUR / "p2_locked_predictions.tsv", sep="\t")
    idx = list(boot(D.reset_index(drop=True), n_boot))
    Dr = D.reset_index(drop=True)

    # primary
    est = ws(Dr, "lp_C1")
    lo, hi = ci([ws(Dr.iloc[i], "lp_C1") for i in idx])
    rng = np.random.default_rng(SEED)
    perm = []
    for _ in range(n_perm):
        Dp = Dr.copy()
        Dp["label"] = Dp.groupby(["cohort", "stratum"]).label.transform(lambda v: rng.permutation(v.to_numpy()))
        perm.append(ws(Dp, "lp_C1"))
    p_perm = (1 + sum(v >= est for v in perm)) / (n_perm + 1)
    prim = {"auroc_ws_pooled": est, "ci_low": lo, "ci_high": hi, "p_perm": p_perm, "n": len(Dr),
            "success": bool(lo > 0.5)}
    print("LOCKED PRIMARY:", prim, flush=True)

    rows = []
    def add(label, sub):
        s = sub.reset_index(drop=True)
        b = list(boot(s, n_boot))
        r = {"set": label, "n": len(s), "residual_disease": int(s.label.sum())}
        for k in ("C1", "C2"):
            r[f"AUROC_{k}"] = ws(s, f"lp_{k}")
        r["C1_ci_low"], r["C1_ci_high"] = ci([ws(s.iloc[i], "lp_C1") for i in b])
        r["C2_minus_C1"] = r["AUROC_C2"] - r["AUROC_C1"]
        r["delta_ci_low"], r["delta_ci_high"] = ci([ws(s.iloc[i], "lp_C2") - ws(s.iloc[i], "lp_C1") for i in b])
        rows.append(r)
    b = D[D.cohort == "GSE164458"]
    for arm in ("C", "B", "A"):
        add(f"BrighTNess arm {arm}", b[b.arm == arm])
    add("BrighTNess all arms", b)
    g = D[D.cohort == "GSE41998"]
    add("GSE41998 all", g)
    for s_ in sorted(g.subtype.unique()):
        add(f"GSE41998 {s_}", g[g.subtype == s_])
    add("TNBC (both cohorts)", D[D.subtype == "TNBC"])
    add("Pooled (both cohorts)", D)
    T = pd.DataFrame(rows)
    T.to_csv(CUR / "p2_locked_results.tsv", sep="\t", index=False)

    cal = []
    for label, sub in [(f"BrighTNess arm {a}", b[b.arm == a]) for a in ("C", "B", "A")] + \
                      [("GSE41998 " + s_, g[g.subtype == s_]) for s_ in sorted(g.subtype.unique())] + \
                      [("GSE41998 all", g)]:
        y, p = sub.label.to_numpy(), sub.p_C1.to_numpy()
        i, sl = calibration(y, p)
        obs = y.mean()
        cal.append({"set": label, "n": len(sub), "observed_RD": obs, "mean_predicted": p.mean(),
                    "calib_intercept": i, "calib_slope": sl, "mean_site_low": sub.site_lo.mean(),
                    "mean_site_high": sub.site_hi.mean(),
                    "observed_inside_site_interval": bool(sub.site_lo.mean() <= obs <= sub.site_hi.mean())})
    Cal = pd.DataFrame(cal)
    Cal.to_csv(CUR / "p2_locked_calibration.tsv", sep="\t", index=False)
    S = []
    for (c, s_), e in D.groupby(["cohort", "stratum"]):
        S.append({"cohort": c, "stratum": s_, "n": len(e), "RD": int(e.label.sum()),
                  "AUROC_C1": auc(e.label.to_numpy(), e.lp_C1.to_numpy()),
                  "AUROC_C2": auc(e.label.to_numpy(), e.lp_C2.to_numpy()),
                  "median_percentile_RD": e.pct[e.label == 1].median(), "median_percentile_pCR": e.pct[e.label == 0].median()})
    S = pd.DataFrame(S)
    write_report(prim, T, Cal, S)


def write_report(prim, T, Cal, S) -> None:
    r3 = lambda d: d.round(3).to_markdown(index=False)  # noqa: E731
    notes = (LOCK / "curation_notes.md").read_text()
    v = "MET" if prim["success"] else "NOT MET"
    md = ["# P2.5 — locked test of the frozen Model A v1", "",
          "Protocol: `docs/P2_locked_test_protocol.md` (committed before the cohorts were opened). Run once; "
          "nothing refitted or recalibrated.", "",
          "## Primary result", "",
          f"**Success criterion {v}.** Pooled AUROC within strata of the frozen model (C1) over both locked "
          f"cohorts: **{prim['auroc_ws_pooled']:.3f}** [{prim['ci_low']:.3f}, {prim['ci_high']:.3f}] "
          f"(n = {prim['n']}; one-sided permutation p = {prim['p_perm']:.4f}). Development expectation: ≈ 0.68 "
          "overall, ≈ 0.61 within TNBC.", "",
          "## Discrimination by set (C1 = frozen model; C2 = + module hub scores, secondary)", "", r3(T), "",
          "## Calibration of the frozen probability (secondary)", "", r3(Cal), "",
          "## Per stratum, with the percentile output", "", r3(S), "",
          "## Curation record", "", notes]
    (ROOT / "docs" / "reports" / "P2_locked_test.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--curate", action="store_true")
    ap.add_argument("--evaluate", action="store_true")
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--n-perm", type=int, default=2000)
    a = ap.parse_args()
    if a.curate:
        curate()
    if a.evaluate:
        evaluate(a.n_boot, a.n_perm)


if __name__ == "__main__":
    main()
