"""P3: one-time v2 locked test (docs/P3_locked_test_protocol.md).

Step 1 (label-blind; prints class counts only):  python -m coexpr.phase3.locked_test --curate
Step 2 (the one-time evaluation):                python -m coexpr.phase3.locked_test --evaluate

Locked sets: GSE230881 (Prospective.Validation samples), GSE130786 (baseline biopsies, tumour channel),
GSE109710 (TRYPHAENA, NanoString; panel model only). Frozen models: Model A v2, v2 panel, K2 (clinical
factors) and Model A v1. Nothing is refitted or recalibrated.
"""
from __future__ import annotations

import argparse
import gzip
import io
import tarfile

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.benchmark import auc, calibration
from coexpr.phase2.cohorts import dedupe, read_matrix, to_genes
from coexpr.phase2.scorer import FrozenModel
from coexpr.phase3.cohorts import CUR, ROOT
from coexpr.phase3.decision import ci, fifths
from coexpr.phase3.develop import ws
from coexpr.phase3.scorer import FrozenModelV2, covariates
from coexpr.evaluate.microarray import _collapse

RAW = ROOT / "data/raw/p3/locked"
DEVRAW = ROOT / "data/raw/microarray"
LOCK = ROOT / "data/processed/phase3/locked"
FROZEN = ROOT / "frozen"
SEED = 2026
SUBMAP = {"ER+HER2-": "HR+/HER2-", "ER+/-HER2+": "HER2+", "ER-HER2-": "TNBC"}
CLIN = ["cT", "cN", "grade", "age"]


# ------------------------------------------------------------------ parsing
def series(path) -> pd.DataFrame:
    """One row per GSM: title, source/description and characteristics of both channels."""
    cols: dict[str, list[str]] = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            r = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            k = r[0][8:]
            if k.startswith("characteristics_ch"):
                ch = k[-3:]
                vals: dict[str, list[str]] = {}
                for j, v in enumerate(r[1:]):
                    if ": " in v:
                        a, b = v.split(": ", 1)
                        vals.setdefault(f"{ch}:{a}", [None] * (len(r) - 1))[j] = b
                for a, v in vals.items():
                    cols[a] = v
            elif k in ("geo_accession", "title", "source_name_ch1", "source_name_ch2", "description"):
                cols[k] = r[1:]
    return pd.DataFrame(cols).set_index("geo_accession")


def agilent_tumour(tar_path) -> pd.DataFrame:
    """Tumour channel (Cy5 = r) ProcessedSignal per non-control probe, log2, replicate probes averaged."""
    out = {}
    with tarfile.open(tar_path) as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            gsm = m.name.split("_")[0]
            lines = gzip.decompress(tf.extractfile(m).read()).decode().splitlines()
            start = next(i for i, l in enumerate(lines) if l.startswith("FEATURES"))
            d = pd.read_csv(io.StringIO("\n".join(lines[start:])), sep="\t",
                            usecols=["FEATURES", "ControlType", "ProbeName", "rProcessedSignal"])
            d = d[d.ControlType == 0]
            out[gsm] = np.log2(d.groupby("ProbeName").rProcessedSignal.mean().clip(lower=1))
    return pd.DataFrame(out)


def symbols_to_genes(x: pd.DataFrame, mapper: GeneMapper) -> pd.DataFrame:
    ids = pd.Series({s: mapper.map_symbol(s)[0] for s in x.index})
    out, _ = _collapse(x, ids.reindex(x.index))
    return out


# ------------------------------------------------------------------ step 1: curation
def curate() -> None:
    LOCK.mkdir(parents=True, exist_ok=True)
    mapper = GeneMapper()
    notes, clins = [], []

    # GSE230881: Prospective.Validation only
    m = series(RAW / "GSE230881_series_matrix.txt.gz")
    m = m[m.description.eq("Prospective.Validation")]
    sub = m["ch1:ihc.subtype"].map(SUBMAP).fillna("unknown")
    lab = m["ch1:therapeutic.effect"].map({"pCR (ypT0/N0)": 0, "Non-pCR": 1})
    tras = m["ch1:anti.her2.therapy"].eq("Trastuzumab")
    ct = pd.to_numeric(m["ch1:ct"], errors="coerce").where(lambda v: v >= 1)   # cT0 -> unknown
    c = pd.DataFrame({
        "cohort": "GSE230881", "platform": "GPL570", "label": lab, "subtype": sub, "arm": "wP-FEC",
        "anti_her2": np.where(sub == "HER2+", np.where(tras, "single", "none"), "na"),
        "taxane": True, "platinum": False, "primer": m.source_name_ch1.str.contains("Oligo").map({True: "oligo-dT", False: "random"}),
        "cT": ct, "cN": m["ch1:cn"].map({"Positive": 1.0, "Negative": 0.0}),
        "grade": pd.to_numeric(m["ch1:hg"], errors="coerce"),
        "age": m["ch1:age"].map({"less than or equal to 50": 4.5, "greater than 50": 6.0})}, index=m.index)
    probes = read_matrix(RAW / "GSE230881_series_matrix.txt.gz")[c.index]
    dev = ["GSE16446", "GSE32646", "GSE50948", "GSE66305", "GSE23988"]
    sets = {g: read_matrix(DEVRAW / "p2" / f"{g}_series_matrix.txt.gz") for g in dev}
    dups = dedupe({**sets, "GSE230881": probes}, dev + ["GSE230881"])["GSE230881"]
    c["reason"] = np.where(c.index.isin(dups), "DUPLICATE", np.where(c.subtype == "unknown", "NO_SUBTYPE",
                                                                       np.where(c.label.isna(), "NO_OUTCOME", "")))
    notes.append(f"GSE230881: {len(m)} Prospective.Validation samples; duplicates of GPL570 development "
                 f"samples (rank r > 0.99): {len(dups)}")
    to_genes(probes, "GPL570", mapper).to_parquet(LOCK / "GSE230881_expr.parquet")
    clins.append(c)

    # GSE130786: baseline biopsies, tumour channel
    m = series(RAW / "GSE130786_series_matrix.txt.gz")
    resp = m["ch2:drug response"]
    vals = sorted(resp.dropna().unique())
    notes.append(f"GSE130786 response values: {vals}")
    lab = resp.map({"PCR": 0, "RD": 1})
    arm = m["ch2:treatment group"]
    c = pd.DataFrame({
        "cohort": "GSE130786", "platform": "GPL6480", "label": lab, "subtype": "HER2+", "arm": arm,
        "anti_her2": arm.map({"TCH": "single", "TCTy": "single", "TCHTy": "dual"}),
        "taxane": True, "platinum": True, "primer": "", "cT": np.nan, "cN": np.nan, "grade": np.nan, "age": np.nan,
        "reason": np.where(m["ch2:sample type"].eq("Breast tumor baseline"), "", "WRONG_TIMEPOINT")}, index=m.index)
    c.loc[(c.reason == "") & c.label.isna(), "reason"] = "NO_OUTCOME"
    X = agilent_tumour(RAW / "GSE130786_RAW.tar")
    to_genes(X, "GPL6480", mapper)[c.index].to_parquet(LOCK / "GSE130786_expr.parquet")
    notes.append(f"GSE130786: {X.shape[1]} arrays, {X.shape[0]} non-control probes (tumour channel rProcessedSignal); "
                 "no development cohort on GPL6480, so no duplicate check applies")
    clins.append(c)

    # GSE109710: TRYPHAENA NanoString (panel model)
    m = series(RAW / "GSE109710_series_matrix.txt.gz")
    x = pd.read_csv(RAW / "GSE109710_raw_data.txt.gz", sep="\t", index_col=0)
    t2g = dict(zip(m.title, m.index))
    x = x.rename(columns=t2g)
    pcr = m["ch1:pcr"]
    notes.append(f"GSE109710 pcr values: {sorted(pcr.dropna().unique())}; arm not annotated → one stratum")
    lab = pcr.map({"1": 0, "0": 1})   # pcr = 1 means pathologic complete response
    c = pd.DataFrame({"cohort": "GSE109710", "platform": "NanoString", "label": lab, "subtype": "HER2+", "arm": "all",
                      "anti_her2": "dual", "taxane": True, "platinum": False, "primer": "",
                      "cT": np.nan, "cN": np.nan, "grade": np.nan, "age": np.nan,
                      "reason": np.where(lab.isna(), "NO_OUTCOME", "")}, index=m.index)
    c.loc[~c.index.isin(x.columns) & (c.reason == ""), "reason"] = "NO_EXPRESSION"
    G = symbols_to_genes(np.log2(x[c.index[c.index.isin(x.columns)]].clip(lower=0) + 1), mapper)
    G.to_parquet(LOCK / "GSE109710_expr.parquet")
    notes.append(f"GSE109710: {x.shape[0]} panel genes, {G.shape[0]} mapped to Ensembl")
    clins.append(c)

    C = pd.concat(clins)
    C.index.name = "sample"
    C["include"] = C.reason.eq("")
    C["stratum"] = C.cohort + "|" + C.subtype + "|" + C.arm
    C.to_csv(LOCK / "clinical.tsv", sep="\t")
    notes.append("Exclusions: " + str(C[~C.include].groupby(["cohort", "reason"]).size().to_dict()))
    counts = C[C.include].groupby("stratum").label.agg(n="size", residual_disease="sum").astype(int)
    notes += ["", "Strata (class counts only):", "", counts.to_markdown(), ""]
    (LOCK / "curation_notes.md").write_text("\n".join(notes) + "\n")
    print("\n".join(notes))


# ------------------------------------------------------------------ step 2: evaluation
def score_all(C: pd.DataFrame) -> pd.DataFrame:
    v2 = FrozenModelV2.load(FROZEN / "model_A_v2/A_v2.json")
    pan = FrozenModelV2.load(FROZEN / "model_A_v2/A_v2_panel.json")
    k2 = FrozenModelV2.load(FROZEN / "model_A_v2/K2.json")
    v1 = FrozenModel.load(FROZEN / "model_A_v1/C1.json")
    out = []
    for coh, d in C.groupby("cohort"):
        X = pd.read_parquet(LOCK / f"{coh}_expr.parquet")[d.index]
        r = pd.DataFrame(index=d.index)
        cov = {i: covariates(s, taxane=bool(t), platinum=bool(p), anti_her2=a if a in ("single", "dual", "tdm1") else "none")
               for i, s, t, p, a in zip(d.index, d.subtype, d.taxane, d.platinum, d.anti_her2)}
        if coh == "GSE109710":
            F = pan.compute_features(X, "microarray_log2")
            sc = [pan.score(F.loc[i], d.subtype[i], "NanoString", cov[i]) for i in d.index]
            r["v2_panel"] = [s["core"] for s in sc]
        else:
            F = v2.compute_features(X, "microarray_log2")
            sc = [v2.score(F.loc[i], d.subtype[i], d.platform[i], cov[i]) for i in d.index]
            r["v2"] = [s["core"] for s in sc]
            r["p_v2"] = [s["p_resistance"] for s in sc]
            r["site_lo"] = [s["p_site_low"] for s in sc]
            r["site_hi"] = [s["p_site_high"] for s in sc]
            r["pct_v2"] = [s["percentile_in_subtype"] for s in sc]
            F1 = v1.compute_features(X, "microarray_log2")
            s1 = v1.score(F1, d.subtype, d.platform.iloc[0],
                          no_taxane=(~d.taxane.astype(bool)).astype(float),
                          her2_no_antiher2=((d.subtype == "HER2+") & (d.anti_her2 == "none")).astype(float))
            r["v1"] = s1.lp.to_numpy()
            if d[CLIN].notna().any().all():
                K = d[CLIN].astype(float)
                cent = k2.spec["subtype_centres"]
                r["K2"] = [k2.score(K.loc[i].fillna(pd.Series(cent[d.subtype[i]])), d.subtype[i], "clinical", cov[i])["core"]
                           for i in d.index]
        out.append(r)
    return C.join(pd.concat(out))


def boots(d: pd.DataFrame, n: int, seed: int = SEED):
    rng = np.random.default_rng(seed)
    g = [np.flatnonzero(m) for _, m in pd.get_dummies(d.stratum + "|" + d.label.astype(str)).items()]
    return [np.concatenate([rng.choice(x, len(x)) for x in g]) for _ in range(n)]


def auroc_row(name, d, cols, n_boot):
    d = d.reset_index(drop=True)
    b = boots(d, n_boot)
    y, s = d.label.to_numpy(), d.stratum.to_numpy()
    r = {"set": name, "n": len(d), "residual_disease": int(y.sum())}
    for c in cols:
        p = d[c].to_numpy()
        r[f"AUROC {c}"] = ws(y, p, s)
        r[f"{c} lo"], r[f"{c} hi"] = ci([ws(y[i], p[i], s[i]) for i in b])
    return r


def perm_p(d, col, n_perm):
    rng = np.random.default_rng(SEED)
    y, p, s = d.label.to_numpy(), d[col].to_numpy(), d.stratum.to_numpy()
    est = ws(y, p, s)
    grp = [np.flatnonzero(s == v) for v in np.unique(s)]
    hits = 0
    for _ in range(n_perm):
        yp = y.copy()
        for g in grp:
            yp[g] = rng.permutation(y[g])
        hits += ws(yp, p, s) >= est
    return est, (1 + hits) / (n_perm + 1)


def top_fifth(d, col, n_boot, q=4, outcome="residual disease"):
    d = d.reset_index(drop=True)
    qq = fifths(d, col).to_numpy()
    y = d.label.to_numpy()
    val = y if outcome == "residual disease" else 1 - y
    est, avg = val[qq == q].mean(), val.mean()
    bs = np.array([[val[b][qq[b] == q].mean(), val[b].mean()] for b in boots(d, n_boot, seed=5)])
    lo, hi = ci(bs[:, 0])
    dlo, dhi = ci(bs[:, 0] - bs[:, 1])
    return {"model": col, "group": "highest 20%" if q == 4 else "lowest 20%", "outcome": outcome, "n": len(d),
            "n_group": int((qq == q).sum()), "rate": est, "ci_low": lo, "ci_high": hi, "average": avg,
            "difference": est - avg, "diff_lo": dlo, "diff_hi": dhi}


def evaluate(n_boot: int, n_perm: int) -> None:
    C = pd.read_csv(LOCK / "clinical.tsv", sep="\t", index_col=0)
    C = C[C.include].copy()
    C["label"] = C.label.astype(int)
    D = score_all(C)
    D.to_csv(CUR / "p3_locked_predictions.tsv", sep="\t")

    # primary: HER2+ anti-HER2-treated, GSE230881 + GSE130786
    P = D[(D.subtype == "HER2+") & D.anti_her2.isin(["single", "dual", "tdm1"]) & D.cohort.isin(["GSE230881", "GSE130786"])]
    est, p = perm_p(P, "v2", n_perm)
    a = auroc_row("Primary: HER2+ anti-HER2 (GSE230881 + GSE130786)", P, ["v2", "v1"], n_boot)
    tf = top_fifth(P, "v2", n_boot)
    ok1, ok2 = p < 0.05 and est > 0.5, tf["diff_lo"] > 0
    prim = {"auroc": est, "lo": a["v2 lo"], "hi": a["v2 hi"], "p_perm": p, "n": len(P), "rd": int(P.label.sum()),
            "top_rate": tf["rate"], "top_lo": tf["ci_low"], "top_hi": tf["ci_high"], "avg": tf["average"],
            "diff": tf["difference"], "diff_lo": tf["diff_lo"], "diff_hi": tf["diff_hi"], "n_top": tf["n_group"],
            "c1": ok1, "c2": ok2, "success": ok1 and ok2}
    print("PRIMARY", prim, flush=True)

    # secondary
    G = D[D.cohort == "GSE230881"]
    rows = [a,
            auroc_row("GSE130786 (HER2+, all arms)", D[D.cohort == "GSE130786"], ["v2", "v1"], n_boot),
            auroc_row("GSE230881 HER2+ trastuzumab", G[(G.subtype == "HER2+") & (G.anti_her2 == "single")], ["v2", "v1"], n_boot),
            auroc_row("GSE230881 all subtypes", G, ["v2", "v1", "K2"], n_boot)]
    for s in ["HER2+", "HR+/HER2-", "TNBC"]:
        rows.append(auroc_row(f"GSE230881 {s}", G[G.subtype == s], ["v2", "v1", "K2"], n_boot))
    T = pd.DataFrame(rows)

    def diff(name, d, a_, b_):
        d = d.reset_index(drop=True)
        y, s = d.label.to_numpy(), d.stratum.to_numpy()
        pa, pb = d[a_].to_numpy(), d[b_].to_numpy()
        lo, hi = ci([ws(y[i], pb[i], s[i]) - ws(y[i], pa[i], s[i]) for i in boots(d, n_boot)])
        return {"comparison": f"{b_} − {a_}", "set": name, "n": len(d), "estimate": ws(y, pb, s) - ws(y, pa, s),
                "ci_low": lo, "ci_high": hi}
    Dd = pd.DataFrame([diff("Primary set", P, "v1", "v2"), diff("GSE230881 all subtypes", G, "v1", "v2"),
                       diff("GSE230881 all subtypes", G, "K2", "v2"),
                       diff("GSE230881 HER2+", G[G.subtype == "HER2+"], "K2", "v2")])

    TF = [dict(set="Primary set", **top_fifth(P, "v2", n_boot)), dict(set="Primary set", **top_fifth(P, "v1", n_boot)),
          dict(set="Primary set", **top_fifth(P, "v2", n_boot, 0, "pCR"))]
    for s in ["HER2+", "TNBC"]:
        g = G[G.subtype == s]
        for col in ["v2", "K2"]:
            TF.append(dict(set=f"GSE230881 {s}", **top_fifth(g, col, n_boot)))
            TF.append(dict(set=f"GSE230881 {s}", **top_fifth(g, col, n_boot, 0, "pCR")))
    Tr = D[D.cohort == "GSE109710"]
    pan_est, pan_p = perm_p(Tr, "v2_panel", n_perm)
    pan = auroc_row("TRYPHAENA (panel model)", Tr, ["v2_panel"], n_boot)
    pan["p_perm"] = pan_p
    TF.append(dict(set="TRYPHAENA (panel model)", **top_fifth(Tr, "v2_panel", n_boot)))
    TF = pd.DataFrame(TF)

    cal = []
    for name, d in [("GSE230881 all", G), ("GSE230881 HER2+", G[G.subtype == "HER2+"]),
                    ("GSE230881 HR+/HER2-", G[G.subtype == "HR+/HER2-"]), ("GSE230881 TNBC", G[G.subtype == "TNBC"]),
                    ("GSE130786", D[D.cohort == "GSE130786"])]:
        y, pr = d.label.to_numpy(), d.p_v2.to_numpy()
        i, sl = calibration(y, pr)
        cal.append({"set": name, "n": len(d), "observed_RD": y.mean(), "mean_predicted": pr.mean(), "calib_intercept": i,
                    "calib_slope": sl, "mean_site_low": d.site_lo.mean(), "mean_site_high": d.site_hi.mean(),
                    "observed_inside_site_interval": bool(d.site_lo.mean() <= y.mean() <= d.site_hi.mean())})
    Cal = pd.DataFrame(cal)
    app = []
    for name, d in [("Primary set", P), ("GSE230881 TNBC", G[G.subtype == "TNBC"])]:
        lo, hi = d.pct_v2 <= 0.2, d.pct_v2 >= 0.8
        app.append({"set": name, "n": len(d), "n ≤ 20th pct": int(lo.sum()), "pCR rate ≤ 20th": (1 - d.label[lo]).mean(),
                    "n ≥ 80th pct": int(hi.sum()), "RD rate ≥ 80th": d.label[hi].mean(), "average RD": d.label.mean()})
    App = pd.DataFrame(app)
    S = pd.DataFrame([{"stratum": s, "n": len(e), "RD": int(e.label.sum()),
                       **{f"AUROC {c}": auc(e.label.to_numpy(), e[c].to_numpy()) for c in ["v2", "v1", "v2_panel"]
                          if c in e and e[c].notna().all() and 0 < e.label.mean() < 1}}
                      for s, e in D.groupby("stratum")])
    for name, t in [("results", T), ("comparisons", Dd), ("target", TF), ("calibration", Cal), ("strata", S)]:
        t.to_csv(CUR / f"p3_locked_{name}.tsv", sep="\t", index=False)
    write_report(prim, T, Dd, TF, pan, Cal, App, S)


def write_report(prim, T, Dd, TF, pan, Cal, App, S) -> None:
    r3 = lambda d: d.round(3).to_markdown(index=False)  # noqa: E731
    v = "MET" if prim["success"] else "NOT MET"
    md = ["# P3 — v2 locked test (run once)", "",
          "Protocol: `docs/P3_locked_test_protocol.md`, committed before any locked file was downloaded. Frozen "
          "models: `frozen/model_A_v2/` (A_v2, A_v2_panel, K2) and `frozen/model_A_v1/C1.json`. Nothing refitted, "
          "recalibrated or re-chosen.", "",
          "## Primary result (the target decision)", "",
          f"**Success criterion {v}.** HER2+ patients treated with anti-HER2 therapy in GSE230881 and GSE130786 "
          f"(n = {prim['n']}, {prim['rd']} with residual disease):", "",
          f"1. AUROC within strata of Model A v2 = **{prim['auroc']:.3f}** [{prim['lo']:.3f}, {prim['hi']:.3f}], "
          f"one-sided permutation p = {prim['p_perm']:.4f} → {'met' if prim['c1'] else 'not met'}.",
          f"2. Residual-disease rate in the top fifth = **{prim['top_rate']:.0%}** [{prim['top_lo']:.0%}, "
          f"{prim['top_hi']:.0%}] (n = {prim['n_top']}) vs {prim['avg']:.0%} on average; difference "
          f"{prim['diff']:+.0%} [{prim['diff_lo']:+.0%}, {prim['diff_hi']:+.0%}] → {'met' if prim['c2'] else 'not met'}.", "",
          "Development expectation (leave-one-cohort-out): HER2+ AUROC 0.66; top fifth 77% vs 54%.", "",
          "## Discrimination (AUROC within strata, bootstrap 95% CI)", "", r3(T), "",
          "## Paired differences", "", r3(Dd), "",
          "## Panel model on TRYPHAENA (NanoString)", "",
          f"AUROC {pan['AUROC v2_panel']:.3f} [{pan['v2_panel lo']:.3f}, {pan['v2_panel hi']:.3f}], n = {pan['n']} "
          f"({pan['residual_disease']} residual disease), one-sided permutation p = {pan['p_perm']:.4f}.", "",
          "## Top and bottom fifths (fifths within stratum)", "", r3(TF), "",
          "## What the app shows (fixed percentile cut-offs from the training patients)", "", r3(App), "",
          "## Calibration of the v2 probability", "", r3(Cal), "",
          "## Per stratum", "", r3(S), "",
          "## Curation record", "", (LOCK / "curation_notes.md").read_text()]
    (ROOT / "docs/reports/P3_locked_test.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:16]))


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
