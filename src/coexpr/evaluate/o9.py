"""O9: Venn-Abers intervals, abstention gate, degradation simulation (docs/O9_uncertainty_protocol.md).

Usage:
    python -m coexpr.evaluate.o9 [--n-boot 2000] [--reps 3] [--jobs 3]
"""
from __future__ import annotations

import argparse
import warnings
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.special import logit

from coexpr.evaluate.benchmark import SEED, auc_strat, boot_indices, calibration, ci
from coexpr.features.extract import representation, transform
from coexpr.models import train as T
from coexpr.models.uncertainty import NO_CAL, build, clip
from coexpr.preprocess.representation import load_lengths

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
ART = ROOT / "data" / "processed" / "models" / "o9"
COUNTS = ROOT / "data" / "processed" / "counts_ensembl"
RUNGS = ("R1", "R2")
FFPE = {"GSE240671", "GSE280902", "GSE163882"}

DEPTHS = [10e6, 5e6, 2e6, 1e6, 5e5, 2.5e5, 1e5]
LAMBDAS = [0.25, 0.5, 1.0]
DROPOUTS = [0.05, 0.10, 0.20, 0.40]
SCENARIOS = ([("depth", d) for d in DEPTHS] + [("length", l) for l in LAMBDAS] +
             [("dropout", f) for f in DROPOUTS] + [("ffpe_like", 0)])


# ------------------------------------------------------------------ degradation
def degrade(C: np.ndarray, kind: str, level: float, depth: np.ndarray, plen: np.ndarray, rng) -> tuple[np.ndarray, np.ndarray]:
    """C: universe genes x samples integer counts. Returns degraded counts and an applicability mask."""
    ok = np.ones(C.shape[1], bool)
    if kind == "depth":
        ok = depth > level
        D = C.copy()
        D[:, ok] = rng.binomial(C[:, ok], level / depth[ok])
        return D, ok
    if kind == "length":
        return rng.binomial(C, plen(level)[:, None]), ok
    if kind == "dropout":
        D = C.copy()
        k = int(round(level * C.shape[0]))
        for j in range(C.shape[1]):
            D[rng.choice(C.shape[0], k, replace=False), j] = 0
        return D, ok
    # ffpe_like: fragmentation (lambda 0.5) -> 2M counts -> 10% gene dropout
    D = rng.binomial(C, plen(0.5)[:, None])
    d = D.sum(axis=0)
    thin = d > 2e6
    D[:, thin] = rng.binomial(D[:, thin], 2e6 / d[thin])
    D, _ = degrade(D, "dropout", 0.10, d, plen, rng)
    return D, ok


def degradation_fold(fd: T.FoldData, bundles: dict, universe: list[str], reps: int) -> pd.DataFrame:
    held = fd.smp[fd.smp.set == "held_out"]
    gse = held.gse.iloc[0]
    x = pd.read_parquet(COUNTS / f"{gse}.parquet")[held.gsm.tolist()].reindex(universe).fillna(0.0)
    C = np.round(x.to_numpy()).astype(np.int64)      # GSE341672 expected counts are rounded
    depth = C.sum(axis=0).astype(float)
    L = load_lengths().reindex(universe).to_numpy(float)
    Lmed = np.median(L)
    plen = lambda lam: np.minimum(1.0, (Lmed / L) ** lam)
    sub = held.subtype.to_numpy()

    def run(Cmat, tag):
        R, _ = representation(pd.DataFrame(Cmat, index=universe, columns=held.gsm), universe, "counts")
        F, _ = transform(fd.defn, R)
        return {r: bundles[r].score(F, sub).assign(**tag) for r in RUNGS}

    base = run(C, {"kind": "none", "level": 0, "rep": 0})
    rows = [pd.concat([b.assign(rung=r) for r, b in base.items()])]
    rng = np.random.default_rng(SEED + T.STUDIES.index(gse))
    for kind, level in SCENARIOS:
        for rep in range(reps):
            D, ok = degrade(C, kind, level, depth, plen, rng)
            res = run(D, {"kind": kind, "level": level, "rep": rep})
            for r, b in res.items():
                b = b.assign(rung=r, applicable=ok,
                             dp=np.abs(b.p_va - base[r].p_va).to_numpy(),
                             dlogit=np.abs(logit(clip(b.p_raw)) - logit(clip(base[r].p_raw))).to_numpy())
                rows.append(b)
    out = pd.concat(rows)
    out.index.name = "gsm"
    return out.reset_index().assign(fold=fd.fold, gse=gse)


# ------------------------------------------------------------------ evaluation helpers
def calib_row(y, p) -> dict:
    i, s = calibration(y, p)
    return {"brier": float(np.mean((p - y) ** 2)),
            "logloss": float(-np.mean(y * np.log(clip(p)) + (1 - y) * np.log(1 - clip(p)))),
            "calib_intercept": i, "calib_slope": s}


def risk_coverage(d: pd.DataFrame, order_col: str, ascending: bool) -> pd.DataFrame:
    """Withhold the most extreme samples by order_col first (ascending=True: smallest withheld first)."""
    rows = []
    srt = d.sort_values(order_col, ascending=ascending, kind="mergesort")
    for cov in np.arange(1.0, 0.499, -0.05):
        k = int(round((1 - cov) * len(d)))
        a = srt.iloc[k:]
        c = ~a.gse.isin(NO_CAL)
        rows.append({"order": order_col, "coverage": round(cov, 2), "n": len(a),
                     "auroc_ws": auc_strat(a.label.to_numpy().astype(int), a.p_va.to_numpy(),
                                           (a.gse + "|" + a.subtype).to_numpy()),
                     "brier_excl_GSE280902": float(np.mean((a.p_va[c] - a.label[c]) ** 2))})
    return pd.DataFrame(rows)


def ws(d: pd.DataFrame, col: str = "p_va") -> float:
    return auc_strat(d.label.to_numpy().astype(int), d[col].to_numpy(), (d.gse + "|" + d.subtype).to_numpy())


# ------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--evaluate-only", action="store_true", help="reuse saved predictions")
    a = ap.parse_args()
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    smp_all = pd.read_csv(CUR / "samples_A.tsv", sep="\t").set_index("gsm")
    if a.evaluate_only:
        evaluate(pd.read_csv(CUR / "o9_predictions.tsv", sep="\t"),
                 pd.read_csv(CUR / "o9_fold_parameters.tsv", sep="\t"),
                 pd.read_parquet(ART / "degradation_predictions.parquet"), a, smp_all)
        return
    labels = smp_all.label
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    folds = {f: T.load_fold(f, labels) for f in [f"lodo_{s}" for s in T.STUDIES] + ["all"]}
    ART.mkdir(parents=True, exist_ok=True)

    # 1-2. bundles and scores (LODO held-out + quarantined of the held-out study; all fold -> GSE163882)
    bundles, preds, taus, gates = {}, [], [], []
    for rung in RUNGS:
        for fold, fd in folds.items():
            b = build(fd, labels, rung)
            bundles[(fold, rung)] = b
            s = fd.smp
            if fold == "all":
                te = s[s.set == "scaling_ablation"]
                joblib.dump(b, ART / f"bundle_{rung}.joblib")
            else:
                g = fold.removeprefix("lodo_")
                te = s[(s.set == "held_out") | ((s.set == "quarantine") & (s.gse == g))]
            sc = b.score(fd.F.loc[te.gsm], te.subtype.to_numpy())
            preds.append(sc.assign(fold=fold, rung=rung, gse=te.gse.to_numpy(), subtype=te.subtype.to_numpy(),
                                   set=te.set.to_numpy(), label=labels.loc[te.gsm].to_numpy()))
            taus.append(b.tau_table.assign(tau=b.tau))
            gates.append({"fold": fold, "rung": rung, "tau": b.tau, "ood_threshold": b.gate.ood_thr,
                          "coh_threshold": b.gate.coh_thr, "ood_ref_skipped": b.gate.n_ref_skipped,
                          "calibration_n": len(b.cal_y), "C": b.fit.hp["C"], "l1_ratio": b.fit.hp["l1_ratio"]})
            print(fold, rung, "tau", round(b.tau, 3), flush=True)
    P = pd.concat(preds)
    P.index.name = "gsm"
    P = P.reset_index()
    P.to_csv(CUR / "o9_predictions.tsv", sep="\t", index=False)
    G = pd.DataFrame(gates)
    G.to_csv(CUR / "o9_fold_parameters.tsv", sep="\t", index=False)
    pd.concat(taus).to_csv(CUR / "o9_site_intercepts.tsv", sep="\t", index=False)

    # 3. degradation
    # call through the importable module so loky workers can unpickle the function
    from coexpr.evaluate import o9 as mod
    tasks = [delayed(mod.degradation_fold)(folds[f"lodo_{s}"], {r: bundles[(f"lodo_{s}", r)] for r in RUNGS},
                                       universe, a.reps) for s in T.STUDIES]
    Dg = pd.concat(Parallel(n_jobs=a.jobs)(tasks))
    Dg.to_parquet(ART / "degradation_predictions.parquet")
    print("degradation done", flush=True)

    evaluate(P, G, Dg, a, smp_all)


def evaluate(P: pd.DataFrame, G: pd.DataFrame, Dg: pd.DataFrame, a, smp_all: pd.DataFrame) -> None:
    out = {}
    Dg = Dg.drop(columns=[c for c in ("label", "subtype") if c in Dg.columns]) \
           .join(smp_all[["label", "subtype"]], on="gsm")
    held = P[(P.set == "held_out")]
    # calibration: pooled with bootstrap CIs (excl. GSE280902)
    rows = []
    for rung in RUNGS:
        d = held[(held.rung == rung) & ~held.gse.isin(NO_CAL)].reset_index(drop=True)
        y = d.label.to_numpy().astype(int)
        idx = list(boot_indices(d, a.n_boot))
        for col in ("p_raw", "p_va"):
            est = calib_row(y, d[col].to_numpy())
            bs = [calib_row(y[i], d[col].to_numpy()[i]) for i in idx]
            for k, v in est.items():
                lo, hi = ci([b[k] for b in bs])
                rows.append({"rung": rung, "probability": col, "metric": k, "estimate": v, "ci_low": lo, "ci_high": hi})
        dd = held[held.rung == rung]
        for col in ("p_raw", "p_va"):
            rows.append({"rung": rung, "probability": col, "metric": "auroc_ws (all held-out)",
                         "estimate": ws(dd, col), "ci_low": np.nan, "ci_high": np.nan})
    out["calib"] = pd.DataFrame(rows)

    # per study (held-out + GSE163882)
    rows = []
    ev = P[P.set.isin(["held_out", "scaling_ablation"])]
    for (rung, gse), d in ev.groupby(["rung", "gse"]):
        y = d.label.to_numpy().astype(int)
        r = {"rung": rung, "study": gse, "n": len(d), "observed_RD_rate": y.mean(),
             "mean_p_raw": d.p_raw.mean(), "mean_p_va": d.p_va.mean(), "mean_p0": d.p0.mean(),
             "mean_p1": d.p1.mean(), "mean_site_lo": d.site_lo.mean(), "mean_site_hi": d.site_hi.mean(),
             "width_va_median": (d.p1 - d.p0).median(), "width_va_p90": (d.p1 - d.p0).quantile(0.9),
             "width_site_median": (d.site_hi - d.site_lo).median(),
             "auroc_raw": ws(d, "p_raw"), "auroc_va": ws(d, "p_va")}
        r["covered_va"] = r["mean_p0"] <= r["observed_RD_rate"] <= r["mean_p1"]
        r["covered_site"] = r["mean_site_lo"] <= r["observed_RD_rate"] <= r["mean_site_hi"]
        if gse not in NO_CAL:
            for col, tag in (("p_raw", "raw"), ("p_va", "va")):
                c = calib_row(y, d[col].to_numpy())
                r.update({f"{k}_{tag}": v for k, v in c.items()})
        rows.append(r)
    out["study"] = pd.DataFrame(rows)

    # withheld fractions
    P2 = P.assign(group=np.where(P.set == "quarantine", "quarantined (QC fail)",
                                 np.where(P.set == "scaling_ablation", "GSE163882 (external)", "held-out: " + P.gse)),
                  preservation=np.where(P.gse.isin(FFPE), "FFPE", "fresh-frozen"))
    agg = dict(n=("withheld", "size"), withheld_ood=("withheld_ood", "mean"), withheld_coh=("withheld_coh", "mean"),
               withheld=("withheld", "mean"), median_ood_d2=("ood_d2", "median"), median_coherence=("coherence", "median"))
    W = P2.groupby(["rung", "group"]).agg(**agg).reset_index()
    inc = P2[P2.set.isin(["held_out", "scaling_ablation"])]
    W2 = inc.assign(width=inc.p1 - inc.p0).groupby(["rung", "preservation"]) \
            .agg(**agg, median_width=("width", "median")).reset_index()
    W3 = held.groupby("rung").agg(**agg).reset_index().assign(group="all included held-out")
    out["withheld"] = pd.concat([W, W3])
    out["preservation"] = W2

    # risk-coverage and accepted vs all
    rc, acc = [], []
    for rung in RUNGS:
        d = held[held.rung == rung].assign(width=lambda x: x.p1 - x.p0)
        rc += [risk_coverage(d, "ood_d2", False).assign(rung=rung),
               risk_coverage(d, "coherence", True).assign(rung=rung),
               risk_coverage(d, "width", False).assign(rung=rung)]
        dd = d.reset_index(drop=True)
        acc_m = ~dd.withheld.to_numpy()
        full, accd = ws(dd), ws(dd[acc_m])
        bs = []
        for i in boot_indices(dd, a.n_boot):
            b = dd.iloc[i]
            bs.append(ws(b[~b.withheld]) - ws(b))
        lo, hi = ci(bs)
        acc.append({"rung": rung, "n_all": len(dd), "n_accepted": int(acc_m.sum()), "auroc_ws_all": full,
                    "auroc_ws_accepted": accd, "difference": accd - full, "ci_low": lo, "ci_high": hi})
    out["riskcov"] = pd.concat(rc)
    out["accepted"] = pd.DataFrame(acc)

    # degradation summary
    D = Dg[Dg.kind != "none"]
    base = Dg[Dg.kind == "none"]
    rows = []
    for (rung, kind, level), d in D.groupby(["rung", "kind", "level"]):
        d = d[d.applicable]
        b = base[base.rung == rung].set_index("gsm")
        aucs = [ws(e) for _, e in d.groupby("rep")]
        bb = b.loc[d.gsm.unique()].reset_index()
        rows.append({"rung": rung, "kind": kind, "level": level, "n_samples": d.gsm.nunique(),
                     "dp_median": d.dp.median(), "dp_p90": d.dp.quantile(0.9),
                     "dlogit_median": d.dlogit.median(), "dlogit_p90": d.dlogit.quantile(0.9),
                     "auroc_ws": float(np.mean(aucs)), "auroc_ws_undegraded_same_samples": ws(bb),
                     # post hoc (added after the first results): raw-probability AUROC, free of isotonic ties
                     "auroc_ws_raw": float(np.mean([ws(e, "p_raw") for _, e in d.groupby("rep")])),
                     "auroc_ws_raw_undegraded": ws(bb, "p_raw"),
                     "withheld_ood": d.withheld_ood.mean(), "withheld_coh": d.withheld_coh.mean(),
                     "withheld": d.withheld.mean(),
                     "dp_median_withheld": d.dp[d.withheld].median(), "dp_median_accepted": d.dp[~d.withheld].median()})
    S = pd.DataFrame(rows)
    order = {k: i for i, k in enumerate(["depth", "length", "dropout", "ffpe_like"])}
    S = S.assign(_o=S.kind.map(order), _l=np.where(S.kind == "depth", -S.level, S.level)) \
         .sort_values(["rung", "_o", "_l"]).drop(columns=["_o", "_l"])
    out["degradation"] = S
    bw = base.groupby("rung").agg(withheld=("withheld", "mean"), withheld_ood=("withheld_ood", "mean"),
                                  withheld_coh=("withheld_coh", "mean")).reset_index()
    out["degradation_base"] = bw

    # derived depth rule
    floor = {}
    for rung in RUNGS:
        dd = S[(S.rung == rung) & (S.kind == "depth")].sort_values("level", ascending=False)
        ok = None
        for _, r in dd.iterrows():
            if r.dp_p90 <= 0.05:
                ok = r.level
            else:
                break
        floor[rung] = ok
    out["depth_rule"] = floor

    # targets
    C = out["calib"]
    T_rows = []
    for rung in RUNGS:
        g = lambda m: C[(C.rung == rung) & (C.probability == "p_va") & (C.metric == m)].iloc[0]
        sl, ic = g("calib_slope"), g("calib_intercept")
        t1 = (sl.ci_low <= 1 <= sl.ci_high) and (ic.ci_low <= 0 <= ic.ci_high)
        st = out["study"]
        cov = st[(st.rung == rung) & st.study.isin(["GSE192341", "GSE240671", "GSE341672", "GSE163882"])]
        t2 = int(cov.covered_site.sum()) >= 3
        w = out["withheld"]
        w_inc = float(w[(w.rung == rung) & (w.group == "all included held-out")].withheld.iloc[0])
        w_q = float(w[(w.rung == rung) & (w.group == "quarantined (QC fail)")].withheld.iloc[0])
        t3 = (w_inc <= 0.15) and (w_q > w_inc)
        f = D[(D.rung == rung) & (D.kind == "ffpe_like")]
        hi = f.dp > f.dp.quantile(0.9)
        t4 = f.withheld[hi].mean() > f.withheld[~hi].mean()
        T_rows += [
            {"rung": rung, "target": "T1 Venn–Abers calibration (pooled)", "pass": t1,
             "detail": f"slope {sl.estimate:.2f} [{sl.ci_low:.2f}, {sl.ci_high:.2f}]; intercept "
                       f"{ic.estimate:.2f} [{ic.ci_low:.2f}, {ic.ci_high:.2f}]"},
            {"rung": rung, "target": "T2 site interval covers study RD rate (≥3 of 4)", "pass": t2,
             "detail": f"{int(cov.covered_site.sum())} of {len(cov)}"},
            {"rung": rung, "target": "T3 gate: ≤15% of included, more of quarantined", "pass": t3,
             "detail": f"included {w_inc:.1%}; quarantined {w_q:.1%}"},
            {"rung": rung, "target": "T4 gate catches the largest FFPE-like shifts", "pass": bool(t4),
             "detail": f"withheld {f.withheld[hi].mean():.1%} of top-10% |Δp| vs {f.withheld[~hi].mean():.1%} of the rest"}]
    out["targets"] = pd.DataFrame(T_rows)

    for k in ("calib", "study", "withheld", "preservation", "riskcov", "accepted", "degradation", "targets"):
        out[k].to_csv(CUR / f"o9_{k}.tsv", sep="\t", index=False)
    write_report(out, G)


def write_report(o: dict, G: pd.DataFrame) -> None:
    r = lambda d: d.round(3).to_markdown(index=False)
    md = ["# O9 — uncertainty and abstention", "",
          "Protocol: `docs/O9_uncertainty_protocol.md` (pre-declared). Base models: elastic net R1 and R2, "
          "inner tuning on AUROC within study × subtype (E1 criterion), nested in the LODO folds. "
          "Calibration metrics exclude GSE280902 (balanced design).", "",
          "## Targets", "", o["targets"].to_markdown(index=False), "",
          "## 1. Venn–Abers calibration (pooled LODO held-out, excl. GSE280902)", "",
          r(o["calib"]), "",
          "## Per study (LODO held-out; GSE163882 scored by the `all` fold)", "",
          "`covered_*`: observed residual-disease rate inside the mean interval.", "",
          r(o["study"]), "",
          "## Fold parameters (between-study SD τ, gate thresholds, chosen hyperparameters)", "",
          r(G), "",
          "## 2. Withheld fractions (gate)", "", r(o["withheld"]), "",
          "### FFPE vs fresh-frozen (included held-out + GSE163882; confounded with study)", "",
          r(o["preservation"]), "",
          "### Accepted vs all (AUROC within study × subtype, held-out)", "", r(o["accepted"]), "",
          "### Risk–coverage", "",
          r(o["riskcov"].pivot_table(index=["rung", "coverage"], columns="order", values="auroc_ws").reset_index()), "",
          "## 3. Degradation simulation (LODO held-out patients, 3 replicates)", "",
          "Undegraded withheld fraction (same path, recomputed from counts):", "", r(o["degradation_base"]), "",
          r(o["degradation"]), "",
          f"Derived depth rule (lowest tested depth with 90th percentile |Δp| ≤ 0.05, all higher depths too): "
          f"{o['depth_rule']}.", "",
          "## Interpretation (written after the results; not part of the pre-declared analysis)", "",
          "- **Venn–Abers did not help here (T1 fails).** The isotonic calibrator, fitted on 130–220 inner "
          "out-of-fold scores from 2–3 studies with different outcome rates, turns the scores into a few "
          "flat steps: discrimination drops (AUROC within study × subtype R1 0.667 → 0.610, R2 0.642 → 0.571), "
          "Brier and log-loss get worse, and the calibration slope falls to 0.52 (R1). The raw E1 "
          "probabilities are better calibrated (slope 1.01, intercept 0.15).",
          "- **The steps also mask shifts in the degradation table**: |Δp| on the Venn–Abers scale is 0 "
          "for most samples because degraded and clean samples land on the same step. |Δ logit| and the raw "
          "AUROC columns are the informative ones; the derived depth rule, which the protocol defines on "
          "|Δp|, inherits this problem and should not be adopted as is.",
          "- **Between-study shift is large** (τ 0.5–3.5 on the logit scale; 1.7–1.9 in the deployment fit). "
          "The site-adjusted interval therefore spans most of [0, 1]: T2 passes, but only because the "
          "interval is nearly uninformative. Absolute probabilities do not transport between sites with "
          "these data; the within-subtype percentile is the transportable output.",
          "- **The gate catches technical failures, not hard patients.** It withholds 91% of QC-failed "
          "samples and 11% of included ones (T3), responds strongly to gene dropout and to lower depth, and "
          "ignores fragmentation-type length bias, which the single-sample representation removes "
          "(|Δ logit| ≤ 0.03 at λ = 1). It does not raise discrimination among accepted patients "
          "(−0.003 [−0.023, 0.018], R1), and it withholds whole groups that are merely different: 30% of "
          "GSE240671 (out-of-distribution) and 37% of GSE163882 (low coherence from pipeline offsets).",
          "- **Ranking is robust to depth, less so to gene dropout.** On the raw probabilities, AUROC within "
          "study × subtype barely moves from full depth down to 100k counts (R1 0.667 → 0.659), whereas "
          "losing 20–40% of genes costs up to 0.08 (R1); the coherence gate withholds most of those samples "
          "(69–88%).",
          "- For O12: use raw model probabilities (or a smoother calibrator) instead of the isotonic "
          "Venn–Abers output, report the within-subtype percentile as the main number, define the depth "
          "rule on |Δ logit|, and pre-declare these choices as an amendment.", ""]
    (ROOT / "docs" / "reports" / "O9_uncertainty.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
