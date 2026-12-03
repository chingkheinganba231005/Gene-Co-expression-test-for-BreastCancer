"""O10 exploratory E1: inner tuning on AUROC within study x subtype (docs/O10_exploratory_E1.md).

Usage:
    python -m coexpr.evaluate.e1 [--n-perm 500] [--n-boot 2000] [--jobs 3]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

from coexpr.evaluate.benchmark import (SEED, all_metrics, auc, auc_strat, boot_indices, ci,
                                       with_hub_block)
from coexpr.models import train as T

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
CRIT = "auroc_ws"


def lodo(folds, labels, rung, keep=False):
    preds, info = [], []
    for s in T.STUDIES:
        fd = folds[f"lodo_{s}"]
        tr = pd.Index(fd.smp[fd.smp.set == "in_fold"].gsm)
        te = pd.Index(fd.smp[fd.smp.set == "held_out"].gsm)
        fit, tune = T.fit_with_tuning(fd, tr, labels.loc[tr].to_numpy().astype(int), rung, "enet", criterion=CRIT)
        preds.append(pd.DataFrame({"gsm": te, "fold": fd.fold, "p": fit.predict(T.design(fd, te, rung, fit.pairs))}))
        if keep:
            info.append({"fold": fd.fold, "rung": rung, "l1_ratio": fit.hp["l1_ratio"], "C": fit.hp["C"],
                         "inner_auroc_ws": float(tune.inner_auroc_ws.max()),
                         "nonzero": int((np.abs(fit.est.coef_[0]) > 1e-10).sum()), "n_features": len(fit.cols)})
    return pd.concat(preds), info


def ws(oof, meta):
    d = oof.join(meta, on="gsm")
    return auc_strat(d.label.to_numpy().astype(int), d.p.to_numpy(), (d.gse + "|" + d.subtype).to_numpy())


def perm_task(folds, labels, meta, nh, r1):
    return ws(lodo(with_hub_block(folds, nh), labels, "R2")[0], meta) - r1


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perm", type=int, default=500)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    smp_all = pd.read_csv(CUR / "samples_A.tsv", sep="\t").set_index("gsm")
    labels, meta = smp_all.label, smp_all[["gse", "subtype", "label"]]
    folds = {f: T.load_fold(f, labels) for f in [f"lodo_{s}" for s in T.STUDIES]}

    oof, info = {}, []
    for r in ("R1", "R2"):
        oof[r], i = lodo(folds, labels, r, keep=True)
        info += i
        print(r, "done", flush=True)
    H = pd.DataFrame(info)
    H.to_csv(CUR / "o10_e1_hyperparameters.tsv", sep="\t", index=False)

    rows = []
    for r in ("R1", "R2"):
        d = oof[r].join(meta, on="gsm").reset_index(drop=True)
        est = all_metrics(d)
        bs = [all_metrics(d.iloc[i]) for i in boot_indices(d, a.n_boot)]
        for k, v in est.items():
            lo, hi = ci([b[k] for b in bs])
            rows.append({"rung": r, "metric": k, "estimate": v, "ci_low": lo, "ci_high": hi})
    M = pd.DataFrame(rows)
    M.to_csv(CUR / "o10_e1_metrics.tsv", sep="\t", index=False)

    d1 = oof["R1"].join(meta, on="gsm").reset_index(drop=True)
    p2 = oof["R2"].set_index("gsm").loc[d1.gsm].p.to_numpy()
    y, st, p1 = d1.label.to_numpy().astype(int), (d1.gse + "|" + d1.subtype).to_numpy(), d1.p.to_numpy()
    r1, r2 = auc_strat(y, p1, st), auc_strat(y, p2, st)
    delta = r2 - r1
    lo, hi = ci([auc_strat(y[i], p2[i], st[i]) - auc_strat(y[i], p1[i], st[i]) for i in boot_indices(d1, a.n_boot)])
    print(f"E1: R1 {r1:.3f} R2 {delta + r1:.3f} delta {delta:+.3f} [{lo:+.3f}, {hi:+.3f}]", flush=True)

    # conditional permutation, same permutation scheme and seed as the primary analysis
    rng = np.random.default_rng(SEED)
    inc = smp_all[(smp_all.role == "train") & smp_all.include]
    perm_hubs = []
    for _ in range(a.n_perm):
        mp = {}
        for _, g in inc.groupby(["gse", "subtype"]):
            mp.update(dict(zip(g.index, rng.permutation(g.index.to_numpy()))))
        src, dst = pd.Index(list(mp.values())), pd.Index(list(mp.keys()))
        perm_hubs.append({f: pd.DataFrame(fd.F.loc[src, [c for c in fd.F.columns if c.startswith("hub_")]].to_numpy(),
                                          index=dst, columns=[c for c in fd.F.columns if c.startswith("hub_")])
                          for f, fd in folds.items()})
    deltas = np.array(Parallel(n_jobs=a.jobs)(delayed(perm_task)(folds, labels, meta, nh, r1) for nh in perm_hubs))
    pd.DataFrame({"delta_perm": deltas}).to_csv(CUR / "o10_e1_permutation_deltas.tsv", sep="\t", index=False)
    p_perm = (1 + (deltas >= delta).sum()) / (len(deltas) + 1)
    res = dict(r1_ws=r1, r2_ws=r2, delta=delta, ci_low=lo, ci_high=hi, p_perm=p_perm, n_perm=len(deltas),
               perm_delta_mean=float(deltas.mean()), perm_delta_95pct=float(np.percentile(deltas, 95)))
    pd.DataFrame([res]).to_csv(CUR / "o10_e1_primary_form.tsv", sep="\t", index=False)
    print("E1 RESULT:", res, flush=True)

    srows = []
    for r in ("R1", "R2"):
        for (g, s), e in oof[r].join(meta, on="gsm").groupby(["gse", "subtype"]):
            srows.append({"rung": r, "study": g, "subtype": s, "n": len(e),
                          "auroc": auc(e.label.to_numpy().astype(int), e.p.to_numpy())})
    S = pd.DataFrame(srows)
    S.to_csv(CUR / "o10_e1_strata.tsv", sep="\t", index=False)
    write_report(H, M, res, S, a)


def write_report(H, M, res, S, a) -> None:
    prim = pd.read_csv(CUR / "o10_primary.tsv", sep="\t").iloc[0]
    PM = pd.read_csv(CUR / "o10_metrics.tsv", sep="\t")
    PM = PM[(PM.model == "enet") & PM.rung.isin(["R1", "R2"])]
    f = lambda e, lo, hi: f"{e:.3f} [{lo:.3f}, {hi:.3f}]"  # noqa: E731
    md = ["# O10 exploratory E1 — inner tuning on AUROC within study × subtype", "",
          "Pre-declared in `docs/O10_exploratory_E1.md`. **Exploratory**: the primary O10 result "
          "(`docs/reports/O10_benchmark.md`) stands as reported; nothing here is confirmatory.", "",
          "## Primary-form comparison (R2 vs R1, elastic net, AUROC within study × subtype)", "",
          "| | primary analysis (log-loss tuning) | E1 (AUROC_ws tuning) |", "|---|---|---|",
          f"| R1 | {prim.r1_ws:.3f} | {res['r1_ws']:.3f} |",
          f"| R2 | {prim.r2_ws:.3f} | {res['r2_ws']:.3f} |",
          f"| Δ [95% bootstrap CI] | {f(prim.delta, prim.ci_low, prim.ci_high)} | {f(res['delta'], res['ci_low'], res['ci_high'])} |",
          f"| permutation p (one-sided, B) | {prim.p_perm:.4f} ({int(prim.n_perm)}) | {res['p_perm']:.4f} ({res['n_perm']}) |",
          f"| permutation null Δ mean / 95th pct | {prim.perm_delta_mean:+.3f} / {prim.perm_delta_95pct:+.3f} | "
          f"{res['perm_delta_mean']:+.3f} / {res['perm_delta_95pct']:+.3f} |", "",
          "## Did the GSE240671 collapse go away? (chosen hyperparameters per fold)", "",
          H.round(4).to_markdown(index=False), ""]
    names = ["auroc_ws", "auroc_within_subtype_pooled", "auroc_pooled", "brier_excl_GSE280902",
             "calib_intercept_excl_GSE280902", "calib_slope_excl_GSE280902"]
    rows = []
    for k in names:
        r = {"metric": k}
        for rung in ("R1", "R2"):
            p = PM[(PM.rung == rung) & (PM.metric == k)].iloc[0]
            e = M[(M.rung == rung) & (M.metric == k)].iloc[0]
            r[f"{rung} primary"] = f(p.estimate, p.ci_low, p.ci_high)
            r[f"{rung} E1"] = f(e.estimate, e.ci_low, e.ci_high)
        rows.append(r)
    md += ["## Discrimination and calibration, primary vs E1", "", pd.DataFrame(rows).to_markdown(index=False), "",
           "Calibration and Brier exclude GSE280902 (balanced design).", "",
           "## AUROC per stratum (E1)", "",
           S.pivot_table(index=["study", "subtype", "n"], columns="rung", values="auroc").round(3).to_markdown(), ""]
    (ROOT / "docs" / "reports" / "O10_E1.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
