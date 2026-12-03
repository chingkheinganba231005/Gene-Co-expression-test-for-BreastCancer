"""O10a benchmark (docs/O10_benchmark_protocol.md).

Usage:
    python -m coexpr.evaluate.benchmark [--n-perm 500] [--n-r0 200] [--n-boot 2000] [--jobs 3]
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from joblib import Parallel, delayed
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score

from coexpr.features.extract import singscore
from coexpr.models import train as T

ROOT = Path(__file__).resolve().parents[3]
MOD = ROOT / "data" / "processed" / "models"
CUR = ROOT / "data" / "curation"
NET = ROOT / "data" / "processed" / "o5_centered"
REP = ROOT / "data" / "processed" / "features" / "representation"
NO_CALIB = {"GSE280902"}  # balanced 29/29 design: discrimination only
SEED = 2026


# ------------------------------------------------------------------ metrics
def auc(y: np.ndarray, p: np.ndarray) -> float:
    n1 = y.sum()
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(p)
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def auc_strat(y, p, strata) -> float:
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s
        a = auc(y[m], p[m])
        if not np.isnan(a):
            num += m.sum() * a
            den += m.sum()
    return num / den if den else np.nan


def calibration(y, p) -> tuple[float, float]:
    lp = np.log(np.clip(p, 1e-6, 1 - 1e-6) / (1 - np.clip(p, 1e-6, 1 - 1e-6)))
    try:
        icpt = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lp).fit().params[0]
        slope = sm.GLM(y, sm.add_constant(lp), family=sm.families.Binomial()).fit().params[1]
    except Exception:  # noqa: BLE001 - degenerate bootstrap sample
        icpt = slope = np.nan
    return float(icpt), float(slope)


def all_metrics(d: pd.DataFrame) -> dict:
    y, p = d.label.to_numpy().astype(int), d.p.to_numpy()
    ws = (d.gse + "|" + d.subtype).to_numpy()
    out = {"auroc_ws": auc_strat(y, p, ws),
           "auroc_within_subtype_pooled": auc_strat(y, p, d.subtype.to_numpy()),
           "auroc_pooled": auc(y, p),
           "auprc_pooled": average_precision_score(y, p)}
    c = ~d.gse.isin(NO_CALIB).to_numpy()
    out["brier_excl_GSE280902"] = float(np.mean((p[c] - y[c]) ** 2))
    out["calib_intercept_excl_GSE280902"], out["calib_slope_excl_GSE280902"] = calibration(y[c], p[c])
    return out


def boot_indices(d: pd.DataFrame, n: int, seed: int = SEED):
    rng = np.random.default_rng(seed)
    groups = [np.flatnonzero(m) for _, m in
              pd.get_dummies(d.gse + "|" + d.subtype + "|" + d.label.astype(str)).items()]
    for _ in range(n):
        yield np.concatenate([rng.choice(g, len(g), replace=True) for g in groups])


def ci(v) -> tuple[float, float]:
    v = np.asarray(v, dtype=float)
    v = v[~np.isnan(v)]
    return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))


# ------------------------------------------------------------------ refits
def ws_of(oof: pd.DataFrame, meta: pd.DataFrame) -> float:
    d = oof.join(meta, on="gsm")
    return auc_strat(d.label.to_numpy().astype(int), d.p.to_numpy(), (d.gse + "|" + d.subtype).to_numpy())


def run_folds(folds, labels, rung, model, train_mask=None, test_mask=None, studies=T.STUDIES) -> pd.DataFrame:
    """LODO with optional custom training/test selections (functions of a fold's smp)."""
    preds = []
    for s in studies:
        fd = folds[f"lodo_{s}"]
        smp = fd.smp
        tr = smp[train_mask(smp)] if train_mask else smp[smp.set == "in_fold"]
        te = smp[test_mask(smp)] if test_mask else smp[smp.set == "held_out"]
        if te.empty:
            continue
        gtr = pd.Index(tr.gsm)
        fit, _ = T.fit_with_tuning(fd, gtr, labels.loc[gtr].to_numpy().astype(int), rung, model)
        p = fit.predict(T.design(fd, pd.Index(te.gsm), rung, fit.pairs))
        preds.append(pd.DataFrame({"gsm": te.gsm.to_numpy(), "fold": fd.fold, "p": p}))
    return pd.concat(preds)


def with_hub_block(folds, new_hub: dict) -> dict:
    """Copy of folds whose hub_* columns are replaced (new_hub: fold -> DataFrame)."""
    out = {}
    for f, fd in folds.items():
        F = fd.F.copy()
        if f in new_hub:
            F.loc[new_hub[f].index, new_hub[f].columns] = new_hub[f]
        out[f] = T.FoldData(fd.fold, fd.defn, F, fd.H, fd.smp)
    return out


def perm_task(folds, labels, meta, new_hub, r1_ws):
    oof = run_folds(with_hub_block(folds, new_hub), labels, "R2", "enet")
    return ws_of(oof, meta) - r1_ws


def r0_task(folds, labels, meta, new_hub):
    return ws_of(run_folds(with_hub_block(folds, new_hub), labels, "R2", "enet"), meta)


# ------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-perm", type=int, default=500)
    ap.add_argument("--n-r0", type=int, default=200)
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()

    smp_all = pd.read_csv(CUR / "samples_A.tsv", sep="\t").set_index("gsm")
    labels = smp_all.label
    meta = smp_all[["gse", "subtype", "label"]]
    folds = {f: T.load_fold(f, labels) for f in [f"lodo_{s}" for s in T.STUDIES]}
    P = pd.read_csv(MOD / "oof_predictions.tsv", sep="\t")
    oof = P[P.set == "held_out"]
    res = {}

    # ---- all metrics + bootstrap CIs, every rung x model
    rows, boot_store = [], {}
    for (rung, model), d in oof.groupby(["rung", "model"]):
        d = d.reset_index(drop=True)
        est = all_metrics(d)
        bs = [all_metrics(d.iloc[i]) for i in boot_indices(d, a.n_boot)]
        boot_store[(rung, model)] = bs
        for k, v in est.items():
            lo, hi = ci([b[k] for b in bs])
            rows.append({"rung": rung, "model": model, "metric": k, "estimate": v, "ci_low": lo, "ci_high": hi})
        print(rung, model, {k: round(v, 3) for k, v in est.items()}, flush=True)
    M = pd.DataFrame(rows)
    M.to_csv(CUR / "o10_metrics.tsv", sep="\t", index=False)

    # ---- per stratum, per study, per-study calibration
    srows, crows = [], []
    for (rung, model), d in oof.groupby(["rung", "model"]):
        for (g, s), e in d.groupby(["gse", "subtype"]):
            srows.append({"rung": rung, "model": model, "study": g, "subtype": s, "n": len(e),
                          "residual_disease": int(e.label.sum()), "auroc": auc(e.label.to_numpy().astype(int), e.p.to_numpy())})
        for g, e in d.groupby("gse"):
            ic, sl = calibration(e.label.to_numpy().astype(int), e.p.to_numpy())
            crows.append({"rung": rung, "model": model, "held_out_study": g,
                          "auroc_within_subtype": auc_strat(e.label.to_numpy().astype(int), e.p.to_numpy(), e.subtype.to_numpy()),
                          "observed_rd_rate": e.label.mean(), "mean_predicted": e.p.mean(),
                          "calib_intercept": ic, "calib_slope": sl})
    pd.DataFrame(srows).to_csv(CUR / "o10_strata.tsv", sep="\t", index=False)
    pd.DataFrame(crows).to_csv(CUR / "o10_per_study.tsv", sep="\t", index=False)

    # ---- primary: R2 vs R1 (elastic net)
    d1 = oof[(oof.rung == "R1") & (oof.model == "enet")].set_index("gsm")
    d2 = oof[(oof.rung == "R2") & (oof.model == "enet")].set_index("gsm").loc[d1.index]
    pair = d1[["gse", "subtype", "label"]].assign(p1=d1.p, p2=d2.p).reset_index()
    ws_s = (pair.gse + "|" + pair.subtype).to_numpy()
    yy = pair.label.to_numpy().astype(int)
    r1_ws, r2_ws = auc_strat(yy, pair.p1.to_numpy(), ws_s), auc_strat(yy, pair.p2.to_numpy(), ws_s)
    delta = r2_ws - r1_ws
    bd = [auc_strat(yy[i], pair.p2.to_numpy()[i], ws_s[i]) - auc_strat(yy[i], pair.p1.to_numpy()[i], ws_s[i])
          for i in boot_indices(pair.rename(columns={"p1": "p"}), a.n_boot)]
    d_lo, d_hi = ci(bd)
    print(f"PRIMARY: R1 {r1_ws:.3f}  R2 {r2_ws:.3f}  delta {delta:+.3f} [{d_lo:+.3f}, {d_hi:+.3f}]", flush=True)

    # conditional permutation of the hub block within study x subtype
    rng = np.random.default_rng(SEED)
    inc = smp_all[(smp_all.role == "train") & smp_all.include]
    perm_hubs = []
    for _ in range(a.n_perm):
        mp = {}
        for _, g in inc.groupby(["gse", "subtype"]):
            mp.update(dict(zip(g.index, rng.permutation(g.index.to_numpy()))))
        src = pd.Index(list(mp.values()))
        dst = pd.Index(list(mp.keys()))
        nh = {}
        for f, fd in folds.items():
            hub = [c for c in fd.F.columns if c.startswith("hub_")]
            nh[f] = pd.DataFrame(fd.F.loc[src, hub].to_numpy(), index=dst, columns=hub)
        perm_hubs.append(nh)
    deltas = Parallel(n_jobs=a.jobs, verbose=0)(
        delayed(perm_task)(folds, labels, meta, nh, r1_ws) for nh in perm_hubs)
    deltas = np.array(deltas)
    p_perm = (1 + (deltas >= delta).sum()) / (len(deltas) + 1)
    pd.DataFrame({"delta_perm": deltas}).to_csv(CUR / "o10_permutation_deltas.tsv", sep="\t", index=False)
    supported = bool(delta > 0 and p_perm < 0.05 and d_lo > 0)
    res["primary"] = dict(r1_ws=r1_ws, r2_ws=r2_ws, delta=delta, ci_low=d_lo, ci_high=d_hi,
                          p_perm=p_perm, n_perm=len(deltas), perm_delta_mean=float(deltas.mean()),
                          perm_delta_95pct=float(np.percentile(deltas, 95)), supported=supported)
    pd.DataFrame([res["primary"]]).to_csv(CUR / "o10_primary.tsv", sep="\t", index=False)
    print("PRIMARY RESULT:", res["primary"], flush=True)

    # ---- R0 random gene sets
    R = pd.concat([pd.read_parquet(REP / f"{g}.parquet") for g in sorted(smp_all.loc[folds["lodo_GSE192341"].F.index].gse.unique())], axis=1)
    rng = np.random.default_rng(SEED + 1)
    r0_hubs = []
    for _ in range(a.n_r0):
        nh = {}
        for f, fd in folds.items():
            pool = pd.read_csv(NET / f / "genes.tsv", sep="\t").ensembl_gene_id.to_numpy()
            sizes = [len(v) for v in fd.defn.hub_sets.values()]
            draw = rng.permutation(pool)[:sum(sizes)]
            cols, start = {}, 0
            for m, k in zip(fd.defn.hub_sets, sizes):
                cols[f"hub_{m}"] = singscore(R[fd.F.index], list(draw[start:start + k]))
                start += k
            nh[f] = pd.DataFrame(cols)
        r0_hubs.append(nh)
    r0 = np.array(Parallel(n_jobs=a.jobs)(delayed(r0_task)(folds, labels, meta, nh) for nh in r0_hubs))
    pd.DataFrame({"auroc_ws": r0}).to_csv(CUR / "o10_r0.tsv", sep="\t", index=False)
    res["r0"] = dict(n=len(r0), mean=float(r0.mean()), q05=float(np.percentile(r0, 5)),
                     q95=float(np.percentile(r0, 95)), r2_percentile=float((r0 < r2_ws).mean() * 100),
                     r1_ws=r1_ws, r2_ws=r2_ws)
    print("R0:", res["r0"], flush=True)

    # ---- sensitivity analyses (R1 vs R2, enet)
    def pair_delta(o1, o2, label):
        a1, a2 = o1.join(meta, on="gsm"), o2.set_index("gsm").loc[o1.gsm].reset_index().join(meta, on="gsm")
        y = a1.label.to_numpy().astype(int)
        st = (a1.gse + "|" + a1.subtype).to_numpy()
        e1, e2 = auc_strat(y, a1.p.to_numpy(), st), auc_strat(y, a2.p.to_numpy(), st)
        b = [auc_strat(y[i], a2.p.to_numpy()[i], st[i]) - auc_strat(y[i], a1.p.to_numpy()[i], st[i])
             for i in boot_indices(a1, a.n_boot)]
        lo, hi = ci(b)
        return {"analysis": label, "n": len(a1), "R1_auroc_ws": e1, "R2_auroc_ws": e2,
                "delta": e2 - e1, "ci_low": lo, "ci_high": hi}

    base = {r: oof[(oof.rung == r) & (oof.model == "enet")][["gsm", "fold", "p"]].reset_index(drop=True)
            for r in ("R1", "R2")}
    sens = [pair_delta(base["R1"], base["R2"], "main (reference)")]
    keep = lambda o, m: o[m(o.join(meta, on="gsm"))].reset_index(drop=True)  # noqa: E731
    sens.append(pair_delta(keep(base["R1"], lambda d: d.gse != "GSE341672"),
                           keep(base["R2"], lambda d: d.gse != "GSE341672"), "1a without GSE341672 strata"))
    no341 = {r: run_folds(folds, labels, r, "enet",
                          train_mask=lambda s: (s.set == "in_fold") & (s.gse != "GSE341672"),
                          studies=[x for x in T.STUDIES if x != "GSE341672"]) for r in ("R1", "R2")}
    sens.append(pair_delta(no341["R1"], no341["R2"], "1b refit without GSE341672"))
    sens.append(pair_delta(keep(base["R1"], lambda d: d.subtype == "TNBC"),
                           keep(base["R2"], lambda d: d.subtype == "TNBC"), "2a TNBC strata only"))
    tn = {r: run_folds(folds, labels, r, "enet",
                       train_mask=lambda s: (s.set == "in_fold") & (s.subtype == "TNBC"),
                       test_mask=lambda s: (s.set == "held_out") & (s.subtype == "TNBC")) for r in ("R1", "R2")}
    sens.append(pair_delta(tn["R1"], tn["R2"], "2b refit on TNBC only"))
    sc = {r: run_folds(folds, labels, r, "enet",
                       train_mask=lambda s: s.set.isin(["in_fold", "scaling_ablation"])) for r in ("R1", "R2")}
    sens.append(pair_delta(sc["R1"], sc["R2"], "3 + GSE163882 in training"))
    S = pd.DataFrame(sens)
    S.to_csv(CUR / "o10_sensitivity.tsv", sep="\t", index=False)
    print(S.round(3).to_string(), flush=True)

    # GSE163882 as an extra external set (deployment models)
    ext = P[P.set == "scaling_ablation"]
    erows = []
    for (rung, model), d in ext.groupby(["rung", "model"]):
        d = d.reset_index(drop=True)
        y, p, st = d.label.to_numpy().astype(int), d.p.to_numpy(), d.subtype.to_numpy()
        lo, hi = ci([auc_strat(y[i], p[i], st[i]) for i in boot_indices(d, a.n_boot)])
        erows.append({"rung": rung, "model": model, "n": len(d), "auroc_within_subtype": auc_strat(y, p, st),
                      "ci_low": lo, "ci_high": hi, "mean_predicted": p.mean(), "observed_rd_rate": y.mean()})
    E = pd.DataFrame(erows)
    E.to_csv(CUR / "o10_gse163882_external.tsv", sep="\t", index=False)

    # quarantined samples (descriptive)
    qrows = []
    for (rung, model) in itertools.product(("R1", "R2", "R3"), ("enet",)):
        for s in T.STUDIES:
            fd = folds[f"lodo_{s}"]
            q = fd.smp[(fd.smp.set == "quarantine") & (fd.smp.gse == s)]
            if q.empty:
                continue
            fit = __import__("joblib").load(MOD / "fits" / f"lodo_{s}_{rung}_{model}.joblib")
            ok = fd.smp[fd.smp.set == "held_out"]
            coh = [c for c in fd.F.columns if c.startswith("coh_")]
            for name, grp in (("quarantined", q), ("passing", ok)):
                g = pd.Index(grp.gsm)
                pr = fit.predict(T.design(fd, g, rung, fit.pairs))
                qrows.append({"rung": rung, "study": s, "group": name, "n": len(g),
                              "median_p": float(np.median(pr)),
                              "median_coherence": float(fd.F.loc[g, coh].median(axis=1).median())})
    Q = pd.DataFrame(qrows)
    Q.to_csv(CUR / "o10_quarantine.tsv", sep="\t", index=False)

    from coexpr.evaluate.report import write_report
    write_report(M, res, S, E, Q, a)


if __name__ == "__main__":
    main()
