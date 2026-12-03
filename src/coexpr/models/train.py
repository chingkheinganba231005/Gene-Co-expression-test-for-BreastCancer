"""O8: nested LODO training of the rung models (docs/O8_model_protocol.md).

Outputs (data/processed/models/): oof_predictions.tsv, contributions_<rung>_<model>.parquet,
fits/<fold>_<rung>_<model>.joblib, permutation_auroc.tsv. Report: docs/reports/O8_models.md.
No discrimination or calibration metric is computed here except on permuted labels (leak check).

Usage:
    python -m coexpr.models.train [--permutations 10]
"""
from __future__ import annotations

import argparse
import itertools
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss, roc_auc_score
from xgboost import XGBClassifier

from coexpr.features.extract import FeatureDefinition
from coexpr.models.metrics import stratified_auroc

ROOT = Path(__file__).resolve().parents[3]
FEAT = ROOT / "data" / "processed" / "features"
OUT = ROOT / "data" / "processed" / "models"
STUDIES = ["GSE192341", "GSE240671", "GSE280902", "GSE341672"]
SUBTYPE_DUMMIES = {"sub_HER2+": "HER2+", "sub_HR+/HER2-": "HR+/HER2-"}
SUBTYPE_SCALE = 10.0
K_PAIRS = 10
MIN_CLASS = 5
EN_GRID = [{"l1_ratio": a, "C": c} for a in (0.0, 0.5, 1.0) for c in np.logspace(-3, 2, 11)]
XGB_GRID = [{"max_depth": d, "n_estimators": n} for d in (1, 2) for n in (50, 100, 200, 400)]
XGB_FIXED = dict(objective="binary:logistic", tree_method="hist", learning_rate=0.05, subsample=0.8,
                 colsample_bytree=0.8, min_child_weight=5, reg_lambda=5, random_state=2026, n_jobs=1,  # single thread: tiny data; threads only add overhead
                 verbosity=0)
RUNGS = ("R1", "R2", "R3")
MODELS = ("enet", "xgb")


# ------------------------------------------------------------------ data
@dataclass
class FoldData:
    fold: str
    defn: FeatureDefinition
    F: pd.DataFrame          # samples x O7 features
    H: pd.DataFrame          # samples x hub-gene ranks
    smp: pd.DataFrame        # gsm, gse, subtype, set, label
    candidates: np.ndarray = field(default=None)  # (P, 2) column indices into H

    def __post_init__(self):
        idx = {g: i for i, g in enumerate(self.H.columns)}
        self.candidates = np.array([(idx[a], idx[b]) for a, b in self.defn.hub_pairs()])


def load_fold(fold: str, labels: pd.Series) -> FoldData:
    d = FEAT / fold
    smp = pd.read_csv(d / "samples.tsv", sep="\t")
    smp["label"] = smp.gsm.map(labels)
    return FoldData(fold, FeatureDefinition.load(d / "definition.json"),
                    pd.read_parquet(d / "features.parquet"), pd.read_parquet(d / "hub_ranks.parquet"),
                    smp.set_index("gsm", drop=False))


# ------------------------------------------------------------------ k-TSP
def pair_matrix(H: np.ndarray, pairs: np.ndarray) -> np.ndarray:
    a, b = H[:, pairs[:, 0]], H[:, pairs[:, 1]]
    return (a > b) + 0.5 * (a == b)


def select_pairs(fd: FoldData, gsm: pd.Index, y: np.ndarray) -> list[tuple[str, str]]:
    H = fd.H.loc[gsm].to_numpy()
    sub = fd.smp.subtype.loc[gsm].to_numpy()
    P = pair_matrix(H, fd.candidates)
    num, den = np.zeros(P.shape[1]), 0
    for s in np.unique(sub):
        m = sub == s
        if (y[m] == 1).sum() < MIN_CLASS or (y[m] == 0).sum() < MIN_CLASS:
            continue
        num += m.sum() * (P[m & (y == 1)].mean(axis=0) - P[m & (y == 0)].mean(axis=0))
        den += m.sum()
    if den == 0:
        return []
    delta = np.abs(num / den)
    names = fd.H.columns.to_numpy()
    cand = [(delta[i], tuple(sorted((names[p[0]], names[p[1]])))) for i, p in enumerate(fd.candidates)]
    cand.sort(key=lambda t: (-t[0], t[1]))
    used, out = set(), []
    for _, (a, b) in cand:
        if a in used or b in used:
            continue
        out.append((a, b))
        used |= {a, b}
        if len(out) == K_PAIRS:
            break
    return out


# ------------------------------------------------------------------ design
def design(fd: FoldData, gsm: pd.Index, rung: str, pairs: list[tuple[str, str]]) -> pd.DataFrame:
    F = fd.F.loc[gsm]
    sub = fd.smp.subtype.loc[gsm]
    X = pd.DataFrame({c: (sub == v).astype(float).to_numpy() for c, v in SUBTYPE_DUMMIES.items()}, index=gsm)
    X[["prolif", "immune"]] = F[["prolif", "immune"]]
    if rung in ("R2", "R3"):
        X = X.join(F[[c for c in F.columns if c.startswith("hub_")]])
    if rung == "R3":
        X = X.join(F[[c for c in F.columns if c.startswith("coh_")]])
        for a, b in pairs:
            ra, rb = fd.H.loc[gsm, a], fd.H.loc[gsm, b]
            X[f"pair|{a}|{b}"] = (ra > rb) + 0.5 * (ra == rb)
    return X


class Fitted:
    """Frozen preprocessing + model for one training set."""

    def __init__(self, model: str, hp: dict, pairs: list):
        self.model, self.hp, self.pairs = model, hp, pairs

    def fit(self, X: pd.DataFrame, y: np.ndarray) -> "Fitted":
        self.cols = list(X.columns)
        self.mu = X.mean()
        self.sd = X.std(ddof=0).replace(0, 1.0)
        Z = self._z(X)
        if self.model == "enet":
            self.est = LogisticRegression(C=self.hp["C"], l1_ratio=self.hp["l1_ratio"], solver="saga",
                                          max_iter=50000, tol=1e-6)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always", ConvergenceWarning)
                self.est.fit(Z, y)
            self.converged = not any(issubclass(x.category, ConvergenceWarning) for x in w)
        else:
            self.est = XGBClassifier(**XGB_FIXED, **self.hp).fit(Z, y)
            self.converged = True
        return self

    def _z(self, X: pd.DataFrame) -> np.ndarray:
        Z = (X[self.cols] - self.mu) / self.sd
        for c in SUBTYPE_DUMMIES:
            Z[c] = Z[c] * SUBTYPE_SCALE
        return Z.to_numpy()

    def predict(self, X: pd.DataFrame) -> np.ndarray:
        return self.est.predict_proba(self._z(X))[:, 1]

    def contributions(self, X: pd.DataFrame) -> pd.DataFrame:
        Z = self._z(X)
        if self.model == "enet":
            C = Z * self.est.coef_[0]
            base = np.full(len(Z), self.est.intercept_[0])
        else:
            from xgboost import DMatrix
            raw = self.est.get_booster().predict(DMatrix(Z), pred_contribs=True)
            C, base = raw[:, :-1], raw[:, -1]
        out = pd.DataFrame(C, index=X.index, columns=self.cols)
        out["baseline_logit"] = base
        return out


# ------------------------------------------------------------------ nested CV
def fit_with_tuning(fd: FoldData, gsm: pd.Index, y: np.ndarray, rung: str, model: str) -> tuple[Fitted, pd.DataFrame]:
    """Inner leave-one-study-out over the training studies of `gsm`; returns refit model + tuning table."""
    grid = EN_GRID if model == "enet" else XGB_GRID
    studies = fd.smp.gse.loc[gsm].to_numpy()
    preds = np.zeros((len(grid), len(gsm)))
    for s in np.unique(studies):
        tr, te = studies != s, studies == s
        pairs = select_pairs(fd, gsm[tr], y[tr]) if rung == "R3" else []
        Xtr, Xte = design(fd, gsm[tr], rung, pairs), design(fd, gsm[te], rung, pairs)
        for i, hp in enumerate(grid):
            preds[i, te] = Fitted(model, hp, pairs).fit(Xtr, y[tr]).predict(Xte)
    losses = [log_loss(y, np.clip(p, 1e-6, 1 - 1e-6)) for p in preds]
    tune = pd.DataFrame(grid).assign(inner_logloss=losses)
    order = tune.sort_values(["inner_logloss"] + (["C"] if model == "enet" else ["max_depth", "n_estimators"]))
    best = {k: (int if model == "xgb" else float)(order.iloc[0][k]) for k in grid[0]}
    pairs = select_pairs(fd, gsm, y) if rung == "R3" else []
    fit = Fitted(model, best, pairs).fit(design(fd, gsm, rung, pairs), y)
    return fit, tune


def run_lodo(folds: dict[str, FoldData], labels: pd.Series, rung: str, model: str,
             keep: bool = True) -> tuple[pd.DataFrame, list]:
    preds, info = [], []
    for s in STUDIES:
        fd = folds[f"lodo_{s}"]
        tr = fd.smp[(fd.smp.set == "in_fold")].gsm
        te = fd.smp[(fd.smp.set == "held_out")].gsm
        y = labels.loc[tr].to_numpy().astype(int)
        fit, tune = fit_with_tuning(fd, pd.Index(tr), y, rung, model)
        Xte = design(fd, pd.Index(te), rung, fit.pairs)
        p = fit.predict(Xte)
        preds.append(pd.DataFrame({"gsm": te.to_numpy(), "fold": fd.fold, "p": p}))
        if keep:
            info.append((fd, fit, tune, Xte))
    return pd.concat(preds), info


# ------------------------------------------------------------------ main
def group_contributions(C: pd.DataFrame, defn: FeatureDefinition) -> pd.DataFrame:
    mod_of = {g: m for m, v in defn.hub_sets.items() for g in v}
    G = pd.DataFrame(index=C.index)
    G["subtype"] = C[[c for c in C.columns if c.startswith("sub_")]].sum(axis=1)
    for c in ("prolif", "immune", "baseline_logit"):
        G[c] = C[c]
    for c in C.columns:
        if c.startswith(("hub_", "coh_")):
            m = c.split("_", 1)[1]
            G[m] = G.get(m, 0) + C[c]
        elif c.startswith("pair|"):
            _, a, b = c.split("|")
            for g in (a, b):
                G[mod_of[g]] = G.get(mod_of[g], 0) + 0.5 * C[c]
    return G


def permutation_check(folds, labels: pd.Series, smp_all: pd.DataFrame, n: int) -> pd.DataFrame:
    """Leak check (O8 protocol, Amendment 1): labels permuted within study x subtype."""
    rng = np.random.default_rng(2026)
    rows, preds = [], []
    grp = smp_all.loc[folds["all"].smp[folds["all"].smp.set == "in_fold"].gsm]
    for b in range(n):
        yp = labels.copy()
        for _, g in grp.groupby(["gse", "subtype"]):
            yp.loc[g.index] = rng.permutation(labels.loc[g.index].to_numpy())
        for model in MODELS:
            pf = {f: FoldData(fd.fold, fd.defn, fd.F, fd.H, fd.smp.assign(label=fd.smp.gsm.map(yp)))
                  for f, fd in folds.items()}
            oof, _ = run_lodo(pf, yp, "R3", model, keep=False)
            y = yp.loc[oof.gsm].to_numpy()
            st, sub = grp.gse.loc[oof.gsm].to_numpy(), grp.subtype.loc[oof.gsm].to_numpy()
            rows.append({"permutation": b + 1, "rung": "R3", "model": model,
                         "auroc_within_study_x_subtype": stratified_auroc(y, oof.p, st + "|" + sub),
                         "auroc_within_subtype": stratified_auroc(y, oof.p, sub),
                         "auroc_pooled": roc_auc_score(y, oof.p)})
            preds.append(oof.assign(permutation=b + 1, model=model, y_permuted=y))
        print(f"permutation {b + 1}: " + ", ".join(
            f"{r['model']} {r['auroc_within_study_x_subtype']:.3f}/{r['auroc_within_subtype']:.3f}/"
            f"{r['auroc_pooled']:.3f}" for r in rows[-2:]), flush=True)
    perm = pd.DataFrame(rows)
    perm.to_csv(OUT / "permutation_auroc.tsv", sep="\t", index=False)
    pd.concat(preds).to_csv(OUT / "permutation_predictions.tsv.gz", sep="\t", index=False)
    return perm


def load_fits(folds) -> list:
    out = []
    for fold in [f"lodo_{s}" for s in STUDIES] + ["all"]:
        for rung, model in itertools.product(RUNGS, MODELS):
            out.append((fold, rung, model, joblib.load(OUT / "fits" / f"{fold}_{rung}_{model}.joblib")))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--permutations", type=int, default=10)
    ap.add_argument("--permutations-only", action="store_true",
                    help="reuse stored fits; rerun only the leak check and the report")
    args = ap.parse_args()
    smp_all = pd.read_csv(ROOT / "data" / "curation" / "samples_A.tsv", sep="\t").set_index("gsm")
    labels = smp_all.label
    folds = {f: load_fold(f, labels) for f in [f"lodo_{s}" for s in STUDIES] + ["all"]}
    if args.permutations_only:
        from coexpr.models.report import write_report
        perm = permutation_check(folds, labels, smp_all, args.permutations)
        write_report(folds, load_fits(folds), pd.read_csv(OUT / "tuning.tsv", sep="\t"), perm)
        return
    (OUT / "fits").mkdir(parents=True, exist_ok=True)

    all_preds, tunes, fits_info, contrib = [], [], [], {}
    for rung, model in itertools.product(RUNGS, MODELS):
        print(f"{rung} {model}", flush=True)
        oof, info = run_lodo(folds, labels, rung, model)
        oof = oof.assign(rung=rung, model=model, set="held_out")
        cparts = []
        for fd, fit, tune, Xte in info:
            joblib.dump(fit, OUT / "fits" / f"{fd.fold}_{rung}_{model}.joblib")
            tunes.append(tune.assign(fold=fd.fold, rung=rung, model=model))
            fits_info.append((fd.fold, rung, model, fit))
            cparts.append(group_contributions(fit.contributions(Xte), fd.defn).assign(fold=fd.fold))
        # deployment fit on all studies; scores GSE163882 and quarantined samples
        fd = folds["all"]
        tr = pd.Index(fd.smp[fd.smp.set == "in_fold"].gsm)
        fit, tune = fit_with_tuning(fd, tr, labels.loc[tr].to_numpy().astype(int), rung, model)
        joblib.dump(fit, OUT / "fits" / f"all_{rung}_{model}.joblib")
        tunes.append(tune.assign(fold="all", rung=rung, model=model))
        fits_info.append(("all", rung, model, fit))
        ext = pd.Index(fd.smp[fd.smp.set.isin(["scaling_ablation", "quarantine"])].gsm)
        Xext = design(fd, ext, rung, fit.pairs)
        ext_pred = pd.DataFrame({"gsm": ext, "fold": "all", "p": fit.predict(Xext), "rung": rung,
                                 "model": model, "set": fd.smp.set.loc[ext].to_numpy()})
        cparts.append(group_contributions(fit.contributions(Xext), fd.defn).assign(fold="all"))
        all_preds += [oof, ext_pred]
        contrib[(rung, model)] = pd.concat(cparts)
        contrib[(rung, model)].to_parquet(OUT / f"contributions_{rung}_{model}.parquet")

    P = pd.concat(all_preds)
    P = P.join(smp_all[["gse", "subtype", "label"]], on="gsm")
    P.to_csv(OUT / "oof_predictions.tsv", sep="\t", index=False)
    T = pd.concat(tunes)
    T.to_csv(OUT / "tuning.tsv", sep="\t", index=False)

    perm = permutation_check(folds, labels, smp_all, args.permutations)
    from coexpr.models.report import write_report
    write_report(folds, fits_info, T, perm)


if __name__ == "__main__":
    main()
