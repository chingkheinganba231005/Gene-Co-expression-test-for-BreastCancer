"""Phase 2 (P2.6): clinical factors and the clinico-genomic comparison (docs/P2_clinical_protocol.md).

Usage:
    python -m coexpr.phase2.clinical [--n-boot 2000]
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from coexpr.evaluate.benchmark import auc
from coexpr.evaluate.microarray import _series_meta
from coexpr.phase2.develop import BASE, CUR, OUT, SUBS, Model, center, delta_ci, load, loco, tune, ws

ROOT = Path(__file__).resolve().parents[3]
RAW = ROOT / "data" / "raw" / "microarray"
CLIN = ["cT", "cN", "grade", "age"]
EVAL = ["GSE25066", "GSE16446", "GSE20194", "GSE20271", "GSE22093", "GSE32646", "GSE192341", "GSE240671"]
CANDS = {"C1": BASE, "K2": CLIN, "K3": BASE + CLIN}


def _num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s.astype(str).str.extract(r"(\d+(?:\.\d+)?)")[0], errors="coerce")


def t_stage(s: pd.Series) -> pd.Series:
    return _num(s).clip(lower=1, upper=4)          # T0 -> 1


def n_pos(s: pd.Series) -> pd.Series:
    v = s.astype(str).str.lower()
    out = pd.Series(np.nan, index=s.index)
    out[v.str.contains("neg|^n?0$", regex=True)] = 0.0
    out[v.str.contains("pos|yes|^n?[1-3]$", regex=True)] = 1.0
    return out


def grade(s: pd.Series) -> pd.Series:
    g = pd.to_numeric(s.astype(str).str.strip(), errors="coerce")
    return g.where(g.isin([1, 2, 3]))


def extract() -> pd.DataFrame:
    parts = []

    def add(meta, t=None, n=None, g=None, a=None):
        d = pd.DataFrame(index=meta.index.astype(str))
        d["cT"] = t_stage(meta[t]) if t else np.nan
        d["cN"] = n_pos(meta[n]) if n else np.nan
        d["grade"] = grade(meta[g]) if g else np.nan
        d["age"] = _num(meta[a]) / 10 if a else np.nan
        parts.append(d)

    m, _ = _series_meta(RAW / "GSE25066_series_matrix.txt.gz")
    add(m, "clinical_t_stage", "clinical_nodal_status", "grade", "age_years")
    spec = {"GSE16446": ("t", "n", "grade", None),
            "GSE20194": ("tbefore", "nbefore", "bmngrd", "age"),
            "GSE20271": ("prechemo t", "prechemo n", "bmn grade", "age"),
            "GSE22093": ("prechemo t", "prechemo n", "bmn.grade", "age"),
            "GSE32646": ("clinical t stage", "lymph node status", "histological grade", "age"),
            "GSE50948": (None, None, "invasive_tumor_grade", "age")}
    for g, (t, n, gr, a) in spec.items():
        m, _ = _series_meta(RAW / "p2" / f"{g}_series_matrix.txt.gz")
        add(m, t, n, gr, a)
    m = pd.read_csv(CUR / "metadata_raw" / "GSE192341.tsv", sep="\t", dtype=str).set_index("gsm")
    add(m, "t-stage", "n-stage (0, neg; 1, pos)", None, "age")
    m = pd.read_csv(CUR / "metadata_raw" / "GSE240671.tsv", sep="\t", dtype=str).set_index("gsm")
    size = _num(m["tum size_max_diagnostic_(larger_diameter_in_mm)"])
    m["_t"] = np.select([size <= 20, size <= 50, size > 50], ["1", "2", "3"], "")
    add(m, "_t", "node invasion", "grade", "age diagnostic")
    out = pd.concat(parts)
    out.index.name = "sample"
    return out[~out.index.duplicated()]


def design(C: pd.DataFrame, F: pd.DataFrame, feats: list[str]) -> pd.DataFrame:
    X = F[feats].copy()
    # missing -> stratum mean (0 after centring); a factor absent from a whole stratum -> 0
    X = center(X.fillna(X.groupby(C.stratum.to_numpy()).transform("mean")), C.stratum)
    return X.fillna(0.0)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    a = ap.parse_args()
    C, F = load()
    K = extract().reindex(C.index)
    K.join(C[["cohort"]]).to_csv(CUR / "p2_clinical.tsv", sep="\t")
    avail = K.join(C.cohort).groupby("cohort")[CLIN].apply(lambda d: d.notna().mean()).round(2)
    print(avail, flush=True)
    F2 = F.join(K)

    preds = {}
    for cand, feats in CANDS.items():
        preds[cand], _ = loco(C, design(C, F2, feats))
        print(cand, round(ws(C.label, preds[cand].loc[C.index], C.stratum), 4), flush=True)
    P = pd.DataFrame(preds)
    P.index.name = "sample"
    P.join(C[["cohort", "subtype", "stratum", "label"]]).to_csv(CUR / "p2_clinical_predictions.tsv", sep="\t")

    ev = C.cohort.isin(EVAL).to_numpy()
    rows = [("K3 vs C1 (primary, evaluation cohorts)", "C1", "K3", ev),
            ("K3 vs K2 (expression added to clinical)", "K2", "K3", ev),
            ("C1 vs K2 (expression alone vs clinical alone)", "K2", "C1", ev),
            ("K3 vs C1, all 14 cohorts", "C1", "K3", None)]
    for s in SUBS:
        m = ev & (C.subtype == s).to_numpy()
        rows += [(f"{s}: K3 vs C1", "C1", "K3", m), (f"{s}: K3 vs K2", "K2", "K3", m)]
    S = pd.DataFrame([{"comparison": n, **delta_ci(C, P[x], P[z], a.n_boot, m)} for n, x, z, m in rows])
    S.to_csv(CUR / "p2_clinical_comparisons.tsv", sep="\t", index=False)
    prim = S.iloc[0]
    chosen = "K3" if prim.ci_low > 0 else "C1"
    print("CHOSEN:", chosen, flush=True)

    T = []
    for (k, s), g in C[ev].groupby(["cohort", "subtype"]):
        r = {"cohort": k, "subtype": s, "n": len(g), "RD": int(g.label.sum())}
        for cand in CANDS:
            r[cand] = auc(g.label.to_numpy(), P[cand].loc[g.index].to_numpy())
        T.append(r)
    T = pd.DataFrame(T)

    # final fit of K3 on all cohorts (coefficients reported; deployed only if chosen)
    X = design(C, F2, CANDS["K3"])
    c = tune(C, X, C.index)
    fin = Model().fit(X, C, C.stratum, C.label.to_numpy(), c)
    coef = pd.DataFrame({"feature": fin.cols, "coef_per_unit": fin.w, "coef_per_sd": fin.w * X.std().to_numpy()})
    if chosen == "K3":
        b = joblib.load(OUT / "final_C1.joblib")
        b.update(form="K3", features=CANDS["K3"], model=fin, C=c,
                 clinical_centres=K.groupby(C.subtype).mean(),
                 subtype_intercepts={s: float(np.mean([v for st, v in fin.b_strata.items() if st.endswith("|" + s)]))
                                     for s in SUBS},
                 training_lp=pd.Series(fin.lp(X, C), index=C.index))
        joblib.dump(b, OUT / "final_K3.joblib")
    write_report(avail, S, T, coef, chosen)


def write_report(avail, S, T, coef, chosen) -> None:
    r3 = lambda d: d.round(3).to_markdown(index=False)  # noqa: E731
    p = S.iloc[0]
    md = ["# P2.6 — clinical factors (clinico-genomic model)", "",
          "Protocol: `docs/P2_clinical_protocol.md` (pre-declared). Leave-one-cohort-out over 14 cohorts; "
          "comparisons on the cohorts that record clinical factors. Development evidence.", "",
          "## Decision", "",
          f"K3 − C1 = {p.estimate:+.3f} [{p.ci_low:+.3f}, {p.ci_high:+.3f}] → **{chosen} goes to the locked test.**", "",
          "## Comparisons (AUROC within cohort × subtype; bootstrap 95% CIs)", "", r3(S), "",
          "## Clinical factor availability (fraction of included patients)", "", avail.reset_index().to_markdown(index=False), "",
          "## Coefficients of the K3 fit on all cohorts (per SD of the centred factor)", "", r3(coef), "",
          "## AUROC per cohort × subtype (evaluation cohorts)", "", r3(T), ""]
    (ROOT / "docs" / "reports" / "P2_clinical.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
