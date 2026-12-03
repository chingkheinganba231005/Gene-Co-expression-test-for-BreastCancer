"""P3.1: which clinical decision could the score support? (docs/P3_decision_protocol.md)

No model is fitted. Uses existing leave-one-cohort-out and locked-test predictions.

Usage:
    python -m coexpr.phase3.decision [--n-boot 2000]
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
REP = ROOT / "docs" / "reports" / "P3_decision.md"
SUBS = ["HR+/HER2-", "HER2+", "TNBC"]
EVAL = ["GSE25066", "GSE16446", "GSE20194", "GSE20271", "GSE22093", "GSE32646", "GSE192341", "GSE240671"]
PROMISING = 0.15


SUMMARY = """## Summary

- **The score separates patients enough to matter in some subtypes.** In development (leave-one-cohort-out), the
  lowest fifth of HR+/HER2- tumours had twice the average pCR rate (30% vs 14%), and in HER2+ both ends were
  promising (lowest fifth 61% pCR vs 40%; highest fifth 79% residual disease vs 60%). In TNBC the development
  groups moved 10-13 points (below the 15-point bar), but on BrighTNess the lowest fifth had 75% pCR vs 49% and the
  highest fifth 74% residual disease vs 51%.
- **Advantage over clinical factors at a decision point: only one, HER2+ "likely residual disease".** Picking the
  top fifth by the gene score found 87% residual disease vs 69% when picking by T stage, node status, grade and age
  (+18 points [+1, +34], 197 HER2+ patients). It is one of eight such comparisons, not corrected for multiplicity,
  so it is a lead to confirm, not a finding. Everywhere else the gene score was better or equal on average but
  the CIs include 0. Adding the clinical factors to the score (K3) changed nothing.
- **The app's fixed percentile cut-offs do not travel between platforms.** On BrighTNess only 3 of 479 patients fell
  at or below the 20th percentile, because RNA-seq log2 input sits high relative to the training reference. Ranking
  within the cohort works (75% pCR); the fixed cut-off does not. A clinical test needs one locked assay with its own
  reference distribution and cut-offs. This is the strongest argument for P3.3 (one assay) below.
- **Candidate decision for Phase 3 (proposed, owner to decide):** HER2+ early breast cancer, identifying patients
  likely to have residual disease after standard chemotherapy plus anti-HER2 therapy (candidates for trials of
  escalated treatment), with TNBC as the second candidate. Promising here means worth a prospective study, not a
  test ready for one patient.
"""


def fifths(df: pd.DataFrame, score: str, by: str = "stratum") -> pd.Series:
    """Quintile 0..4 of `score` within each stratum (0 = lowest chance of residual disease)."""
    r = df.groupby(by)[score].rank(method="average")
    n = df.groupby(by)[score].transform("size")
    return np.floor((r - 0.5) / n * 5).clip(0, 4).astype(int)


def boot_index(df: pd.DataFrame, n_boot: int, seed: int = 0, by: str = "stratum") -> list[np.ndarray]:
    rng = np.random.default_rng(seed)
    groups = [np.flatnonzero(df[by].to_numpy() == s) for s in df[by].unique()]
    return [np.concatenate([rng.choice(g, g.size) for g in groups]) for _ in range(n_boot)]


def ci(x: np.ndarray) -> tuple[float, float]:
    return float(np.nanpercentile(x, 2.5)), float(np.nanpercentile(x, 97.5))


def group_rates(df: pd.DataFrame, groups: dict[str, np.ndarray], boots: list[np.ndarray]) -> pd.DataFrame:
    """For each named boolean group: rate of the group's outcome vs the subtype average."""
    y = df["label"].to_numpy()          # 1 = residual disease
    rows = []
    for name, (mask, outcome) in groups.items():
        val = (1 - y) if outcome == "pCR" else y
        est = val[mask].mean(); avg = val.mean()
        bs = np.array([[val[b][mask[b]].mean() if mask[b].any() else np.nan, val[b].mean()] for b in boots])
        d = bs[:, 0] - bs[:, 1]
        lo, hi = ci(bs[:, 0]); dlo, dhi = ci(d)
        rows.append({"group": name, "outcome": outcome, "n": int(mask.sum()), "rate": est, "ci_low": lo, "ci_high": hi,
                     "subtype_average": avg, "difference": est - avg, "diff_ci_low": dlo, "diff_ci_high": dhi,
                     "promising": bool(abs(est - avg) >= PROMISING and (dlo > 0 or dhi < 0))})
    return pd.DataFrame(rows)


def quintile_table(df: pd.DataFrame, q: pd.Series, label: str) -> pd.DataFrame:
    t = df.assign(q=q.to_numpy() + 1).groupby("q")["label"].agg(n="size", residual_disease_rate="mean").reset_index()
    t.insert(0, "set", label)
    return t


def development(n_boot: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    d = pd.read_csv(CUR / "p2_loco_predictions.tsv", sep="\t")
    rows, quint = [], []
    for s in SUBS:
        x = d[d.subtype == s].reset_index(drop=True)
        q = fifths(x, "C1").to_numpy()
        boots = boot_index(x, n_boot, seed=1)
        g = group_rates(x, {"D1 lowest 20%": (q == 0, "pCR"), "D2 highest 20%": (q == 4, "residual disease")}, boots)
        g.insert(0, "subtype", s); rows.append(g)
        quint.append(quintile_table(x, pd.Series(q), s))
    return pd.concat(rows), pd.concat(quint)


def versus_clinical(n_boot: int) -> pd.DataFrame:
    d = pd.read_csv(CUR / "p2_clinical_predictions.tsv", sep="\t")
    d = d[d.cohort.isin(EVAL)]
    rows = []
    for s in SUBS + ["all"]:
        x = (d if s == "all" else d[d.subtype == s]).reset_index(drop=True)
        y = x["label"].to_numpy()
        boots = boot_index(x, n_boot, seed=2)
        qs = {m: fifths(x, m).to_numpy() for m in ["C1", "K2", "K3"]}
        for dec, qv, outcome in [("D1 lowest 20%", 0, "pCR"), ("D2 highest 20%", 4, "residual disease")]:
            val = (1 - y) if outcome == "pCR" else y
            est = {m: val[qs[m] == qv].mean() for m in qs}
            bs = np.array([[val[b][qs[m][b] == qv].mean() for m in ["C1", "K2", "K3"]] for b in boots])
            for a, bm, i, j in [("C1", "K2", 0, 1), ("K3", "K2", 2, 1), ("K3", "C1", 2, 0)]:
                diff = bs[:, i] - bs[:, j]; lo, hi = ci(diff)
                rows.append({"subtype": s, "group": dec, "outcome": outcome, "n": int(len(x)), "comparison": f"{a} vs {bm}",
                             f"rate_new": est[a], "rate_base": est[bm], "difference": est[a] - est[bm], "ci_low": lo, "ci_high": hi,
                             "advantage": bool(lo > 0 or hi < 0) and (est[a] - est[bm] > 0)})
    return pd.DataFrame(rows)


def locked(n_boot: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    d = pd.read_csv(CUR / "p2_locked_predictions.tsv", sep="\t", index_col=0)
    rows, quint = [], []
    for s in SUBS + ["TNBC (BrighTNess)"]:
        x = (d[(d.subtype == "TNBC") & (d.cohort == "GSE164458")] if s.endswith("(BrighTNess)") else d[d.subtype == s]).reset_index(drop=True)
        if len(x) < 30:
            continue
        boots = boot_index(x, n_boot, seed=3)
        q = fifths(x, "lp_C1").to_numpy()
        pct = x["pct"].to_numpy()
        g = group_rates(x, {
            "D1 lowest 20% (within stratum)": (q == 0, "pCR"),
            "D2 highest 20% (within stratum)": (q == 4, "residual disease"),
            "D1 app percentile <= 20": (pct <= 0.2, "pCR"),
            "D2 app percentile >= 80": (pct >= 0.8, "residual disease"),
        }, boots)
        g.insert(0, "subtype", s); rows.append(g)
        quint.append(quintile_table(x, pd.Series(q), f"{s} (locked)"))
    return pd.concat(rows), pd.concat(quint)


def fmt(df: pd.DataFrame) -> str:
    return df.to_markdown(index=False, floatfmt=".3f")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    n = ap.parse_args().n_boot
    dev, devq = development(n)
    vc = versus_clinical(n)
    lk, lkq = locked(n)
    dev.to_csv(CUR / "p3_decision_development.tsv", sep="\t", index=False)
    pd.concat([devq, lkq]).to_csv(CUR / "p3_decision_quintiles.tsv", sep="\t", index=False)
    vc.to_csv(CUR / "p3_decision_vs_clinical.tsv", sep="\t", index=False)
    lk.to_csv(CUR / "p3_decision_locked.tsv", sep="\t", index=False)
    REP.write_text("\n".join([
        "# P3.1 — which clinical decision could the score support?", "",
        "Protocol: `docs/P3_decision_protocol.md` (committed before these numbers). No model fitted. "
        "Label 1 = residual disease. Promising = group rate at least 15 points from the subtype average, CI of the difference excluding 0.", "",
        SUMMARY,
        "## Development: leave-one-cohort-out, fifths within cohort × subtype (2,117 patients)", "", fmt(dev), "",
        "## Versus clinical factors (8 cohorts with T, N, grade, age; 1,221 patients)", "",
        "C1 = expression model (Model A v1); K2 = clinical factors only; K3 = both. Rates are of the group's own outcome "
        "(pCR for D1, residual disease for D2); higher is better.", "", fmt(vc), "",
        "## Locked cohorts (descriptive; opened once in P2.5)", "", fmt(lk), "",
        "## Residual-disease rate by fifth of the score", "", fmt(pd.concat([devq, lkq])), "",
    ]))
    print(dev.to_string()); print(vc.to_string()); print(lk.to_string())


if __name__ == "__main__":
    main()
