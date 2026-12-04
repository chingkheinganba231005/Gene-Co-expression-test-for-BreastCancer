"""P3.4 report: declared comparisons, subtype / cohort tables, target decision (docs/P3_model_protocol.md).

Usage:
    python -m coexpr.phase3.model_report [--n-boot 2000]
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from coexpr.phase3.cohorts import CUR, ROOT
from coexpr.phase3.decision import boot_index, ci, fifths
from coexpr.phase3.develop import delta, load, ws

ANTI = ["single", "dual", "tdm1"]


def group_rate(d, score, q, outcome, boots):
    qq = fifths(d, score).to_numpy()
    y = d.label.to_numpy()
    val = (1 - y) if outcome == "pCR" else y
    est = val[qq == q].mean()
    bs = np.array([val[b][qq[b] == q].mean() for b in boots])
    return est, bs


def target_table(C, P, n_boot, models, sub, anti_only, decisions, clin_only):
    d = C[(C.subtype == sub) & (C.anti_her2.isin(ANTI) if anti_only else True)].copy()
    if clin_only:
        rec = d[["cT", "cN", "grade"]].notna().groupby(d.cohort).mean()
        keep = rec.index[(rec >= 0.5).sum(axis=1) >= 2]
        d = d[d.cohort.isin(keep)]
    d = d.join(P[models]).reset_index()
    boots = boot_index(d, n_boot, seed=5)
    rows = []
    for name, q, outcome in decisions:
        res = {m: group_rate(d, m, q, outcome, boots) for m in models}
        avg = ((1 - d.label) if outcome == "pCR" else d.label).mean()
        for m in models:
            lo, hi = ci(res[m][1])
            rows.append({"set": f"{sub}{' anti-HER2' if anti_only else ''}{' (clinical cohorts)' if clin_only else ''}",
                         "group": name, "outcome": outcome, "model": m, "n": len(d), "rate": res[m][0],
                         "ci_low": lo, "ci_high": hi, "average": avg})
        for a, b in [(x, y) for x in models for y in models if x != y and x.startswith("V2") and y != "V2"]:
            lo, hi = ci(res[a][1] - res[b][1])
            rows.append({"set": rows[-1]["set"], "group": name, "outcome": outcome, "model": f"{a} - {b}", "n": len(d),
                         "rate": res[a][0] - res[b][0], "ci_low": lo, "ci_high": hi, "average": np.nan})
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    n = ap.parse_args().n_boot
    C, _ = load()
    P = pd.read_csv(CUR / "p3_loco_predictions.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[C.index]
    has_v3 = "V3" in P
    h = (C.subtype == "HER2+").to_numpy()
    rows = [("V1 - V0, overall (V1 rule)", "V0", "V1", None), ("V2 - V1, HER2+ (V2 rule)", "V1", "V2", h),
            ("V2 - V1, overall (V2 guard: >= -0.005)", "V1", "V2", None)]
    if has_v3:
        rows.append(("V3 - V2, overall (V3 rule)", "V2", "V3", None))
    rows += [("V2 - V0, overall", "V0", "V2", None), ("V2 - V0, HER2+", "V0", "V2", h)] + \
            [(f"V2 - V0, {s}", "V0", "V2", (C.subtype == s).to_numpy()) for s in ["TNBC", "HR+/HER2-"]] + \
            [(f"V1 - V0, {s}", "V0", "V1", (C.subtype == s).to_numpy()) for s in ["HER2+", "TNBC", "HR+/HER2-"]]
    D = pd.DataFrame([{"comparison": nm, **delta(C, P[a], P[b], n, m)} for nm, a, b, m in rows])
    D.to_csv(CUR / "p3_model_comparisons.tsv", sep="\t", index=False)

    models = ["V0", "V1", "V2"] + (["V3"] if has_v3 else [])
    sub = pd.DataFrame({m: {s: ws(C.label[C.subtype == s], P[m][C.subtype == s], C.stratum[C.subtype == s])
                            for s in ["HER2+", "TNBC", "HR+/HER2-"]} for m in models})
    coh = pd.DataFrame({m: {k: ws(C.label[C.cohort == k], P[m][C.cohort == k], C.stratum[C.cohort == k])
                            for k in sorted(C.cohort.unique())} for m in models})
    coh.insert(0, "n", C.cohort.value_counts())

    dec = [("lowest 20%", 0, "pCR"), ("highest 20%", 4, "residual disease")]
    T = pd.concat([
        target_table(C, P, n, ["V0", "V2"], "HER2+", True, dec, False),
        target_table(C, P, n, ["V0", "V2", "K2"], "HER2+", True, dec, True),
        target_table(C, P, n, ["V0", "V2"], "TNBC", False, dec, False),
        target_table(C, P, n, ["V0", "V2", "K2"], "TNBC", False, dec, True)])
    T.to_csv(CUR / "p3_model_target.tsv", sep="\t", index=False)

    f = lambda x: x.to_markdown(floatfmt=".3f")  # noqa: E731
    md = ["# P3.4 — model v2 development (leave-one-cohort-out, 24 cohorts, 4,305 patients)", "",
          "Protocol: `docs/P3_model_protocol.md` (committed before fitting). Development evidence only.", "",
          "## Declared comparisons (AUROC within cohort × subtype; bootstrap 95% CI)", "", D.to_markdown(index=False, floatfmt=".4f"), "",
          "## AUROC within cohort × subtype, by subtype", "", f(sub), "",
          "## By cohort", "", f(coh), "",
          "## Target decision (fifths within cohort × subtype; rates with bootstrap CIs)", "",
          "HER2+ treated with anti-HER2 therapy: the top fifth should have a high residual-disease rate. "
          "K2 = clinical factors only (cT, cN, grade, age + treatment), on cohorts recording at least two of cT, cN, grade.", "",
          T.to_markdown(index=False, floatfmt=".3f"), ""]
    Dx = D.set_index("comparison")
    ok1 = Dx.loc["V1 - V0, overall (V1 rule)", "ci_low"] > 0
    ok2 = (Dx.loc["V2 - V1, HER2+ (V2 rule)", "ci_low"] > 0
           and Dx.loc["V2 - V1, overall (V2 guard: >= -0.005)", "estimate"] >= -0.005)
    ok3 = has_v3 and Dx.loc["V3 - V2, overall (V3 rule)", "ci_low"] > 0
    form = "V3" if (ok2 and ok3) else ("V2" if ok2 else ("V1" if ok1 else "V0"))
    md += ["## Decision", "",
           f"- V1 (treatment block): {'accepted' if ok1 else 'not accepted'}.",
           f"- V2 (her2amp, er in HER2+): {'accepted' if ok2 else 'not accepted'}.",
           f"- V3 (stable network-v2 modules): {'accepted' if ok3 else ('not accepted' if has_v3 else 'not run')}.",
           f"- **Frozen form: {form}.**", ""]
    if ok2 and not ok1:
        md += ["Interpretation note. V2 is compared with V1 and passed its own rule, while V1 itself was not "
               "accepted over V0. The protocol says the chosen model is the last accepted step; this is read as "
               "\"the last candidate whose own rule passed\", so V2 (which contains the V1 treatment block) is "
               "frozen. A strict sequential reading — stop at the first rejected step — would freeze V0. Both "
               "readings are reported here; V0 predictions stay in the tables above for comparison. "
               f"Direct check, V2 − V0 overall: {Dx.loc['V2 - V0, overall', 'estimate']:+.4f} "
               f"[{Dx.loc['V2 - V0, overall', 'ci_low']:+.4f}, {Dx.loc['V2 - V0, overall', 'ci_high']:+.4f}].", ""]
    if has_v3 and not ok3:
        md += ["V3 note. The three stable modules are immune (M1), cell cycle (M3) and interferon (M8). M1 and M3 "
               "are near-copies of the immune and proliferation scores already in the model, so V3 adds little "
               "beyond them (see `docs/reports/P3_network.md`).", ""]
    (ROOT / "docs" / "reports" / "P3_model.md").write_text("\n".join(md))
    print(D.round(4).to_string()); print(sub.round(4)); print(coh.round(3)); print(T.round(3).to_string())


if __name__ == "__main__":
    main()
