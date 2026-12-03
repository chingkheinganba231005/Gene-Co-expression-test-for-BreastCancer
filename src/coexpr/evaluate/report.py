"""O10a report writer."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"


def _fmt(e, lo, hi, nd=3):
    return f"{e:.{nd}f} [{lo:.{nd}f}, {hi:.{nd}f}]"


def write_report(M: pd.DataFrame, res: dict, S: pd.DataFrame, E: pd.DataFrame, Q: pd.DataFrame, args) -> None:
    p = res["primary"]
    verdict = "SUPPORTED" if p["supported"] else "NOT SUPPORTED"
    md = ["# O10a — benchmark on the training studies (LODO)", "",
          "Protocol: `docs/O10_benchmark_protocol.md` (pre-declared, committed before any real-label "
          "metric). BrighTNess remains locked. y = 1 residual disease.", "",
          "## Primary result", "",
          f"**Hypothesis {verdict}.** Decision rule (verbatim): supported if Δ > 0, permutation "
          "p < 0.05 **and** the bootstrap 95% CI excludes 0.", "",
          "| quantity | value |", "|---|---|",
          f"| AUROC within study × subtype, R1 (subtype + prolif + immune) | {p['r1_ws']:.3f} |",
          f"| AUROC within study × subtype, R2 (+ module hub scores) | {p['r2_ws']:.3f} |",
          f"| Δ = R2 − R1 (paired bootstrap 95% CI, {args.n_boot} reps) | {_fmt(p['delta'], p['ci_low'], p['ci_high'])} |",
          f"| conditional permutation p (one-sided, B = {p['n_perm']}) | {p['p_perm']:.4f} |",
          f"| permutation null Δ: mean / 95th percentile | {p['perm_delta_mean']:+.3f} / {p['perm_delta_95pct']:+.3f} |",
          ""]

    r0 = res["r0"]
    md += ["## R0 — random gene sets (secondary)", "",
           f"{r0['n']} draws of size-matched random gene sets in place of the module hub sets (R2 pipeline, "
           f"elastic net): AUROC_ws mean {r0['mean']:.3f}, 5th–95th percentile "
           f"{r0['q05']:.3f}–{r0['q95']:.3f}. Real R2 = {r0['r2_ws']:.3f} "
           f"(percentile {r0['r2_percentile']:.0f} of the random draws); R1 = {r0['r1_ws']:.3f}.", ""]

    names = {"auroc_ws": "AUROC within study×subtype (primary form)",
             "auroc_within_subtype_pooled": "AUROC within subtype, pooled (null ≈ 0.39–0.40, O8)",
             "auroc_pooled": "AUROC pooled", "auprc_pooled": "AUPRC pooled",
             "brier_excl_GSE280902": "Brier (excl. GSE280902)",
             "calib_intercept_excl_GSE280902": "calibration intercept (excl. GSE280902; ideal 0)",
             "calib_slope_excl_GSE280902": "calibration slope (excl. GSE280902; ideal 1)"}
    M = M.assign(cell=[_fmt(e, lo, hi) for e, lo, hi in zip(M.estimate, M.ci_low, M.ci_high)])
    W = M.pivot_table(index="metric", columns=["model", "rung"], values="cell", aggfunc="first")
    W = W.loc[[k for k in names if k in W.index]]
    W.index = [names[k] for k in W.index]
    W.columns = [f"{m} {r}" for m, r in W.columns]
    md += ["## All rungs and models (secondary; estimate [95% bootstrap CI])", "",
           W.to_markdown(), "",
           "Base rate of residual disease in the training studies: 154/272 = 0.57.", ""]

    st = pd.read_csv(CUR / "o10_strata.tsv", sep="\t")
    st = st[st.model == "enet"].pivot_table(index=["study", "subtype", "n", "residual_disease"],
                                            columns="rung", values="auroc").round(3)
    md += ["## AUROC per study × subtype stratum (elastic net)", "", st.to_markdown(), "",
           "Small strata (e.g. 3–4 pCR) give very noisy AUROCs; the primary metric weights by size.", ""]

    ps = pd.read_csv(CUR / "o10_per_study.tsv", sep="\t")
    ps = ps[ps.model == "enet"].round(3)
    md += ["## Per held-out study (elastic net)", "", ps.drop(columns="model").to_markdown(index=False), "",
           "Calibration per study shows the transportability of the intercept: the observed "
           "residual-disease rate differs between studies (design and population), and no study term "
           "is available online. GSE280902 is a balanced design (no calibration claims).", ""]

    S = S.copy()
    S["delta [95% CI]"] = [_fmt(e, lo, hi) for e, lo, hi in zip(S.delta, S.ci_low, S.ci_high)]
    md += ["## Sensitivity analyses (exploratory; R1 vs R2, elastic net, AUROC within study × subtype)", "",
           S[["analysis", "n", "R1_auroc_ws", "R2_auroc_ws", "delta [95% CI]"]].round(3).to_markdown(index=False),
           "", "1b and 2b refit the models; feature definitions (networks) are unchanged.", ""]

    E = E.copy()
    E["auroc_within_subtype [95% CI]"] = [_fmt(e, lo, hi) for e, lo, hi in zip(E.auroc_within_subtype, E.ci_low, E.ci_high)]
    md += ["## GSE163882 as an extra external set (deployment models)", "",
           E[["rung", "model", "n", "auroc_within_subtype [95% CI]", "mean_predicted", "observed_rd_rate"]]
           .round(3).to_markdown(index=False), "",
           "Processed by a different pipeline (NCBI counts); see the O7 coherence offset.", ""]

    md += ["## Quarantined samples (descriptive)", "",
           "Predictions from the LODO model that held out their study, vs the passing samples of "
           "that study.", "", Q.round(3).to_markdown(index=False), ""]
    (ROOT / "docs" / "reports" / "O10_benchmark.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))
