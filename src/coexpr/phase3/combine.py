"""P3: merge Part A and Part B into data/curation/p3_samples.tsv and write docs/reports/P3_cohorts.md.

Adds a same-platform duplicate check for the new GPL570 / GPL6884 cohorts (rank correlation > 0.99).

Usage:
    python -m coexpr.phase3.combine
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from coexpr.phase2.cohorts import DUP_R
from coexpr.phase3.cohorts import CUR, EXPR, ROOT


def dup_against(new: str, olds: list[str]) -> list[str]:
    X = pd.read_parquet(EXPR / f"{new}.parquet")
    out = set()
    for o in olds:
        Y = pd.read_parquet(EXPR / f"{o}.parquet")
        g = X.index[X.notna().all(1) & Y.notna().all(1)]
        a, b = X.loc[g].rank(), Y.loc[g].rank()
        za, zb = ((a - a.mean()) / a.std()).to_numpy(), ((b - b.mean()) / b.std()).to_numpy()
        c = za.T @ zb / (len(g) - 1)
        out |= set(X.columns[c.max(1) > DUP_R])
    return sorted(out)


def main() -> None:
    A = pd.read_csv(CUR / "p3_samples_a.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    B = pd.read_csv(CUR / "p3_samples_b.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    S = pd.concat([A.drop(columns="include"), B])
    dups = {"GSE231629": dup_against("GSE231629", ["GSE16446", "GSE32646", "GSE50948", "GSE66305"]),
            "GSE41656": dup_against("GSE41656", ["GSE34138"])}
    for g, d in dups.items():
        S.loc[S.index.isin(d) & (S.cohort == g) & (S.reason == ""), "reason"] = "DUPLICATE"
    S["reason"] = S.reason.fillna("")
    S["include"] = S.reason == ""
    S.loc[S.include & (S.groupby("cohort").include.transform("sum") < 30), "reason"] = "TOO_FEW"
    S["include"] = S.reason == ""
    assert S.index.is_unique
    S.to_csv(CUR / "p3_samples.tsv", sep="\t")
    inc = S[S.include]
    t = inc.groupby(["cohort", "platform"]).agg(n=("label", "size"), residual_disease=("label", "sum")).reset_index()
    t = t.join(inc.pivot_table(index="cohort", columns="subtype", values="label", aggfunc="size", fill_value=0), on="cohort")
    t["residual_disease"] = t.residual_disease.astype(int)
    ex = S[~S.include].groupby(["cohort", "reason"]).size().unstack(fill_value=0)
    her = inc[inc.subtype == "HER2+"].groupby("anti_her2").size()
    tre = pd.DataFrame({k: [int((inc[k] == 1).sum()), int((inc[k] == 0).sum()), int(inc[k].isna().sum())]
                        for k in ["taxane", "anthracycline", "platinum", "immunotherapy"]}, index=["yes", "no", "unknown"])
    clin = inc[["cT", "cN", "grade", "age"]].notna().groupby(inc.cohort).mean().round(2)
    md = ["# P3 — v2 development cohorts", "",
          "Built by `python -m coexpr.phase3.cohorts`, `python -m coexpr.phase3.newdata`, `python -m coexpr.phase3.combine` "
          "(protocol `docs/P3_data_protocol.md`). The v2 locked sets (GSE230881, GSE130786, GSE109710) are not read.", "",
          f"**Included: {len(inc)} patients in {inc.cohort.nunique()} cohorts, {inc.platform.nunique()} platforms** "
          f"({int(inc.label.sum())} residual disease; HER2+ {int((inc.subtype == 'HER2+').sum())}, "
          f"TNBC {int((inc.subtype == 'TNBC').sum())}, HR+/HER2- {int((inc.subtype == 'HR+/HER2-').sum())}).", "",
          t.to_markdown(index=False), "", "## Treatment coding (included patients)", "", tre.to_markdown(), "",
          "HER2+ anti-HER2 therapy: " + ", ".join(f"{k} {v}" for k, v in her.items()), "",
          "Other agents: " + ", ".join(f"{k} {v}" for k, v in inc.other_agent.fillna("").replace("", np.nan).dropna().value_counts().items()), "",
          "## Clinical factors recorded (fraction of included patients)", "", clin.to_markdown(), "",
          "## Exclusions", "", ex.to_markdown(), "",
          "## Duplicate checks (rank correlation > 0.99)", "",
          "- U133A cohorts as in P2 (GSE20194 187, GSE22093 7, GSE23988 54); GSE42822 and GSE37946: none.",
          *[f"- {g}: {len(d)} duplicated in earlier same-platform cohorts" for g, d in dups.items()], "",
          "## Curation notes", "",
          "- I-SPY2: all arms. Neratinib replaces trastuzumab for HER2+ (coded single anti-HER2); T-DM1 + pertuzumab replaces paclitaxel (taxane = no).",
          "- BrighTNess: arms A (veliparib + carboplatin), B (carboplatin), C (paclitaxel alone), all then AC.",
          "- GSE41998: AC then paclitaxel or ixabepilone (ixabepilone coded taxane = no, other agent).",
          "- GSE41656 (NKI, HER2+, paclitaxel-trastuzumab-carboplatin): pCR = complete response in breast and nodes; "
          "breast-only response with positive nodes counted as residual disease.",
          "- GSE243375 (HER2+, T-DM1 + pertuzumab, no chemotherapy): the first pre-treatment core per patient.",
          "- GSE123845 (Samsung): pre-treatment (T1) samples; `pcr_status` 1 = residual disease (checked against tumour size at surgery).",
          "- GSE231629 (ER+, HER2-normal): pCR = RCB 0; regimen not reported.",
          "- GSE4779 (FEC): HER2 from ERBB2 expression (two-component mixture, as GSE22093).",
          "- GSE21974, GSE18728 (clinical response, not pathological), GSE21997 and GSE22226 (two-colour ratios: within-sample "
          "ranks would describe the ratio to the reference RNA, not the tumour) were not added."]
    (ROOT / "docs" / "reports" / "P3_cohorts.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:8])); print(t.to_string()); print(tre); print(her); print(dups)


if __name__ == "__main__":
    main()
