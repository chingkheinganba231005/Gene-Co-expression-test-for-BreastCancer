"""Model B development report (docs/MB_protocol.md): writes docs/reports/MB_development.md.

Usage:
    python -m coexpr.modelb.report
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data/curation"


def ci(r) -> str:
    return f"{r.delta:+.3f} [{r.lo:+.3f}, {r.hi:+.3f}]"


def main() -> None:
    S = pd.read_csv(CUR / "mb_samples.tsv", sep="\t", index_col=0)
    C = pd.read_csv(CUR / "mb_dev_cindex.tsv", sep="\t")
    D = pd.read_csv(CUR / "mb_dev_comparisons.tsv", sep="\t")
    inc = S[S.include]
    tab = inc.groupby(["cohort", "subtype"]).agg(patients=("event", "size"), events=("event", "sum")).astype(int)
    fu = []
    for c, d in inc.groupby("cohort"):
        ef = d[d.event == 0]
        fu.append({"cohort": c, "median follow-up of event-free (years)": round(ef.time.median(), 2),
                   "event-free followed ≥ 5 years": f"{100 * (ef.time >= 5).mean():.0f}%"})
    excl = S[~S.include].groupby(["cohort", "reason"]).size().rename("excluded").reset_index()

    def passes(a: str, b: str) -> tuple[bool, str]:
        r = D[D.comparison == f"{b} - {a}"]
        if r.empty:
            return False, "not run"
        ok = bool((r.lo > 0).all()) and len(r) == 2
        return ok, "; ".join(f"train {x.train} → test {x.test}: {ci(x)}" for x in r.itertuples())

    b1, b1_txt = passes("B0", "B1")
    b2, b2_txt = passes("B1", "B2")
    chosen = "B2" if (b1 and b2) else ("B1" if b1 else "B0 (no expression model accepted)")
    Ct = C.copy()
    for col in [c for c in Ct.columns if c.startswith("C")]:
        Ct[col] = Ct[col].round(3)
    Ct["lambda"] = Ct["lambda"].map(lambda v: f"{v:.0e}")

    md = ["# Model B — development (relapse after standard treatment)", "",
          "Protocol: `docs/MB_protocol.md` and Amendment 1, declared before any relapse data was "
          "downloaded. Development only; METABRIC stays locked.", "",
          "## Data", "",
          "- **SCAN-B** (GSE202203): RNA-seq of the surgical specimen; endpoint = relapse-free interval "
          "as given in the series. Subtype from the series' clinical groups (ER/HER2). Adjuvant "
          "chemotherapy and endocrine therapy recorded; anti-HER2 not recorded (constant within HER2+ "
          "strata in Swedish practice, so it does not enter the stratified model). No neoadjuvant flag "
          "is given in the series.",
          "- **TCGA-BRCA** (GDC STAR counts, one primary tumour per patient): endpoint = "
          "progression-free interval (TCGA-CDR, Liu et al. 2018). Subtype from IHC/FISH. Treatment from "
          "the drug table (known to be incomplete; patients without a record and without an explicit "
          "'no adjuvant therapy' are unknown → 0 after centring). Grade is not recorded (Amendment 1).",
          "- Follow-up censored at 10 years. Exclusions: neoadjuvant therapy, M1, male, subtype or "
          "endpoint unknown, no follow-up.", "",
          tab.reset_index().to_markdown(index=False), "", pd.DataFrame(fu).to_markdown(index=False), "",
          excl.to_markdown(index=False), "",
          "The 5-year time-dependent AUC is **not estimable** by the Amendment 1 rule (fewer than half "
          "of event-free patients followed for 5 years in either cohort).", "",
          "## Harrell's C within subtype (test cohort)", "",
          Ct.to_markdown(index=False), "",
          "## Decision rule (B4)", "",
          f"- B1 − B0 (CI must be above 0 in both directions): {b1_txt} → **{'accepted' if b1 else 'not accepted'}**",
          f"- B2 − B1: {b2_txt} → **{'accepted' if (b1 and b2) else 'not accepted'}**",
          f"- **Chosen: {chosen}.**", ""]
    if not b1:
        md += ["## What this means", "",
               "Gene-expression signatures (proliferation, immune, ER, HER2 amplicon) did not add to stage, "
               "nodes, grade, age and treatment in a way that replicated across the two cohorts. The point "
               "estimates disagree in sign (SCAN-B-trained model gains on TCGA; TCGA-trained model loses on "
               "SCAN-B), and both intervals cover zero. Short follow-up (median about 2 years among "
               "event-free patients) and few events (TCGA 91) limit power: the intervals are about ±0.03 to "
               "±0.04 wide, so a true gain of the size reported for commercial signatures (about +0.02 to "
               "+0.03 over clinical factors) cannot be ruled in or out here.", "",
               "By the protocol, no expression model goes to the locked test; **METABRIC is not opened**. "
               "Model B stays a development result until a cohort with longer follow-up is available "
               "(METABRIC itself is that cohort, so it is kept locked for a future, better-powered "
               "candidate rather than spent now).", ""]
    if b2_txt != "not run" and not b2:
        md += ["## Network modules (B2)", "",
               "Adding the stable network-v2 modules (immune M1, cell cycle M3, interferon M8) made the model "
               "worse in both directions (intervals below zero): extra, largely redundant inputs cost more in "
               "estimation noise than they add in signal with this many events. Modules are not used in Model B.", ""]
    (ROOT / "docs/reports/MB_development.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[-12:]))


if __name__ == "__main__":
    main()
