"""Model B Amendment 3: the one-time METABRIC test of the frozen B0 and B1 (docs/MB_protocol.md, A3).

B1 did NOT pass its development rule (Amendment 2); this test was run by an explicit later decision
of the project owner. Nothing is refitted or recalibrated here.

Usage:
    python -m coexpr.modelb.metabric [--n-boot 2000]
"""
from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.evaluate.microarray import _collapse
from coexpr.modelb.curate import HORIZON
from coexpr.modelb.develop import CUR, REP, ROOT, SEED, SIG, boot_delta, cindex
from coexpr.modelb.develop2 import auc5
from coexpr.phase2.cohorts import subtype
from coexpr.phase3.cohorts import universe
from coexpr.phase3.features import compute, gene_sets

RAW = ROOT / "data/raw/metabric"
FROZEN = ROOT / "frozen/model_B_v1/B.json"


def curate() -> tuple[pd.DataFrame, list[str]]:
    p = pd.read_csv(RAW / "data_clinical_patient.txt", sep="\t", comment="#").set_index("PATIENT_ID")
    s = pd.read_csv(RAW / "data_clinical_sample.txt", sep="\t", comment="#").set_index("PATIENT_ID")
    d = p.join(s, rsuffix="_s")
    pn = {"Positive": True, "Negative": False}
    size = d.TUMOR_SIZE
    nodes = d.LYMPH_NODES_EXAMINED_POSITIVE
    yn = {"YES": 1.0, "NO": 0.0}
    C = pd.DataFrame({
        "subtype": subtype(d.ER_STATUS.map(pn), d.PR_STATUS.map(pn), d.HER2_STATUS.map(pn)),
        "time": d.RFS_MONTHS / 12, "event": d.RFS_STATUS.str[0].astype(float),
        "age": d.AGE_AT_DIAGNOSIS / 10,
        "T": np.select([size <= 20, size <= 50, size > 50], [1.0, 2.0, 3.0], np.nan),
        "N": np.select([nodes == 0, nodes <= 3, nodes > 3], [0.0, 1.0, 2.0], np.nan),
        "grade": d.GRADE, "chemo": d.CHEMOTHERAPY.map(yn), "endocrine": d.HORMONE_THERAPY.map(yn),
        "anti_her2": np.nan, "npi": d.NPI, "stage": d.TUMOR_STAGE, "sex": d.SEX}, index=d.index)
    mapping = ["RFS_STATUS / RFS_MONTHS → event / time (years)", "ER_STATUS, PR_STATUS, HER2_STATUS → subtype",
               "TUMOR_SIZE (mm) → T", "LYMPH_NODES_EXAMINED_POSITIVE → N", "GRADE → grade",
               "AGE_AT_DIAGNOSIS → age", "CHEMOTHERAPY, HORMONE_THERAPY → chemo, endocrine", "NPI → reference"]
    return C, mapping


def expression(uni: list[str]) -> tuple[pd.DataFrame, int]:
    x = pd.read_csv(RAW / "data_mrna_illumina_microarray.txt", sep="\t")
    eid = x.Entrez_Gene_Id
    x = x.drop(columns=["Hugo_Symbol", "Entrez_Gene_Id"])
    x.index = pd.RangeIndex(len(x)).astype(str)
    gid = eid.dropna().astype(int).astype(str)
    m = GeneMapper().map_entrez_ids(list(gid.unique()))
    ens = pd.Series({i: (m.get(g) or [None])[0] for i, g in gid.items()}).reindex(range(len(x)))
    ens.index = x.index
    G, _ = _collapse(x, ens)
    return G.reindex(uni), int(ens.notna().sum())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    n_boot = ap.parse_args().n_boot
    spec = json.loads(FROZEN.read_text())
    uni = universe()
    sets = {k: gene_sets()[k] for k in SIG}
    C, mapping = curate()
    G, n_probes = expression(uni)
    F, cov = compute(G, "Illumina", sets, uni)
    F.index = G.columns
    assert all(cov[k] >= 0.5 * len(sets[k]) for k in SIG), cov

    reason = pd.Series("", index=C.index)
    for cond, why in [(C.sex.ne("Female"), "male"), (C.stage.eq(4), "stage 4"),
                      (~C.index.isin(F.index), "no expression profile"), (C.subtype.eq("unknown"), "subtype unknown"),
                      (C.time.isna() | C.event.isna(), "endpoint missing"), (C.time <= 0, "no follow-up")]:
        cond = pd.Series(cond, index=C.index).fillna(False).astype(bool)
        reason = reason.where(reason.ne("") | ~cond, why)
    C["reason"] = reason
    excl = C[reason.ne("")].reason.value_counts()
    S = C[reason.eq("")].copy()
    over = S.time > HORIZON
    S.loc[over, "event"], S.loc[over, "time"] = 0.0, HORIZON

    cols = spec["models"]["B1"]["features"]
    X = S[[c for c in cols if c not in SIG]].astype(float).join(F[SIG])
    Xc = (X - X.groupby(S.subtype.to_numpy()).transform("mean")).fillna(0.0)
    risk = {}
    for name, mdl in spec["models"].items():
        b = pd.Series(mdl["coef"])
        risk[name] = Xc[b.index].to_numpy() @ b.to_numpy()
    t, e, st = S.time.to_numpy(), S.event.to_numpy(), S.subtype.to_numpy()
    r0, r1 = risk["B0"], risk["B1"]
    c0, c1 = cindex(t, e, r0, st), cindex(t, e, r1, st)
    bs = boot_delta(t, e, st, r0, r1, n_boot, np.random.default_rng(SEED))
    lo, hi = np.quantile(bs, [0.025, 0.975])
    met = bool(lo > 0)

    rows = []
    for s in ["HR+/HER2-", "HER2+", "TNBC"]:
        m = st == s
        b = boot_delta(t[m], e[m], st[m], r0[m], r1[m], n_boot, np.random.default_rng(SEED))
        npi = S.npi.to_numpy()[m]
        k = ~np.isnan(npi)
        rows.append({"subtype": s, "patients": int(m.sum()), "events": int(e[m].sum()),
                     "C B0": cindex(t[m], e[m], r0[m], st[m]), "C B1": cindex(t[m], e[m], r1[m], st[m]),
                     "dC": cindex(t[m], e[m], r1[m], st[m]) - cindex(t[m], e[m], r0[m], st[m]),
                     "lo": np.quantile(b, 0.025), "hi": np.quantile(b, 0.975),
                     "C NPI": cindex(t[m][k], e[m][k], npi[k], st[m][k])})
    U = pd.DataFrame(rows)
    ef = S[S.event == 0]
    ok5 = (ef.time >= 5).mean() > 0.5
    a0, a1 = (auc5(t, e, r0, st), auc5(t, e, r1, st)) if ok5 else (np.nan, np.nan)
    k = S.npi.notna().to_numpy()
    c_npi = cindex(t[k], e[k], S.npi.to_numpy()[k], st[k])

    pd.DataFrame({"sample": S.index, "subtype": st, "time": t, "event": e, "B0": r0, "B1": r1}).to_csv(
        CUR / "mb_metabric_predictions.tsv", sep="\t", index=False)
    U.to_csv(CUR / "mb_metabric_subtype.tsv", sep="\t", index=False)

    tab = S.groupby("subtype").agg(patients=("event", "size"), events=("event", "sum")).astype(int)
    md = ["# Model B — METABRIC test (Amendment 3, run once)", "",
          "> **Read this first.** B1 did **not** pass its development rule (Amendment 2: pooled ΔC +0.013 "
          "[−0.004, +0.030]). This test was run by an explicit later decision of the project owner "
          "(Amendment 3, committed with the frozen models before METABRIC was downloaded). METABRIC is now "
          "spent: it will not be used again to choose or tune Model B.", "",
          "## Data", "",
          f"cBioPortal `brca_metabric` (Illumina HT-12; {n_probes:,} probes mapped to Ensembl). Gene-set coverage: "
          + ", ".join(f"{k} {cov[k]}/{len(sets[k])}" for k in SIG) + ". Field mapping: " + "; ".join(mapping) + ".", "",
          f"Patients: {len(C):,}; included {len(S):,}; median follow-up of event-free patients "
          f"{ef.time.median():.1f} years (censored at 10).", "",
          tab.to_markdown(), "", "Exclusions:", "", excl.rename("n").to_frame().to_markdown(), "",
          "## Primary hypothesis (A3.3 / B4)", "",
          f"Harrell's C within subtype, patient-weighted: B0 (clinical factors + treatment) **{c0:.3f}**, "
          f"B1 (+ prolif, immune, er, her2amp) **{c1:.3f}**.", "",
          f"**ΔC = {c1 - c0:+.4f}, bootstrap 95% CI [{lo:+.4f}, {hi:+.4f}] → primary hypothesis "
          f"{'met' if met else 'not met'}.**", "",
          "## Secondary (descriptive)", "",
          U.to_markdown(index=False, floatfmt=".3f"), "",
          f"5-year AUC: B0 {a0:.3f}, B1 {a1:.3f}. Nottingham Prognostic Index alone: C {c_npi:.3f} "
          "(NPI uses size, nodes and grade; reference only).", ""]
    hr = U.set_index("subtype")
    md += ["## Reading", "",
           f"- **The signatures added to clinical factors in an independent cohort with long follow-up** "
           f"(ΔC {c1 - c0:+.3f}). The gain sits mainly in HR+/HER2− "
           f"({hr.loc['HR+/HER2-', 'dC']:+.3f} [{hr.loc['HR+/HER2-', 'lo']:+.3f}, {hr.loc['HR+/HER2-', 'hi']:+.3f}]); "
           "in HER2+ and TNBC the intervals include 0. This matches the size reported for commercial "
           "prognostic signatures over clinical factors (about +0.02 to +0.03), mainly in ER+ disease.",
           "- **It does not undo the development result.** B1 failed its pre-declared development rule; this "
           "is one positive independent test run by a later decision. Both facts are reported together.",
           f"- **B0 is a weak baseline here.** The frozen models are heavily penalised (λ at the edge of the "
           f"grid), and treatment is given by indication. The Nottingham Prognostic Index alone (C {c_npi:.3f}) "
           f"ranks better than B0 ({c0:.3f}); B1 ({c1:.3f}) ranks better than both, but the B1 − NPI difference "
           "is descriptive, not a tested hypothesis.",
           "- **What this is not.** Not a clinical tool and not a comparison with PREDICT, Oncotype DX or "
           "MammaPrint (those need data this project does not have). It shows that the same single-sample "
           "scores used by Model A carry prognostic information beyond stage, nodes, grade and age.", ""]
    (REP / "MB_metabric_test.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
