"""P3.3: in-silico panel check (docs/P3_panel_protocol.md).

Usage:
    python -m coexpr.phase3.panel [--n-boot 2000]
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from coexpr.phase3 import develop as dv
from coexpr.phase3.cohorts import CUR, EXPR, OUT, ROOT
from coexpr.phase2.scorer import microarray_features
from coexpr.phase3.features import gene_sets

ABSENT_IMMUNE = {"CMKLR1", "CXCR6", "HLA-DQA1", "HLA-DRB1", "HLA-E", "NKG7", "PSMB10", "TIGIT"}
PANEL_SYM = {"her2amp": ["ERBB2", "GRB7"], "er": ["ESR1", "PGR", "GATA3", "FOXA1", "XBP1", "NAT1", "SLC39A6", "MAPT"]}
REF_SYM = ["ACTB", "TFRC", "VPS33B", "RPLP0", "CLTC", "GUSB", "PPIA", "UBC", "PIP4P1", "GAPDH", "TUBB"]  # PIP4P1 = TMEM55B


def panel_sets():
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t")
    s2e, e2s = dict(zip(u.symbol, u.ensembl_gene_id)), dict(zip(u.ensembl_gene_id, u.symbol))
    full = gene_sets()
    sets = {"prolif": full["prolif"], "immune": [g for g in full["immune"] if e2s.get(g) not in ABSENT_IMMUNE]}
    sets.update({k: [s2e[g] for g in v] for k, v in PANEL_SYM.items()})
    return sets, [s2e[g] for g in REF_SYM]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--rank", action="store_true", help="amendment 1: ranks over the codeset's endogenous genes")
    a = ap.parse_args()
    n, rank = a.n_boot, a.rank
    tag = "V2_panel_rank" if rank else "V2_panel"
    codeset = pd.read_csv(CUR / "p3_tryphaena_codeset.tsv", sep="\t")
    endo = codeset.loc[(codeset.GENE_CLASS == "ENDOGENOUS") & codeset.ensembl_gene_id.notna(), "ensembl_gene_id"].tolist()
    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    sets, ref = panel_sets()
    assert len(sets["immune"]) == 10, len(sets["immune"])
    out = []
    for c in sorted(S.cohort.unique()):
        X = pd.read_parquet(EXPR / f"{c}.parquet").astype(float)
        r = X.reindex(ref)
        nref = r.notna().all(axis=1).sum()
        if rank:
            F = microarray_features(X, endo, sets)
        else:
            base = r.mean(axis=0)
            F = pd.DataFrame({k: X.reindex(v).mean(axis=0) - base for k, v in sets.items()})
        F["n_ref"] = nref
        out.append(F)
    P = pd.concat(out)
    P.index = P.index.astype(str)
    P.to_parquet(OUT / ("features_panel_rank.parquet" if rank else "features_panel.parquet"))

    C, Fc = dv.load()
    T = pd.read_parquet(OUT / "features_v2.parquet").loc[C.index]
    Pp = P.loc[C.index, list(sets)]
    assert rank or (P.loc[C.index, "n_ref"] >= 8).all()
    Pc = Pp - Pp.groupby(C.stratum.to_numpy()).transform("mean")
    for f in ["her2amp", "er"]:
        Pc[f"{f}|HER2+"] = Pc[f] * (C.subtype == "HER2+").to_numpy()
    Fp = Fc.copy()
    for col in Pc.columns:
        Fp[col] = Pc[col]
    pred, _ = dv.loco(C, Fp, "V2", 3)
    L = pd.read_csv(CUR / "p3_loco_predictions.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[C.index]
    L[tag] = pred
    L.to_csv(CUR / "p3_loco_predictions.tsv", sep="\t")

    agree = []
    for k in sorted(C.cohort.unique()):
        i = C.index[C.cohort == k]
        agree.append({"cohort": k, "n": len(i), **{f"r_{f}": np.corrcoef(T.loc[i, f], Pp.loc[i, f])[0, 1] for f in sets},
                      "r_score": np.corrcoef(L.loc[i, "V2"], L.loc[i, tag])[0, 1]})
    A = pd.DataFrame(agree)
    h = (C.subtype == "HER2+").to_numpy()
    D = pd.DataFrame([{"comparison": "panel - transcriptome, overall", **dv.delta(C, L.V2, L[tag], n)},
                      {"comparison": "panel - transcriptome, HER2+", **dv.delta(C, L.V2, L[tag], n, h)}])
    med = A.r_score.median()
    ok_auc = all((abs(r.estimate) <= 0.01 or r.estimate > 0) and r.ci_low > -0.02 for r in D.itertuples())
    verdict = "PASS" if (med >= 0.95 or ok_auc) else "FAIL"
    sfx = "_rank" if rank else ""
    A.to_csv(CUR / f"p3_panel_agreement{sfx}.tsv", sep="\t", index=False)
    D.to_csv(CUR / f"p3_panel_comparison{sfx}.tsv", sep="\t", index=False)
    title = "attempt 2 (amendment 1): ranks over the codeset" if rank else "attempt 1: delta-Ct normalisation"
    md = [f"# P3.3 — in-silico panel check, {title}", "", "Protocol: `docs/P3_panel_protocol.md`.", "",
          f"**{verdict}.** Median per-cohort correlation of the panel and transcriptome model scores: {med:.3f}; "
          f"AUROC difference overall {D.estimate[0]:+.4f} [{D.ci_low[0]:+.4f}, {D.ci_high[0]:+.4f}], "
          f"HER2+ {D.estimate[1]:+.4f} [{D.ci_low[1]:+.4f}, {D.ci_high[1]:+.4f}].", "",
          "## Discrimination (V2 form, leave-one-cohort-out)", "", D.to_markdown(index=False, floatfmt=".4f"), "",
          "## Agreement per cohort (Pearson r)", "", A.to_markdown(index=False, floatfmt=".3f"), "",
          "Panel: 31 model genes on the TRYPHAENA codeset (prolif 11, immune 10, her2amp 2, er 8) and its 11 reference genes."]
    (ROOT / "docs" / "reports" / f"P3_panel{sfx}.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:6])); print(A.round(3).to_string())


if __name__ == "__main__":
    main()
