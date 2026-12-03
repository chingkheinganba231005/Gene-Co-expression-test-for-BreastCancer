"""Frozen v1 gate for the app (docs/A_v1_gate_protocol.md).

    python -m coexpr.app.gate
"""
from __future__ import annotations

import datetime as dt
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.covariance import LedoitWolf

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.drugs.o11 import development_clinical, iter_expression
from coexpr.features.extract import representation
from coexpr.phase2.scorer import PLATFORM_ALIAS, FrozenModel, log2_to_counts_like

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
FROZEN = ROOT / "frozen" / "model_A_v1"
OOD_Q, COH_Q, EXPR_Q = 0.95, 0.05, 0.01


def ranks(X: pd.DataFrame, kind: str, universe: list[str]) -> pd.DataFrame:
    """Within-sample ranks in (0, 1] on the universe (microarray: NaN where the gene is absent)."""
    if kind == "microarray_log2":
        Y = X.loc[X.index.intersection(universe)]
        return (Y.rank(axis=0) / Y.notna().sum(axis=0)).reindex(universe)
    R, _ = representation(log2_to_counts_like(X) if kind == "rnaseq_log2" else X, universe, "counts")
    return R


def coherence(R: pd.DataFrame, cohdef: dict) -> pd.DataFrame:
    out = {}
    for m, c in cohdef.items():
        z = (R.reindex(c["genes"]).to_numpy() - np.array(c["mu"])[:, None]) / np.array(c["sigma"])[:, None]
        w = np.array(c["w"])[:, None]
        a = np.nansum(w * z, axis=0)
        out[f"coh_{m}"] = a ** 2 / np.nansum(z ** 2, axis=0)
    return pd.DataFrame(out, index=R.columns)


def expressed(X: pd.DataFrame, kind: str, universe: list[str]) -> pd.Series:
    if kind == "microarray_log2":
        return pd.Series(np.nan, index=X.columns)
    x = log2_to_counts_like(X) if kind == "rnaseq_log2" else X
    return (x.reindex(universe).fillna(0) > 0).sum(axis=0).astype(float)


def centres(F: pd.DataFrame, plat: pd.Series, sub: pd.Series):
    pc = {(p, s): g.mean().to_numpy() for (p, s), g in F.groupby([plat, sub])}
    sc = {s: g.mean().to_numpy() for s, g in F.groupby(sub)}
    return pc, sc


def centred(F, plat, sub, pc, sc) -> np.ndarray:
    return F.to_numpy() - np.stack([pc.get((p, s), sc[s]) for p, s in zip(plat, sub)])


def d2(Z: np.ndarray, prec: np.ndarray) -> np.ndarray:
    return np.einsum("ij,jk,ik->i", Z, prec, Z)


def main() -> None:
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    cohdef = json.loads((ROOT / "data/processed/features/all/definition.json").read_text())["coherence"]
    c2 = FrozenModel.load(FROZEN / "C2.json")
    clin = development_clinical()
    rows = []
    for cohort, kind, X in iter_expression(clin, GeneMapper()):
        F = c2.compute_features(X, kind)[c2.features]
        C = coherence(ranks(X, kind, universe), cohdef)
        rows.append(F.join(C).assign(expressed=expressed(X, kind, universe), input_type=kind))
    D = clin.join(pd.concat(rows), how="inner")
    assert len(D) == len(clin)
    D["ref_platform"] = D.platform.map(lambda p: PLATFORM_ALIAS.get(p, p))
    D["coh_median"] = D[[f"coh_{m}" for m in cohdef]].median(axis=1)
    feats = c2.features
    F, plat, sub = D[feats], D.ref_platform, D.subtype

    # G2: leave-one-cohort-out reference distances
    loco = pd.Series(np.nan, index=D.index)
    for c in D.cohort.unique():
        m = (D.cohort == c).to_numpy()
        pc, sc = centres(F[~m], plat[~m], sub[~m])
        Zo = centred(F[~m], plat[~m], sub[~m], pc, sc)
        prec = LedoitWolf().fit(Zo).precision_
        loco[m] = d2(centred(F[m], plat[m], sub[m], pc, sc), prec)
    ood_thr = float(np.quantile(loco, OOD_Q))
    pc, sc = centres(F, plat, sub)
    prec = LedoitWolf().fit(centred(F, plat, sub, pc, sc)).precision_
    D["ood_d2"] = d2(centred(F, plat, sub, pc, sc), prec)
    D["ood_d2_loco"] = loco
    # G3 and G1b
    coh_thr = {p: float(np.quantile(g, COH_Q)) for p, g in D.groupby("ref_platform").coh_median}
    expr_min = float(np.quantile(D.expressed[D.input_type == "rnaseq_counts"], EXPR_Q))

    def reasons(d2col):
        r = pd.Series("", index=D.index)
        r[(D.input_type != "microarray_log2") & (D.expressed < expr_min)] = "too few genes detected"
        r[(r == "") & (D[d2col] > ood_thr)] = "unlike the training samples"
        r[(r == "") & (D.coh_median < D.ref_platform.map(coh_thr))] = "module structure lost"
        return r
    D["withheld_deployed"] = reasons("ood_d2")
    D["withheld_loco"] = reasons("ood_d2_loco")
    D.to_csv(CUR / "a_v1_gate.tsv", sep="\t")

    spec = {"version": "A_v1-gate", "created": dt.date.today().isoformat(), "protocol": "docs/A_v1_gate_protocol.md",
            "features": feats, "platform_alias": PLATFORM_ALIAS,
            "centres": {p: {s: pc[(p, s)].tolist() for (pp, s) in pc if pp == p} for p in sorted(plat.unique())},
            "subtype_centres": {s: v.tolist() for s, v in sc.items()},
            "precision": prec.tolist(), "ood_threshold": ood_thr,
            "coherence_threshold": coh_thr, "coherence_definition": "data/processed/features/all/definition.json",
            "min_expressed_genes": expr_min, "patients": int(len(D)), "cohorts": int(D.cohort.nunique()),
            "reasons": {"too few genes detected": "The sample measures too few genes to score reliably.",
                        "unlike the training samples": "The sample's profile is unlike any training sample.",
                        "module structure lost": "Gene programmes lose their usual co-expression, as in degraded RNA."}}
    (FROZEN / "gate.json").write_text(json.dumps(spec, indent=1))
    write_report(D, spec)


def write_report(D: pd.DataFrame, spec: dict) -> None:
    def rate(col):
        g = D.assign(w=D[col] != "").groupby(["platform", "cohort"])
        return g.w.agg(patients="size", withheld="mean")
    T = rate("withheld_loco").rename(columns={"withheld": "withheld_LOCO"}).join(
        rate("withheld_deployed")[["withheld"]].rename(columns={"withheld": "withheld_deployed"})).reset_index()
    why = pd.crosstab(D.cohort, D.withheld_loco.replace("", "shown"))
    oc = []
    lab = pd.concat([pd.read_csv(CUR / "p2_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample").label,
                     *[pd.read_csv(ROOT / f"data/processed/phase2/locked/{n}_clinical.tsv", sep="\t", index_col=0).label
                       for n in ("GSE164458", "GSE41998")]])
    lab = lab[~lab.index.duplicated()].reindex(D.index)
    for k, g in D.assign(label=lab).groupby(D.withheld_loco != ""):
        oc.append({"group": "withheld" if k else "shown", "patients": len(g), "residual_disease_rate": g.label.mean()})
    md = ["# Model A v1 — frozen gate", "",
          f"Protocol `docs/A_v1_gate_protocol.md` (committed before fitting). {spec['patients']} development patients, "
          f"{spec['cohorts']} cohorts. Frozen as `frozen/model_A_v1/gate.json`.", "",
          f"- G1b minimum expressed universe genes (RNA-seq): {spec['min_expressed_genes']:.0f}",
          f"- G2 OOD threshold (95th percentile of leave-one-cohort-out d²): {spec['ood_threshold']:.2f}",
          "- G3 coherence thresholds (5th percentile per platform): " +
          ", ".join(f"{p} {v:.3f}" for p, v in spec["coherence_threshold"].items()), "",
          "## Withheld rate by cohort", "",
          "`withheld_LOCO`: the OOD distance computed with the cohort left out of the gate's reference (the honest rate "
          "for a new hospital). `withheld_deployed`: with the frozen gate, whose reference includes the cohort.", "",
          T.round(3).to_markdown(index=False), "", "## Reasons (LOCO)", "", why.to_markdown(), "",
          "## Outcome rate of withheld vs shown patients (descriptive, no claim)", "",
          pd.DataFrame(oc).round(3).to_markdown(index=False), ""]
    (ROOT / "docs" / "reports" / "A_v1_gate.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
