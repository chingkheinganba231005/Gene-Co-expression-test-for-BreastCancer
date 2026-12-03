"""O12 / P2: freeze Model A (C1 deployed; C2 kept for the secondary module test) as JSON + model card.

Usage:
    python -m coexpr.phase2.freeze
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.evaluate.microarray import _collapse  # noqa: F401  (documented dependency of the microarray path)
from coexpr.phase2 import develop as D
from coexpr.phase2.cohorts import read_annot, read_matrix, to_genes  # noqa: F401
from coexpr.phase2.scorer import FrozenModel

ROOT = Path(__file__).resolve().parents[3]
FROZEN = ROOT / "frozen" / "model_A_v1"


def spec_for(form: str, C: pd.DataFrame, F: pd.DataFrame, tau: float) -> dict:
    X = D.design(C, F, form)
    c = D.tune(C, X, C.index)
    m = D.Model().fit(X, C, C.stratum, C.label.to_numpy(), c)
    feats = D.CANDS[form][0]
    assert not D.CANDS[form][1], "frozen forms have shared slopes"
    core = pd.Series(m.lp(X, C), index=C.index)
    defn = json.loads((ROOT / "data/processed/features/all/definition.json").read_text())
    sets = {**defn["baselines"], **{f"hub_{k}": v for k, v in defn["hub_sets"].items()}}
    uni = ROOT / "data/curation/gene_universe_A.tsv"
    centres = {}
    for (plat, s), g in F.groupby([C.platform, C.subtype]):
        centres.setdefault(plat, {})[s] = g[feats].mean().to_dict()
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    return {
        "model": "Model A: residual disease after neoadjuvant chemotherapy (label 1) vs pCR (0)",
        "version": "A_v1", "form": form, "created": dt.date.today().isoformat(), "code_commit": commit,
        "features": feats, "coef": dict(zip(m.cols, m.w.tolist())),
        "cov_coef": dict(zip(D.COVS, m.b_cov.tolist())), "C": c,
        "subtype_intercepts": {s: float(np.mean([v for st, v in m.b_strata.items() if st.endswith("|" + s)]))
                               for s in D.SUBS},
        "tau": tau,
        "centres": centres,
        "subtype_centres": {s: g[feats].mean().to_dict() for s, g in F.groupby(C.subtype)},
        "training_core": {s: sorted(core[C.subtype == s].tolist()) for s in D.SUBS},
        "gene_sets": {k: v for k, v in sets.items() if k in feats},
        "universe_file": str(uni.relative_to(ROOT)),
        "universe_sha256": hashlib.sha256(uni.read_bytes()).hexdigest(),
        "input_types": {"rnaseq_counts": "gene counts (Ensembl), length-normalised and length-trend-removed ranks",
                        "rnaseq_log2": "log2 abundance -> 2^x, sample minimum = unexpressed, then as counts",
                        "microarray_log2": "log2 gene-level intensities, ranks over universe genes present"},
        "training": {"patients": int(len(C)), "cohorts": int(C.cohort.nunique()),
                     "platforms": sorted(C.platform.unique().tolist())},
    }


def verify(fm: FrozenModel, C: pd.DataFrame, F: pd.DataFrame) -> list[str]:
    """The frozen scorer must reproduce the training features from raw inputs, one sample at a time."""
    out = []
    rng = np.random.default_rng(7)
    smp = pd.read_csv(ROOT / "data/curation/samples_A.tsv", sep="\t").set_index("gsm")
    rs = C[C.platform == "RNA-seq"]
    worst = 0.0
    for g in rng.choice(rs.index.to_numpy(), 20, replace=False):
        gse = smp.gse.loc[g]
        x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet")[[g]]
        f = fm.compute_features(x, "rnaseq_counts")
        worst = max(worst, float((f.loc[g, fm.features] - F.loc[g, fm.features]).abs().max()))
    out.append(f"RNA-seq counts path, 20 samples scored alone: max |feature difference| = {worst:.2e}")
    # the log2 path (used for BrighTNess) on the same samples given as log2(count + 1)
    diffs = []
    for g in rng.choice(rs.index.to_numpy(), 20, replace=False):
        x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{smp.gse.loc[g]}.parquet")[[g]]
        f = fm.compute_features(np.log2(x.round() + 1), "rnaseq_log2")
        diffs.append((f.loc[g, fm.features] - F.loc[g, fm.features]).abs().max())
    out.append(f"RNA-seq log2 path on the same kind of samples given as log2(count + 1): max |feature difference| = "
               f"{max(diffs):.3f} (feature SD ≈ {F[fm.features].std().mean():.3f})")
    from coexpr.curation.gene_mapping import GeneMapper
    path = ROOT / "data/raw/microarray/p2/GSE32646_series_matrix.txt.gz"
    genes = to_genes(read_matrix(path), "GPL570", GeneMapper())
    ids = C.index[C.cohort == "GSE32646"][:20]
    worst = 0.0
    for g in ids:
        f = fm.compute_features(genes[[g]], "microarray_log2")
        worst = max(worst, float((f.loc[g, fm.features] - F.loc[g, fm.features]).abs().max()))
    out.append(f"Microarray path (GSE32646), 20 samples scored alone: max |feature difference| = {worst:.2e}")
    return out


def main() -> None:
    C, F = D.load()
    cal = pd.read_csv(D.CUR / "p2_calibration.tsv", sep="\t")
    w = 1 / cal.intercept_se ** 2
    mu = (w * cal.calib_intercept).sum() / w.sum()
    q = (w * (cal.calib_intercept - mu) ** 2).sum()
    tau = float(np.sqrt(max(0.0, (q - (len(cal) - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))))
    FROZEN.mkdir(parents=True, exist_ok=True)
    specs = {}
    for form in ("C1", "C2"):
        specs[form] = spec_for(form, C, F, tau)
        (FROZEN / f"{form}.json").write_text(json.dumps(specs[form], indent=1))
        print(form, "frozen, C =", specs[form]["C"], flush=True)
    checks = verify(FrozenModel(specs["C1"]), C, F)
    print("\n".join(checks))
    write_card(specs["C1"], checks, C)


def write_card(spec: dict, checks: list[str], C: pd.DataFrame) -> None:
    S = pd.read_csv(D.CUR / "p2_strata.tsv", sep="\t")
    comp = pd.read_csv(D.CUR / "p2_comparisons.tsv", sep="\t").set_index("comparison")
    by_sub = []
    P = pd.read_csv(D.CUR / "p2_loco_predictions.tsv", sep="\t", index_col=0)
    for s, g in P.groupby("subtype"):
        by_sub.append({"subtype": s, "patients": len(g), "residual_disease": int(g.label.sum()),
                       "AUROC within cohort": round(D.ws(g.label, g.C1, g.stratum), 3)})
    clin = pd.read_csv(D.CUR / "p2_clinical_comparisons.tsv", sep="\t").set_index("comparison")
    k = clin.loc["C1 vs K2 (expression alone vs clinical alone)"]
    coef = pd.DataFrame({"input": list(spec["coef"]) + list(spec["cov_coef"]),
                         "log-odds of residual disease per unit": list(spec["coef"].values()) +
                         list(spec["cov_coef"].values())}).round(3)
    md = ["# Model card — Model A v1 (frozen)", "",
          "> Research use only. Not a medical device; not for diagnosis or treatment decisions.", "",
          "## Intended use", "",
          "Estimate, from the gene expression of a **pre-treatment breast tumour biopsy**, the chance of "
          "**residual disease** (vs pathologic complete response) after neoadjuvant anthracycline- and/or "
          "taxane-based chemotherapy (± platinum, ± anti-HER2), for research.", "",
          "## Inputs", "",
          "- Gene-level expression of one sample: RNA-seq counts, RNA-seq log2 abundance, or microarray log2 "
          "intensities (Ensembl IDs).",
          "- Clinical subtype (HR+/HER2−, HER2+, TNBC); platform; whether a taxane and (HER2+) anti-HER2 therapy are planned.", "",
          "## Model", "",
          f"Logistic model on two single-sample signature scores — PAM50 proliferation (11 genes) and T-cell-inflamed "
          f"immune (18 genes) — with subtype and treatment terms (form **{spec['form']}**, L2 penalty C = {spec['C']:g}). "
          "Scores are within-sample rank statistics, so each patient is scored alone. Co-expression module scores "
          "were tested as additional inputs and did not improve discrimination; they are used for quality "
          "control and explanation, not for the score.", "",
          coef.to_markdown(index=False), "",
          "## Outputs", "",
          "- Probability of residual disease, with a site interval (±1.96 τ on the logit scale, "
          f"τ = {spec['tau']:.2f}: outcome rates vary between hospitals).",
          "- Percentile among training patients of the same subtype (the most transportable output).", "",
          "## Development data and performance", "",
          f"{spec['training']['patients']} patients, {spec['training']['cohorts']} public cohorts, platforms: "
          f"{', '.join(spec['training']['platforms'])}. Leave-one-cohort-out AUROC within cohort × subtype "
          f"= {comp.loc['C2 vs C1 (primary)', 'base']:.3f}.", "",
          pd.DataFrame(by_sub).to_markdown(index=False), "",
          f"Expression vs routine clinical factors (T, N, grade, age; 8 cohorts): expression alone "
          f"{k.new:.3f} vs clinical alone {k.base:.3f} (Δ {k.estimate:+.3f} [{k.ci_low:+.3f}, {k.ci_high:+.3f}]).", "",
          "## Not yet known", "",
          "Performance on the two locked, independent cohorts (GSE164458 BrighTNess, GSE41998); see "
          "`docs/P2_locked_test_protocol.md`.", "",
          "## Limitations", "",
          "- Modest discrimination (AUROC ≈ 0.68; ≈ 0.61 within TNBC). Not suitable for individual treatment decisions.",
          "- Absolute probabilities depend on the site; calibration varies between cohorts (τ above).",
          "- pCR definitions differ between cohorts (one uses breast-only response).",
          "- Trained on public cohorts, mostly North American and European; few Asian patients (one Japanese cohort).", "",
          "## Reproducibility", "",
          f"Frozen file `frozen/model_A_v1/{spec['form']}.json`, code commit `{spec['code_commit'][:10]}`, "
          f"gene universe SHA-256 `{spec['universe_sha256'][:16]}…`.", "",
          *[f"- {c}" for c in checks], ""]
    (ROOT / "docs" / "model_card_A_v1.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
