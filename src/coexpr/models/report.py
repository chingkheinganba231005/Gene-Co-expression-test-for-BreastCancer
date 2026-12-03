"""O8 report: fitting diagnostics only (no discrimination/calibration on real labels)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data" / "processed" / "models"
NET = ROOT / "data" / "processed" / "o5_centered"
MATCH_JACCARD = 0.3


def _symbols() -> dict:
    e = pd.read_csv(ROOT / "data" / "reference" / "ensembl116_genes.tsv", sep="\t", dtype=str)
    return dict(zip(e.gene_id, e.gene_name))


def _fold_to_final(fold: str) -> dict:
    """fold module 'Mk' -> final module 'Mj' if best Jaccard >= MATCH_JACCARD."""
    final = pd.read_csv(NET / "all" / "result" / "modules.tsv", sep="\t")
    fm = {m: set(final.ensembl_gene_id[final.module == m]) for m in set(final.module) - {0}}
    mods = pd.read_csv(NET / fold / "result" / "modules.tsv", sep="\t")
    out = {}
    for m in set(mods.module) - {0}:
        g = set(mods.ensembl_gene_id[mods.module == m])
        j = {k: len(g & v) / len(g | v) for k, v in fm.items()}
        best = max(j, key=j.get)
        if j[best] >= MATCH_JACCARD:
            out[f"M{m}"] = f"M{best}"
    return out


def write_report(folds, fits_info, tunes: pd.DataFrame, perm: pd.DataFrame) -> None:
    sym = _symbols()
    labels = pd.read_csv(ROOT / "data" / "curation" / "module_annotation_A.tsv", sep="\t").set_index("module")
    md = ["# O8 — models (fitting diagnostics)", "",
          "Protocol: `docs/O8_model_protocol.md` (pre-declared). As declared, this report contains "
          "**no discrimination or calibration metric on real labels**; those are computed in O10.", ""]

    # hyperparameters
    rows = []
    for fold, rung, model, fit in fits_info:
        r = {"fold": fold, "rung": rung, "model": model, "n_features": len(fit.cols)}
        if model == "enet":
            r.update(l1_ratio=fit.hp["l1_ratio"], C=f"{fit.hp['C']:.3g}",
                     nonzero=int((np.abs(fit.est.coef_[0]) > 1e-10).sum()), converged=fit.converged)
        else:
            r.update(max_depth=fit.hp["max_depth"], n_estimators=fit.hp["n_estimators"])
        rows.append(r)
    H = pd.DataFrame(rows)
    md += ["## Chosen hyperparameters (inner leave-one-study-out, log-loss)", "",
           "### Elastic net", "", H[H.model == "enet"].drop(columns=["model", "max_depth", "n_estimators"],
                                                            errors="ignore").to_markdown(index=False), "",
           "### XGBoost", "", H[H.model == "xgb"][["fold", "rung", "n_features", "max_depth", "n_estimators"]]
           .to_markdown(index=False), ""]
    n_bad = int((~H[H.model == "enet"].converged.astype(bool)).sum())
    md += [f"Elastic-net fits that did not converge: {n_bad}.", ""]

    # deployment coefficients
    md += ["## Deployment elastic-net coefficients (`all` fit, per SD of each feature)", "",
           "Positive = higher probability of residual disease. Subtype coefficients are per SD of the "
           "dummy (TNBC reference). Module labels from O6.", ""]
    for fold, rung, model, fit in fits_info:
        if fold != "all" or model != "enet":
            continue
        coef = pd.Series(fit.est.coef_[0], index=fit.cols)
        for c in coef.index:
            if c.startswith("sub_"):
                coef[c] *= 10.0
        t = coef.rename("coef").to_frame()
        t["module_label"] = [labels.label.get(c.split("_", 1)[1], "") if c.startswith(("hub_", "coh_")) else ""
                             for c in t.index]
        t.index = [(f"pair {sym.get(c.split('|')[1], c.split('|')[1])} > {sym.get(c.split('|')[2], c.split('|')[2])}"
                    if c.startswith("pair|") else c) for c in t.index]
        t = t.assign(coef=t.coef.round(3))
        md += [f"### {rung} (C = {fit.hp['C']:.3g}, l1_ratio = {fit.hp['l1_ratio']})", "",
               t.to_markdown(), ""]

    # pairs
    rows = []
    for fold, rung, model, fit in fits_info:
        if rung != "R3" or model != "enet":
            continue
        mod_of = {g: m for m, v in folds[fold].defn.hub_sets.items() for g in v}
        for a, b in fit.pairs:
            rows.append({"fold": fold, "pair": f"{sym.get(a, a)} > {sym.get(b, b)}",
                         "modules": f"{mod_of[a]}–{mod_of[b]}"})
    Pp = pd.DataFrame(rows)
    md += ["## Selected k-TSP hub pairs (outer training sets)", "",
           "Module numbers are fold-specific (see O7 §6 for their match to the final modules).", ""]
    for fold, d in Pp.groupby("fold", sort=False):
        md += [f"**{fold}:** " + "; ".join(f"{p} ({m})" for p, m in zip(d.pair, d.modules)), ""]

    # sign agreement for module hub scores (R2 enet)
    rows = []
    allfit = {(f, r, m): fit for f, r, m, fit in fits_info}
    for k in labels.index:
        r = {"final_module": k, "label": labels.label[k]}
        signs = []
        for fold in [f for f in folds if f != "all"] + ["all"]:
            fit = allfit[(fold, "R2", "enet")]
            coef = pd.Series(fit.est.coef_[0], index=fit.cols)
            if fold == "all":
                fm = k
            else:
                inv = {v: kk for kk, v in _fold_to_final(fold).items()}
                fm = inv.get(k)
            v = coef.get(f"hub_{fm}") if fm else None
            r[fold] = "—" if v is None else f"{v:+.2f}"
            if v is not None and abs(v) > 1e-10:
                signs.append(np.sign(v))
        r["sign_agreement"] = (f"{max(signs.count(1), signs.count(-1))}/{len(signs)}" if signs else "all zero")
        rows.append(r)
    md += ["## Stability of module coefficients across folds (R2 elastic net)", "",
           f"Fold modules are matched to final modules when Jaccard ≥ {MATCH_JACCARD}; "
           "`—` = no matching module in that fold; `+0.00` = matched but shrunk to zero. "
           "Agreement counts only non-zero coefficients.", "",
           pd.DataFrame(rows).to_markdown(index=False), ""]

    # mean |contribution| per group, out-of-fold; fold modules renamed to matched final modules
    maps = {f: _fold_to_final(f) for f in folds if f != "all"}
    rows = []
    for rung in ("R1", "R2", "R3"):
        for model in ("enet", "xgb"):
            C = pd.read_parquet(OUT / f"contributions_{rung}_{model}.parquet")
            C = C[C.fold != "all"]
            parts = []
            for fold, d in C.groupby("fold"):
                d = d.drop(columns=["fold", "baseline_logit"]).dropna(axis=1, how="all")
                ren = {c: (f"{maps[fold][c]} {labels.label[maps[fold][c]][:22]}" if c in maps[fold]
                           else ("unmatched module" if c.startswith("M") else c)) for c in d.columns}
                parts.append(d.abs().T.groupby(ren).sum().T)   # |contribution| summed within group
            m = pd.concat(parts).fillna(0).mean().sort_values(ascending=False)
            rows.append({"rung": rung, "model": model,
                         "top groups by mean |logit contribution| (held-out patients)":
                             ", ".join(f"{g} {v:.2f}" for g, v in m.head(6).items())})
    md += ["## Explanation summary", "", pd.DataFrame(rows).to_markdown(index=False), "",
           f"Fold-specific modules are named by their matched final module (Jaccard ≥ {MATCH_JACCARD}); "
           "others are pooled as `unmatched module`. Absolute contributions are summed within a group, "
           "then averaged over held-out patients.", ""]

    # leak check (protocol Amendment 1)
    cols = ["auroc_within_study_x_subtype", "auroc_within_subtype", "auroc_pooled"]
    s_ = perm.groupby("model")[cols].agg(["mean", "std", "min", "max"]).round(3)
    s_.columns = [f"{a.replace('auroc_', '')} {b}" for a, b in s_.columns]
    md += ["## Leak check: labels permuted within study × subtype (R3, full nested pipeline)", "",
           "Protocol Amendment 1. **Within study × subtype** is the leak test (expected 0.5). "
           "**Within subtype** (pooled across studies, the form of the O10 primary metric) and "
           "**pooled** keep the subtype and study outcome-rate structure, so their null differs from 0.5 "
           "without any leak. Within subtype it falls *below* 0.5: with no study term, a held-out study "
           "with a high residual-disease rate is predicted by a model trained on lower-rate studies, so "
           "pooled out-of-fold predictions are anti-correlated with study outcome rates. This value is "
           "the permutation null carried into O10.", "",
           s_.T.to_markdown(), ""]
    (ROOT / "docs" / "reports" / "O8_models.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))
