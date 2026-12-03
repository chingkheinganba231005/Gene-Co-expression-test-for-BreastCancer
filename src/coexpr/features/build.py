"""O7: fit per-fold feature definitions, score samples, run label-blind checks.

Outputs (data/processed/features/<fold>/): definition.json, features.parquet, hub_ranks.parquet,
samples.tsv (gsm, gse, set). Report: docs/reports/O7_features.md. Never reads outcome labels.

Usage:
    python -m coexpr.features.build [o5_centered]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.features.extract import (IMMUNE, PROLIFERATION, FeatureDefinition, fit_definition,
                                     representation, transform)

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
OUT = ROOT / "data" / "processed" / "features"
SCALING = "GSE163882"


def load_samples() -> pd.DataFrame:
    s = pd.read_csv(CUR / "samples_A.tsv", sep="\t")
    keep = ((s.role == "train") & s.include) | (s.role == "quarantine") | \
           ((s.gse == SCALING) & s.include)
    s = s[keep].copy()  # NOTE: the label column is dropped here and never used in O7
    return s.drop(columns=["label"])


def counts_types() -> dict[str, str]:
    cfg = yaml.safe_load((ROOT / "config" / "model_a_studies.yaml").read_text())
    return {gse: st.get("counts_type", "counts") for gse, st in cfg["studies"].items()}


def study_reps(s: pd.DataFrame, universe: list[str]) -> tuple[dict, dict]:
    ctype = counts_types()
    reps, missing = {}, {}
    (OUT / "representation").mkdir(parents=True, exist_ok=True)
    for gse, d in s.groupby("gse"):
        x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet")[d.gsm.tolist()]
        reps[gse], missing[gse] = representation(x, universe, ctype.get(gse, "counts"))
        reps[gse].to_parquet(OUT / "representation" / f"{gse}.parquet")
    return reps, missing


def eta2(x: pd.Series, g: pd.Series) -> float:
    tot = ((x - x.mean()) ** 2).sum()
    return float(sum(len(v) * (v.mean() - x.mean()) ** 2 for _, v in x.groupby(g)) / tot) if tot else np.nan


def main() -> None:
    net = sys.argv[1] if len(sys.argv) > 1 else "o5_centered"
    net_root = ROOT / "data" / "processed" / net
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    mapper = GeneMapper()
    baselines = {"prolif": [mapper.map_symbol(g)[0] for g in PROLIFERATION],
                 "immune": [mapper.map_symbol(g)[0] for g in IMMUNE]}
    assert all(g in set(universe) for v in baselines.values() for g in v)

    s = load_samples()
    reps, missing = study_reps(s, universe)
    subtype = s.set_index("gsm").subtype
    train_studies = sorted(s[s.role == "train"].gse.unique())
    folds = {f"lodo_{g}": [x for x in train_studies if x != g] for g in train_studies}
    folds["all"] = train_studies

    rep_all = pd.concat(reps.values(), axis=1)
    lines, defs, feats = [], {}, {}
    for fold, members in folds.items():
        tr = s[(s.role == "train") & s.gse.isin(members)]
        fit_reps = {g: reps[g][tr.gsm[tr.gse == g]] for g in members}
        defn = fit_definition(fold, net_root / fold / "result", fit_reps, subtype, universe, baselines)
        d = OUT / fold
        d.mkdir(parents=True, exist_ok=True)
        defn.save(d / "definition.json")
        F, H = transform(defn, rep_all[s.gsm])
        F.to_parquet(d / "features.parquet")
        H.to_parquet(d / "hub_ranks.parquet")
        sset = np.where(s.role == "quarantine", "quarantine",
                        np.where(s.gse == SCALING, "scaling_ablation",
                                 np.where(s.gse.isin(members), "in_fold", "held_out")))
        smp = s[["gsm", "gse", "subtype"]].assign(set=sset)
        smp.to_csv(d / "samples.tsv", sep="\t", index=False)
        defs[fold], feats[fold] = defn, (F, smp)
        print(f"{fold}: {len(defn.hub_sets)} modules, {F.shape[1]} features, "
              f"{len(defn.hub_pairs())} candidate hub pairs", flush=True)

    write_report(net_root, s, reps, missing, defs, feats, folds, universe)


# ------------------------------------------------------------------ checks + report
def write_report(net_root, s, reps, missing, defs, feats, folds, universe) -> None:
    md = ["# O7 — features (label-blind checks)", "",
          "Protocol: `docs/O7_feature_protocol.md` (pre-declared). No outcome label was read.", ""]

    # 0. coverage
    rows = []
    for gse, miss in missing.items():
        used = {g for d in defs.values() for v in d.coherence.values() for g in v["genes"]} | \
               {g for d in defs.values() for v in list(d.hub_sets.values()) + list(d.baselines.values()) for g in v}
        rows.append({"study": gse, "samples": reps[gse].shape[1], "universe_genes_missing": len(miss),
                     "missing_among_feature_genes": len(set(miss) & used)})
    md += ["## Coverage", "", pd.DataFrame(rows).to_markdown(index=False), ""]
    det = []
    for gse, miss in missing.items():
        miss = set(miss)
        if not miss:
            continue
        d = defs["all"]
        for name, genes in [(f"hub_{m}", v) for m, v in d.hub_sets.items()] + \
                           [(f"coh_{m}", v["genes"]) for m, v in d.coherence.items()] + list(d.baselines.items()):
            k = len(miss & set(genes))
            if k:
                det.append({"study": gse, "feature (`all` fold)": name, "genes_missing": k,
                            "set_size": len(genes)})
    if det:
        md += ["Missing genes are scored as unexpressed. Affected `all`-fold features:", "",
               pd.DataFrame(det).to_markdown(index=False), ""]

    # 1. single-sample guarantee
    defn = defs["all"]
    F, smp = feats["all"]
    rng = np.random.default_rng(7)
    pick = rng.choice(smp.gsm.to_numpy(), 40, replace=False)
    rep_all = pd.concat(reps.values(), axis=1)
    worst = 0.0
    for g in pick:
        gse = smp.set_index("gsm").gse[g]
        x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet")[[g]]
        r1, _ = representation(x, universe, counts_types().get(gse, "counts"))
        f1, _ = transform(defn, r1)
        worst = max(worst, float((f1.loc[g] - F.loc[g]).abs().max()),
                    float((r1[g] - rep_all[g]).abs().max()))
    md += ["## 1. Single-sample guarantee", "",
           f"40 random samples recomputed alone from raw counts: max |difference| vs batch = {worst:.2e} "
           f"({'PASS' if worst < 1e-9 else 'FAIL'}).", ""]
    old = ROOT / "data" / "processed" / "representation"
    diffs = [float((pd.read_parquet(old / f"{g}.parquet") - reps[g][pd.read_parquet(old / f"{g}.parquet").columns])
                   .abs().max().max()) for g in folds["all"] if (old / f"{g}.parquet").exists()]
    md += [f"Representation identical to the one the O5 networks were built from: max |diff| = "
           f"{max(diffs):.2e}.", ""]

    # 2. hub score vs eigengene
    rows = []
    sub_all = s.set_index("gsm").subtype
    for fold, members in folds.items():
        Ff, _ = feats[fold]
        for gse in members:
            me = pd.read_csv(net_root / fold / "result" / f"eigengenes_{gse}.tsv", sep="\t", index_col=0)
            for m in defs[fold].hub_sets:
                h = Ff.loc[me.index, f"hub_{m}"]
                h = h - h.groupby(sub_all.reindex(h.index).to_numpy()).transform("mean")
                rows.append({"fold": fold, "study": gse, "module": m,
                             "rho": h.corr(me[f"ME{m[1:]}"], method="spearman")})
    eg = pd.DataFrame(rows)
    summ = eg.groupby("fold").rho.agg(["median", "min"]).round(3)
    low = eg[eg.rho < 0.7].round(3)
    md += ["## 2. Hub score tracks the WGCNA eigengene", "",
           "Within-study Spearman between the hub singscore (subtype-centered within study) and the "
           "module eigengene, over every fold × training study × module.", "",
           summ.to_markdown(), "",
           (f"Cases with ρ < 0.7: {len(low)}" + ("" if low.empty else "\n\n" + low.to_markdown(index=False))), ""]

    # 3. redundancy (all fold, training samples)
    tr = smp[smp.set == "in_fold"].gsm
    cols = ["prolif", "immune"] + [c for c in F.columns if c.startswith("hub_")]
    C = F.loc[tr, cols].corr(method="spearman").round(2)
    md += ["## 3. Redundancy with the R1 baseline (`all` fold, training samples, Spearman)", "",
           C.loc[cols, ["prolif", "immune"]].T.to_markdown(), "",
           "Max |ρ| between module hub scores: "
           f"{(C.loc[cols[2:], cols[2:]].abs().where(~np.eye(len(cols) - 2, dtype=bool)).max().max()):.2f}.", ""]

    # 4. batch sensitivity
    rows = []
    trs = smp[smp.set == "in_fold"]
    withsc = smp[smp.set.isin(["in_fold", "scaling_ablation"])]
    for c in F.columns:
        rows.append({"feature": c,
                     "eta2_study_train": eta2(F.loc[trs.gsm, c], trs.gse.to_numpy()),
                     "eta2_study_train+GSE163882": eta2(F.loc[withsc.gsm, c], withsc.gse.to_numpy()),
                     "eta2_subtype_train": eta2(F.loc[trs.gsm, c], trs.subtype.to_numpy())})
    E = pd.DataFrame(rows).round(3)
    md += ["## 4. Batch sensitivity (`all` fold): fraction of variance explained", "",
           "η² by study (training studies; and with GSE163882 added) next to η² by subtype for "
           "reference. Study and subtype are partly confounded (GSE341672 is TNBC-only).", "",
           E.to_markdown(index=False), ""]

    # 5. coherence vs noise expectation
    rows = []
    for m, c in defn.coherence.items():
        r = {"module": m, "genes": len(c["genes"]), "noise_1/n": round(1 / len(c["genes"]), 4)}
        for (gse, st), d in smp[smp.set != "held_out"].groupby(["gse", "set"]):
            r[f"{gse}" + ("" if st == "in_fold" else f" ({st})")] = round(float(F.loc[d.gsm, f"coh_{m}"].median()), 3)
        rows.append(r)
    md += ["## 5. Coherence (`all` fold): median per study vs structureless-noise expectation", "",
           pd.DataFrame(rows).to_markdown(index=False), ""]

    rows = []
    for fold in folds:
        if fold == "all":
            continue
        Ff, sm = feats[fold]
        coh = [c for c in Ff.columns if c.startswith("coh_")]
        r = {"fold": fold}
        for st in ["in_fold", "held_out", "scaling_ablation"]:
            g = sm.gsm[sm.set == st]
            r[f"median_coh_{st}"] = round(float(Ff.loc[g, coh].median(axis=1).median()), 3)
        g_in, g_out = sm.gsm[sm.set == "in_fold"], sm.gsm[sm.set == "held_out"]
        r["held_out_below_in_fold_5th_pct"] = round(float(
            (Ff.loc[g_out, coh].median(axis=1) < Ff.loc[g_in, coh].median(axis=1).quantile(0.05)).mean()), 2)
        rows.append(r)
    md += ["### 5b. Coherence of an unseen study (LODO folds)", "",
           "Per-sample median coherence across the fold's modules; last column = fraction of "
           "held-out samples below the in-fold 5th percentile (≈ 0.05 if an unseen study looks "
           "like the training studies).", "", pd.DataFrame(rows).to_markdown(index=False), ""]

    # 6. fold-module correspondence
    final = pd.read_csv(net_root / "all" / "result" / "modules.tsv", sep="\t")
    fm = {m: set(final.ensembl_gene_id[final.module == m]) for m in set(final.module) - {0}}
    lab = pd.read_csv(CUR / "module_annotation_A.tsv", sep="\t").set_index("module").label
    rows = []
    for fold in folds:
        if fold == "all":
            continue
        mods = pd.read_csv(net_root / fold / "result" / "modules.tsv", sep="\t")
        for m in sorted(set(mods.module) - {0}):
            g = set(mods.ensembl_gene_id[mods.module == m])
            j = {k: len(g & v) / len(g | v) for k, v in fm.items()}
            best = max(j, key=j.get)
            rows.append({"fold": fold, "module": f"M{m}", "size": len(g), "best_final": f"M{best}",
                         "final_label": lab[f"M{best}"], "jaccard": round(j[best], 2)})
    md += ["## 6. Fold modules ↔ final modules (best Jaccard; interpretation only)", "",
           pd.DataFrame(rows).to_markdown(index=False), ""]

    # 7. why a study is out of distribution (label-blind)
    from coexpr.preprocess.representation import load_lengths
    loglen = np.log10(load_lengths().reindex(universe))
    ok = {g: smp.gsm[(smp.gse == g) & smp.set.isin(["in_fold", "scaling_ablation"])] for g in reps}
    meds = {g: reps[g][ok[g]].median(axis=1) for g in reps}
    rows = []
    for g in reps:
        ref = pd.concat([meds[o] for o in folds["all"] if o != g], axis=1).median(axis=1)
        shift = meds[g] - ref
        coex = []
        for m, c in defn.coherence.items():
            X = reps[g].loc[c["genes"], ok[g]].T.rank()
            cc = np.corrcoef(X.T.to_numpy())
            coex.append(np.nanmedian(cc[np.triu_indices_from(cc, 1)]))
        rows.append({"study": g, "preservation": s[s.gse == g].preservation.mode()[0],
                     "library_prep": s[s.gse == g].library_prep.mode()[0],
                     "profile_rho_vs_other_train": round(meds[g].corr(ref, method="spearman"), 3),
                     "median_abs_rank_shift": round(float(shift.abs().median()), 4),
                     "shift_vs_log_length_rho": round(shift.corr(loglen, method="spearman"), 3),
                     "within_module_coexpression": round(float(np.median(coex)), 3)})
    md += ["## 7. Distribution shift by study (`all`-fold modules)", "",
           "Median expression profile vs the median of the *other* training studies; median "
           "within-study gene–gene Spearman inside the final modules (how strongly the modules "
           "co-express in that study).", "", pd.DataFrame(rows).to_markdown(index=False), ""]

    rows = []
    for fold in folds:
        if fold == "all":
            continue
        d, sm = defs[fold], feats[fold][1]
        for st in ["held_out", "scaling_ablation"]:
            g = sm.gsm[sm.set == st]
            X = rep_all[g]
            asis, cen = [], []
            for c in d.coherence.values():
                z = (X.loc[c["genes"]].to_numpy() - np.array(c["mu"])[:, None]) / np.array(c["sigma"])[:, None]
                for zz, out in ((z, asis), (z - z.mean(axis=1, keepdims=True), cen)):
                    a = np.array(c["w"]) @ zz
                    out.append(np.median(a ** 2 / (zz ** 2).sum(axis=0)))
            rows.append({"fold": fold, "scored": f"{sm.gse[sm.set == st].iloc[0]} ({st})",
                         "coherence_as_is": round(float(np.median(asis)), 3),
                         "after_removing_study_gene_offsets": round(float(np.median(cen)), 3)})
    md += ["### 7b. Is low coherence structure loss or a study-level offset? (diagnostic, not single-sample)", "",
           "Median over modules of the per-module median coherence, as computed online and after "
           "subtracting the scored study's own per-gene mean deviation (a batch correction that is "
           "not available online). Recovery to the held-out level means the module structure is "
           "intact and the drop comes from systematic per-gene offsets (processing pipeline).", "",
           pd.DataFrame(rows).to_markdown(index=False), ""]

    md += ["## Feature counts per fold", "",
           pd.DataFrame([{"fold": f, "modules": len(d.hub_sets), "hub_genes": len(d.hub_genes),
                          "candidate_hub_pairs": len(d.hub_pairs()),
                          "hub_fallback_used": sum(d.hub_fallback.values())} for f, d in defs.items()])
           .to_markdown(index=False), ""]
    (ROOT / "docs" / "reports" / "O7_features.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
