"""Export the frozen Model A v1 as a static bundle for the app, plus golden test vectors.

    python -m coexpr.app.export
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.app.reference import FROZEN, MODULE_NAMES, Reference
from coexpr.curation.gene_mapping import GeneMapper
from coexpr.drugs.o11 import development_clinical, iter_expression
from coexpr.preprocess.representation import length_bins, load_lengths
from coexpr.phase2.scorer import PLATFORM_ALIAS, FrozenModel

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
OUT = ROOT / "app" / "public" / "bundle"
FIX = ROOT / "app" / "test-fixtures"
MODULE_COLORS = {"M1": "#5AC8FA", "M2": "#FF453A", "M3": "#FF9F0A", "M4": "#FF2D92", "M5": "#8E8E93",
                 "M6": "#30D158", "M7": "#BF5AF2", "M8": "#5E5CE6", "M9": "#FFD60A", "M10": "#AC8E68"}


def module_sd() -> dict:
    c2 = FrozenModel.load(FROZEN / "C2.json")
    G = pd.read_csv(CUR / "a_v1_gate.tsv", sep="\t", index_col=0)
    rows = []
    for (p, s), g in G.groupby([G.ref_platform, G.subtype]):
        c = c2.spec["centres"].get(p, {}).get(s, c2.spec["subtype_centres"][s])
        rows.append(g[c2.features] - pd.Series(c)[c2.features])
    sd = pd.concat(rows).std().to_dict()
    (FROZEN / "module_view.json").write_text(json.dumps({"sd": sd, "note": "SD of C2 features around their "
                                                         "platform x subtype centre, 2,849 development patients"}, indent=1))
    return sd


def feature_reference() -> dict:
    """Per subtype, 101 quantiles of each feature after the same platform x subtype centring the app applies.

    The app uses them to say where a patient sits among development patients of the same subtype
    (prolif and immune centred as in C1, the score; module hub scores centred as in C2, the module view)."""
    c1 = FrozenModel.load(FROZEN / "C1.json")
    c2 = FrozenModel.load(FROZEN / "C2.json")
    G = pd.read_csv(CUR / "a_v1_gate.tsv", sep="\t", index_col=0)
    rows = []
    for (p, s), g in G.groupby([G.ref_platform, G.subtype]):
        out = pd.DataFrame(index=g.index)
        for m, feats in ((c1, c1.features), (c2, [f for f in c2.features if f not in c1.features])):
            c = m.spec["centres"].get(p, {}).get(s, m.spec["subtype_centres"][s])
            for f in feats:
                out[f] = g[f] - c[f]
        out["subtype"] = s
        rows.append(out)
    X = pd.concat(rows)
    qs = np.linspace(0, 1, 101)
    ref = {s: {f: [round(float(v), 6) for v in np.quantile(g[f], qs)] for f in X.columns if f != "subtype"}
           for s, g in X.groupby("subtype")}
    return {"quantiles": ref, "patients": {s: int(n) for s, n in X.subtype.value_counts().items()},
            "note": "quantiles (0, 0.01, ..., 1) of centred features in the 2,849 development patients, by subtype"}


def universe_table() -> dict:
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t")
    L = load_lengths().reindex(u.ensembl_gene_id)
    loglen = np.log10(L.to_numpy(float))
    edges = length_bins(L)
    b = np.clip(np.searchsorted(edges, loglen, side="right") - 1, 0, len(edges) - 2)
    centers = [float(np.median(loglen[b == k])) for k in range(len(edges) - 1)]
    return {"ensembl": u.ensembl_gene_id.tolist(), "symbol": u.symbol.fillna("").tolist(),
            "length": L.to_numpy(float).tolist(), "loglen": loglen.tolist(), "bin": b.tolist(), "centers": centers}


def network(defn: dict) -> dict:
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").set_index("ensembl_gene_id").symbol
    hubs = pd.read_csv(ROOT / "data/processed/o5_centered/all/result/hubs.tsv", sep="\t").set_index("ensembl_gene_id")
    H = pd.read_parquet(ROOT / "data/processed/features/all/hub_ranks.parquet")
    nodes, genes = [], []
    rng = np.random.default_rng(3)
    n_mod = len(defn["hub_sets"])
    golden = np.pi * (3 - np.sqrt(5))
    for i, (m, gs) in enumerate(defn["hub_sets"].items()):
        y = 1 - 2 * (i + 0.5) / n_mod
        r = np.sqrt(1 - y * y)
        centre = 9.5 * np.array([np.cos(golden * i) * r, y, np.sin(golden * i) * r])
        for j, g in enumerate(gs):
            d = rng.normal(size=3)
            d /= np.linalg.norm(d)
            k = float(hubs.kME_consensus.get(g, 0.7))
            pos = centre + d * (0.5 + 2.1 * max(0.0, 1 - k) / 0.4) * rng.uniform(0.75, 1.0)
            nodes.append({"id": g, "symbol": u.get(g, g), "module": m, "kME": round(k, 3),
                          "pos": [round(float(v), 3) for v in pos]})
            genes.append(g)
    mod_of = {nd["id"]: nd["module"] for nd in nodes}
    C = H[[g for g in genes if g in H.columns]].corr(method="spearman")
    edges = set()
    for g in C.columns:
        top = C[g].drop(g).nlargest(3)
        for h, r in top.items():
            same = mod_of[g] == mod_of[h]
            if (same and r > 0.5) or r > 0.8:
                edges.add(tuple(sorted((g, h))) + (round(float(r), 3),))
    idx = {g: i for i, g in enumerate(genes)}
    return {"modules": [{"id": m, "name": MODULE_NAMES[m], "color": MODULE_COLORS[m],
                         "in_score": False, "hubs": len(gs)} for m, gs in defn["hub_sets"].items()],
            "nodes": nodes, "edges": [[idx[a], idx[b], r] for a, b, r in sorted(edges)]}


def cases(ref: Reference) -> tuple[list, list]:
    """Golden cases (several per input type, incl. withheld) and three demo samples."""
    G = pd.read_csv(CUR / "a_v1_gate.tsv", sep="\t", index_col=0)
    universe = ref.universe
    want = {}
    rng = np.random.default_rng(11)
    for cohort, g in G.groupby("cohort"):
        shown, held = g.index[g.withheld_deployed.isna()], g.index[g.withheld_deployed.notna()]
        pick = list(rng.choice(shown, min(2, len(shown)), replace=False))
        if len(held):
            pick.append(rng.choice(held))
        want[cohort] = pick
    demo_ids = {"GSE341672": "TNBC · RNA-seq counts", "GSE25066": "HR+/HER2− · Affymetrix U133A",
                "GSE240671": "Withheld example · RNA-seq counts"}
    golden, demos = [], []
    clin = development_clinical()
    for cohort, kind, X in iter_expression(clin, GeneMapper()):
        sel = want.get(cohort, [])
        for s in sel:
            x = X[s].reindex(X.index.intersection(universe)).dropna()
            x = x.round(0) if kind == "rnaseq_counts" else x.round(4)
            sub, plat = G.loc[s, "subtype"], G.loc[s, "platform"]
            res = ref.run(x, kind, sub, plat, no_taxane=False, her2_no_antiher2=(sub == "HER2+" and cohort == "GSE41998"))
            golden.append({"id": f"{cohort}:{s}", "input_type": kind, "subtype": sub, "platform": plat,
                           "no_taxane": False, "her2_no_antiher2": bool(sub == "HER2+" and cohort == "GSE41998"),
                           "genes": x.index.tolist(), "values": x.tolist(), "expected": res})
        if cohort in demo_ids:
            col = G.loc[sel, "withheld_deployed"]
            s = col.index[col.notna()][0] if cohort == "GSE240671" else col.index[col.isna()][0]
            x = X[s].reindex(X.index.intersection(universe)).dropna()
            x = x.round(0) if kind == "rnaseq_counts" else x.round(4)
            sym = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").set_index("ensembl_gene_id").symbol
            fn = f"demo_{cohort}.tsv"
            pd.DataFrame({"gene": x.index, "symbol": sym.reindex(x.index).fillna("").to_numpy(), "value": x.to_numpy()}) \
                .to_csv(OUT / "demos" / fn, sep="\t", index=False)
            demos.append({"file": f"demos/{fn}", "title": demo_ids[cohort], "subtype": G.loc[s, "subtype"],
                          "platform": G.loc[s, "platform"], "input_type": kind, "source": f"GEO {cohort} (public)"})
    return golden, demos


def clean(o):
    """NaN -> null, so every exported file is valid JSON."""
    if isinstance(o, float) and np.isnan(o):
        return None
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, list):
        return [clean(v) for v in o]
    return o


def compact(golden: list, universe: list) -> list:
    """Keep one shown case per cohort and one withheld case per input type x platform; genes as universe indices."""
    idx = {g: i for i, g in enumerate(universe)}
    keep, seen_shown, seen_held = [], set(), set()
    for g in golden:
        cohort, held = g["id"].split(":")[0], g["expected"].get("withheld")
        key = (g["input_type"], PLATFORM_ALIAS.get(g["platform"], g["platform"]))
        if (not held and cohort not in seen_shown) or (held and key not in seen_held):
            (seen_held.add(key) if held else seen_shown.add(cohort))
            g = dict(g)
            g["genes"] = [idx[x] for x in g.pop("genes")]
            keep.append(g)
    return keep


def main() -> None:
    if "--reference" in __import__("sys").argv:
        (OUT / "reference.json").write_text(json.dumps(feature_reference()))
        return
    (OUT / "demos").mkdir(parents=True, exist_ok=True)
    FIX.mkdir(parents=True, exist_ok=True)
    sd = module_sd()
    ref = Reference()
    defn = json.loads((ROOT / "data/processed/features/all/definition.json").read_text())
    c1, c2 = ref.c1.spec, ref.c2.spec
    model = {"version": "A_v1", "created": c1["created"],
             "c1": {k: c1[k] for k in ("features", "coef", "cov_coef", "C", "subtype_intercepts", "tau", "centres",
                                       "subtype_centres", "training_core", "gene_sets", "training")},
             "c2": {k: c2[k] for k in ("features", "gene_sets", "centres", "subtype_centres")},
             "module_sd": sd, "module_names": MODULE_NAMES, "platform_alias": PLATFORM_ALIAS}
    (OUT / "model.json").write_text(json.dumps(model))
    shutil.copy(FROZEN / "gate.json", OUT / "gate.json")
    shutil.copy(FROZEN / "markers.json", OUT / "markers.json")
    (OUT / "coherence.json").write_text(json.dumps(defn["coherence"]))
    (OUT / "universe.json").write_text(json.dumps(universe_table()))
    (OUT / "reference.json").write_text(json.dumps(feature_reference()))
    (OUT / "network.json").write_text(json.dumps(network(defn)))
    golden, demos = cases(ref)
    (OUT / "demos.json").write_text(json.dumps(demos, indent=1))
    golden = compact(golden, ref.universe)
    (FIX / "golden.json").write_text(json.dumps(clean(golden), separators=(",", ":"), allow_nan=False))
    print(len(golden), "golden cases;", [d["title"] for d in demos])
    for g in golden:
        e = g["expected"]
        print(g["id"], g["input_type"], e.get("withheld"), round(e.get("score", {}).get("p_resistance", np.nan), 3))


if __name__ == "__main__":
    main()
