"""Export the frozen Model A v2 as a static bundle for the app, plus golden test vectors.

Quality gate: frozen v1 gate (unchanged). Score: Model A v2. Module view: stable network-v2 programmes.

    python -m coexpr.app.export
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.app import relapse as mb
from coexpr.app.reference import ANTI_HER2, FROZEN, FROZEN_V1, MODULE_NAMES, Reference, regimen
from coexpr.curation.gene_mapping import GeneMapper
from coexpr.drugs.o11 import development_clinical, iter_expression
from coexpr.preprocess.representation import length_bins, load_lengths
from coexpr.phase2.scorer import PLATFORM_ALIAS
from coexpr.phase3.cohorts import EXPR

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data" / "curation"
OUT = ROOT / "app" / "public" / "bundle"
FIX = ROOT / "app" / "test-fixtures"
MODULE_COLORS = {"M1": "#5AC8FA", "M3": "#FF453A", "M8": "#BF5AF2"}
NET = ROOT / "data/processed/phase3"
NETRES = NET / "network/all/result"


def dev_patients() -> pd.DataFrame:
    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    return S[S.include]


def module_view() -> dict:
    """Stable network-v2 programmes: hub gene sets, platform x subtype centres and SD of the centred score."""
    sets = json.loads((NET / "network_v2_features.json").read_text())["gene_sets"]
    S = dev_patients()
    H = pd.read_parquet(NET / "network_v2_hubscores.parquet").loc[S.index]
    H.columns = [f"net_{c}" for c in H.columns]
    cen = {}
    for (p, sub), g in H.groupby([S.platform, S.subtype]):
        cen.setdefault(p, {})[sub] = g.mean().to_dict()
    sc = {sub: g.mean().to_dict() for sub, g in H.groupby(S.subtype)}
    Hc = H - H.groupby((S.platform + "|" + S.subtype).to_numpy()).transform("mean")
    mv = {"gene_sets": {f"net_{k}": v for k, v in sets.items()}, "names": {f"net_{k}": MODULE_NAMES[k] for k in sets},
          "centres": cen, "subtype_centres": sc, "sd": Hc.std().to_dict(),
          "note": "network-v2 stable modules (median bootstrap Jaccard >= 0.5); hub-score centres and SD over "
                  f"{len(S):,} included v2 development patients"}
    (FROZEN / "module_view.json").write_text(json.dumps(mv, indent=1))
    return mv


def feature_reference(ref: Reference) -> dict:
    """Per subtype, 101 quantiles of each feature after the same platform x subtype centring the app applies
    (score signatures as in Model A v2, programmes as in the module view)."""
    S = dev_patients()
    F = pd.read_parquet(NET / "features_v2.parquet").loc[S.index, ["prolif", "immune", "her2amp", "er"]]
    H = pd.read_parquet(NET / "network_v2_hubscores.parquet").loc[S.index]
    H.columns = [f"net_{c}" for c in H.columns]
    spec, mv = ref.v2.spec, ref.modules
    rows = []
    for (p, sub), idx in S.groupby(["platform", "subtype"]).groups.items():
        c1 = spec["centres"].get(p, {}).get(sub, spec["subtype_centres"][sub])
        c2 = mv["centres"].get(p, {}).get(sub, mv["subtype_centres"][sub])
        out = F.loc[idx] - pd.Series(c1)[F.columns]
        out = out.join(H.loc[idx] - pd.Series(c2)[H.columns])
        out["subtype"] = sub
        rows.append(out)
    X = pd.concat(rows)
    qs = np.linspace(0, 1, 101)
    q = {s_: {f: [round(float(v), 6) for v in np.nanquantile(g[f], qs)] for f in X.columns if f != "subtype"}
         for s_, g in X.groupby("subtype")}
    return {"quantiles": q, "patients": {s_: int(n) for s_, n in X.subtype.value_counts().items()},
            "note": f"quantiles (0, 0.01, ..., 1) of centred features in the {len(X):,} v2 development patients, by subtype"}


def universe_table() -> dict:
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t")
    L = load_lengths().reindex(u.ensembl_gene_id)
    loglen = np.log10(L.to_numpy(float))
    edges = length_bins(L)
    b = np.clip(np.searchsorted(edges, loglen, side="right") - 1, 0, len(edges) - 2)
    centers = [float(np.median(loglen[b == k])) for k in range(len(edges) - 1)]
    return {"ensembl": u.ensembl_gene_id.tolist(), "symbol": u.symbol.fillna("").tolist(),
            "length": L.to_numpy(float).tolist(), "loglen": loglen.tolist(), "bin": b.tolist(), "centers": centers}


def network(mv: dict) -> dict:
    """3D map of the stable network-v2 hub genes. Edges: mean within-cohort Spearman correlation."""
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").set_index("ensembl_gene_id").symbol
    kme = pd.read_csv(NETRES / "kme.tsv", sep="\t").set_index("ensembl_gene_id").kME_consensus
    sets = {k.replace("net_", ""): v for k, v in mv["gene_sets"].items()}
    genes = [g for gs in sets.values() for g in gs]
    S = dev_patients()
    acc, wsum = 0, 0
    for c, idx in S.groupby("cohort").groups.items():
        X = pd.read_parquet(EXPR / f"{c}.parquet")
        X = X.loc[X.index.intersection(genes), X.columns.intersection(idx.astype(str))]
        Cm = X.T.corr(method="spearman").reindex(index=genes, columns=genes)
        acc = acc + Cm.fillna(0) * X.shape[1]
        wsum += X.shape[1]
    C = acc / wsum
    nodes = []
    rng = np.random.default_rng(3)
    golden = np.pi * (3 - np.sqrt(5))
    for i, (m, gs) in enumerate(sets.items()):
        y = 1 - 2 * (i + 0.5) / len(sets)
        r = np.sqrt(1 - y * y)
        centre = 7.0 * np.array([np.cos(golden * i) * r, y, np.sin(golden * i) * r])
        for g in gs:
            d = rng.normal(size=3)
            d /= np.linalg.norm(d)
            k = float(kme.get(g, 0.7))
            pos = centre + d * (0.5 + 2.1 * max(0.0, 1 - k) / 0.4) * rng.uniform(0.75, 1.0)
            nodes.append({"id": g, "symbol": u.get(g, g), "module": m, "kME": round(k, 3),
                          "pos": [round(float(v), 3) for v in pos]})
    mod_of = {nd["id"]: nd["module"] for nd in nodes}
    edges = set()
    for g in genes:
        for h, r in C[g].drop(g).nlargest(3).items():
            if (mod_of[g] == mod_of[h] and r > 0.5) or r > 0.8:
                edges.add(tuple(sorted((g, h))) + (round(float(r), 3),))
    idx = {g: i for i, g in enumerate(genes)}
    return {"modules": [{"id": m, "name": MODULE_NAMES[m], "color": MODULE_COLORS[m], "hubs": len(gs)}
                        for m, gs in sets.items()],
            "nodes": nodes, "edges": [[idx[a], idx[b], r] for a, b, r in sorted(edges)]}


CLINICAL = [mb.clinical(age=52, T=2, N=1, grade=3, chemo=1, endocrine=1, anti_her2=1),
            mb.clinical(age=67, T=1, N=0, grade=2, chemo=0, endocrine=1, anti_her2=0),
            mb.clinical(),
            mb.clinical(age=44, N=2, grade=3)]

REGIMENS = {"HER2+": [regimen(anti_her2="dual"), regimen(anti_her2="tdm1"), regimen(anti_her2="none", platinum=True),
                      regimen(taxane=False)],
            "other": [regimen(), regimen(taxane=False), regimen(platinum=True, immunotherapy=True), regimen(platinum=True)]}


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
            pool = REGIMENS["HER2+" if sub == "HER2+" else "other"]
            reg = pool[sum(x["subtype"] == sub for x in golden) % len(pool)]
            clin = CLINICAL[len(golden) % len(CLINICAL)]
            res = ref.run(x, kind, sub, plat, reg, clin)
            golden.append({"id": f"{cohort}:{s}", "input_type": kind, "subtype": sub, "platform": plat,
                           "regimen": reg, "clinical": clin, "genes": x.index.tolist(), "values": x.tolist(), "expected": res})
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
    (OUT / "demos").mkdir(parents=True, exist_ok=True)
    FIX.mkdir(parents=True, exist_ok=True)
    mv = module_view()
    (OUT / "model_b.json").write_text(json.dumps(mb.build_spec()))
    ref = Reference()
    spec = ref.v2.spec
    model = {"version": "A_v2", "created": spec["created"],
             "score": {k: spec[k] for k in ("coef", "cov_coef", "C", "subtype_intercepts", "tau", "centres",
                                            "subtype_centres", "training_core", "training")},
             "gene_sets": ref.sets, "modules": {k: mv[k] for k in ("gene_sets", "names", "centres", "subtype_centres", "sd")},
             "anti_her2": list(ANTI_HER2), "platform_alias": PLATFORM_ALIAS}
    (OUT / "model.json").write_text(json.dumps(model))
    shutil.copy(FROZEN_V1 / "gate.json", OUT / "gate.json")
    shutil.copy(FROZEN_V1 / "markers.json", OUT / "markers.json")
    defn = json.loads((ROOT / "data/processed/features/all/definition.json").read_text())
    (OUT / "coherence.json").write_text(json.dumps(defn["coherence"]))
    (OUT / "universe.json").write_text(json.dumps(universe_table()))
    (OUT / "reference.json").write_text(json.dumps(clean(feature_reference(ref))))
    (OUT / "network.json").write_text(json.dumps(network(mv)))
    golden, demos = cases(ref)
    (OUT / "demos.json").write_text(json.dumps(demos, indent=1))
    golden = compact(golden, ref.universe)
    (FIX / "golden.json").write_text(json.dumps(clean(golden), separators=(",", ":"), allow_nan=False))
    print(len(golden), "golden cases;", [d["title"] for d in demos])
    for g in golden:
        e = g["expected"]
        print(g["id"], g["input_type"], g["regimen"], e.get("withheld"), round(e.get("score", {}).get("p_resistance", np.nan), 3))


if __name__ == "__main__":
    main()
