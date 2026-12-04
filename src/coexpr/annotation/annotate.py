"""O6: hypergeometric module annotation, exactly as in docs/O6_annotation_protocol.md.

Inputs : <net_dir>/genes.tsv (background), <net_dir>/result/modules.tsv, hubs.tsv,
         gene sets in data/reference/annotation/ (see fetch_genesets.py).
Outputs: data/processed/<net>/annotation_all_tests.tsv.gz   every module x set test
         data/curation/module_annotation_A.tsv              label + top-5 per source per module
         data/curation/annotation_geneset_mapping.tsv       how many set members mapped / were tested
         docs/reports/O6_annotation.md

Usage:
    python -m coexpr.annotation.annotate [o5_centered] [tag]
"""
from __future__ import annotations

import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from coexpr.curation.gene_mapping import GeneMapper

ROOT = Path(__file__).resolve().parents[3]
ANN = ROOT / "data" / "reference" / "annotation"
CUR = ROOT / "data" / "curation"
MIN_SET, MAX_SET, Q = 10, 500, 0.05
SOURCES = ("Hallmark", "Reactome", "GO_BP")
GO_BP_ROOT = "GO:0008150"


# ------------------------------------------------------------------ gene sets
def map_symbols(symbols: set[str], mapper: GeneMapper) -> dict[str, str | None]:
    return {s: mapper.map_symbol(s)[0] for s in symbols}


def load_hallmarks(mapper: GeneMapper) -> tuple[dict, dict, dict]:
    path = next(ANN.glob("h.all.v*.symbols.gmt"))
    raw = {}
    for line in path.read_text().splitlines():
        f = line.split("\t")
        raw[f[0]] = set(f[2:])
    sym = map_symbols(set().union(*raw.values()), mapper)
    sets = {k: {sym[s] for s in v if sym[s]} for k, v in raw.items()}
    names = {k: k.replace("HALLMARK_", "").replace("_", " ").lower() for k in raw}
    stats = {"members": sum(len(v) for v in raw.values()),
             "unmapped": sum(sym[s] is None for v in raw.values() for s in v)}
    return sets, names, stats


def load_reactome(ens_ids: set[str]) -> tuple[dict, dict, dict]:
    sets, names = defaultdict(set), {}
    n, n_not_current = 0, 0
    with open(ANN / "Ensembl2Reactome_All_Levels.txt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or f[5] != "Homo sapiens" or not f[0].startswith("ENSG"):
                continue
            n += 1
            gid = f[0].split(".")[0]
            if gid not in ens_ids:
                n_not_current += 1
                continue
            sets[f[1]].add(gid)
            names[f[1]] = f[3]
    return dict(sets), names, {"members": n, "unmapped": n_not_current}


def load_go_bp(mapper: GeneMapper) -> tuple[dict, dict, dict]:
    # ontology: BP terms, is_a + part_of parents, obsolete terms skipped
    parents, names, ns, cur = defaultdict(set), {}, {}, None
    with open(ANN / "go-basic.obo") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                cur = None
                if line == "[Term]":
                    cur = {}
                continue
            if cur is None or ":" not in line:
                continue
            k, v = line.split(": ", 1) if ": " in line else (line, "")
            if k == "id":
                cur["id"] = v
            elif k == "name":
                names[cur["id"]] = v
            elif k == "namespace":
                ns[cur["id"]] = v
            elif k == "is_obsolete" and v == "true":
                ns[cur["id"]] = "obsolete"
            elif k == "is_a":
                parents[cur["id"]].add(v.split(" ! ")[0].strip())
            elif k == "relationship" and v.startswith("part_of "):
                parents[cur["id"]].add(v.split()[1])
    bp = {t for t, n in ns.items() if n == "biological_process"}
    anc_cache: dict[str, set] = {}

    def ancestors(t: str) -> set:
        if t not in anc_cache:
            out = {t}
            for p in parents.get(t, ()):
                if p in bp:
                    out |= ancestors(p)
            anc_cache[t] = out
        return anc_cache[t]

    sys.setrecursionlimit(10000)
    # annotations: aspect P, not NOT-qualified, not IEA, gene products only (no ComplexPortal)
    direct = defaultdict(set)
    counts = defaultdict(int)
    with gzip.open(ANN / "goa_human.gaf.gz", "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            f = line.split("\t")
            if f[8] != "P":
                continue
            if f[0] == "ComplexPortal":
                counts["complexportal"] += 1
                continue
            if "NOT" in f[3].split("|"):
                counts["not_qualified"] += 1
                continue
            if f[6] == "IEA":
                counts["iea"] += 1
                continue
            if f[4] not in bp:
                counts["term_not_current_bp"] += 1
                continue
            counts["used"] += 1
            direct[f[2]].add(f[4])
    sym = map_symbols(set(direct), mapper)
    sets = defaultdict(set)
    for s, terms in direct.items():
        gid = sym[s]
        if not gid:
            continue
        for t in set().union(*(ancestors(t) for t in terms)):
            sets[t].add(gid)
    sets.pop(GO_BP_ROOT, None)  # the root says nothing
    stats = {"members": len(direct), "unmapped": sum(v is None for v in sym.values()),
             **{f"lines_{k}": v for k, v in counts.items()}}
    return dict(sets), names, stats


# ------------------------------------------------------------------ test
def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out


def enrich(modules: pd.Series, background: set[str], sets: dict, names: dict, source: str) -> pd.DataFrame:
    N = len(background)
    restricted = {k: v & background for k, v in sets.items()}
    restricted = {k: v for k, v in restricted.items() if MIN_SET <= len(v) <= MAX_SET}
    rows = []
    for m in sorted(modules.unique()):
        if m == 0:
            continue
        genes = set(modules.index[modules == m])
        n = len(genes)
        for k, v in restricted.items():
            ov = genes & v
            K, x = len(v), len(ov)
            rows.append((source, m, k, names.get(k, k), n, K, x,
                         (x / n) / (K / N), hypergeom.sf(x - 1, N, K, n) if x else 1.0))
    df = pd.DataFrame(rows, columns=["source", "module", "set_id", "set_name", "module_size",
                                     "set_size_in_background", "overlap", "fold_enrichment", "p"])
    df["q"] = bh(df.p.to_numpy())  # within source, across all modules
    df.attrs["n_tested_sets"] = len(restricted)
    return df


def main() -> None:
    net = sys.argv[1] if len(sys.argv) > 1 else "o5_centered"
    tag = sys.argv[2] if len(sys.argv) > 2 else ""   # e.g. "_v2": keeps the v1 outputs untouched
    net_dir = ROOT / "data" / "processed" / net / "all"
    background = set(pd.read_csv(net_dir / "genes.tsv", sep="\t").ensembl_gene_id)
    mods = pd.read_csv(net_dir / "result" / "modules.tsv", sep="\t").set_index("ensembl_gene_id").module
    hubs = pd.read_csv(net_dir / "result" / "hubs.tsv", sep="\t")
    mapper = GeneMapper()
    ens = pd.read_csv(ROOT / "data" / "reference" / "ensembl116_genes.tsv", sep="\t", dtype=str)
    symbol = dict(zip(ens.gene_id, ens.gene_name))

    loaded = {"Hallmark": load_hallmarks(mapper), "Reactome": load_reactome(mapper.ens_ids),
              "GO_BP": load_go_bp(mapper)}
    res, map_rows = [], []
    for src in SOURCES:
        sets, names, stats = loaded[src]
        df = enrich(mods, background, sets, names, src)
        res.append(df)
        map_rows.append({"source": src, "sets_total": len(sets), "sets_tested": df.attrs["n_tested_sets"],
                         **stats})
    allres = pd.concat(res, ignore_index=True)
    allres.sort_values(["module", "source", "p"]).to_csv(
        ROOT / "data" / "processed" / net / "annotation_all_tests.tsv.gz", sep="\t", index=False)
    mapping = pd.DataFrame(map_rows)
    mapping.to_csv(CUR / f"annotation_geneset_mapping{tag}.tsv", sep="\t", index=False)

    # label + top 5 per source
    out, lines = [], []
    for m in sorted(set(mods) - {0}):
        sub = allres[(allres.module == m)]
        label, label_src = "unannotated", ""
        for src in SOURCES:
            s = sub[(sub.source == src) & (sub.q < Q)].sort_values(["p", "fold_enrichment"],
                                                                   ascending=[True, False])
            if len(s) and label == "unannotated":
                label, label_src = s.iloc[0].set_name, src
            for rank, r in enumerate(s.head(5).itertuples(), 1):
                out.append({"module": m, "source": src, "rank": rank, "set_id": r.set_id,
                            "set_name": r.set_name, "overlap": r.overlap,
                            "set_size_in_background": r.set_size_in_background,
                            "fold_enrichment": round(r.fold_enrichment, 2), "p": r.p, "q": r.q})
        sig = sub[sub.q < Q].sort_values(["q", "p"])
        strongest = f"{sig.iloc[0].set_name} ({sig.iloc[0].source}, q={sig.iloc[0].q:.1e})" if len(sig) else "-"
        top_hubs = hubs[hubs.module == m].ensembl_gene_id.head(8).map(lambda g: symbol.get(g) or g)
        lines.append({"module": f"M{m}", "size": int((mods == m).sum()), "label": label,
                      "label_source": label_src or "-",
                      "strongest_term_any_source": strongest,
                      "n_sig_hallmark": int(((sub.source == "Hallmark") & (sub.q < Q)).sum()),
                      "n_sig_reactome": int(((sub.source == "Reactome") & (sub.q < Q)).sum()),
                      "n_sig_go_bp": int(((sub.source == "GO_BP") & (sub.q < Q)).sum()),
                      "top_hubs": ", ".join(top_hubs)})
    top = pd.DataFrame(out)
    labels = pd.DataFrame(lines)
    top.to_csv(CUR / f"module_annotation_A{tag}_top5.tsv", sep="\t", index=False)
    labels.to_csv(CUR / f"module_annotation_A{tag}.tsv", sep="\t", index=False)
    write_report(net, labels, top, mapping, len(background), tag)
    print(labels.to_string(index=False))
    print(mapping.to_string(index=False))


def write_report(net: str, labels: pd.DataFrame, top: pd.DataFrame, mapping: pd.DataFrame,
                 n_bg: int, tag: str = "") -> None:
    man = pd.read_csv(CUR / "annotation_manifest.tsv", sep="\t")
    md = [f"# O6 — module annotation (`{net}/all`, final network)", "",
          "Protocol: `docs/O6_annotation_protocol.md` (pre-declared). Labels are for interpretation "
          "only; they are not model features and were not used to select modules.", "",
          f"Background: the {n_bg:,} network genes. Sets tested if {MIN_SET}–{MAX_SET} genes remain "
          f"after restriction. One-sided hypergeometric test; BH FDR within source across all "
          f"modules; q < {Q}.", "", "## Sources", "",
          man[["file", "version", "retrieved"]].to_markdown(index=False), "",
          "## Gene-set mapping", "",
          "`members` = distinct set members in the source (Hallmark: set–gene pairs; Reactome: "
          "human ENSG rows; GO: annotated symbols after filters); `unmapped` = not resolvable to "
          "a unique Ensembl 116 gene (dropped). GO lines excluded: `NOT`-qualified, IEA, "
          "ComplexPortal (protein complexes, not genes; not named in the protocol — decided here), "
          "terms not current in BP.", "",
          mapping.fillna("").to_markdown(index=False), "", "## Module labels", "",
          labels.to_markdown(index=False), "",
          "`label` follows the pre-declared rule (Hallmark → Reactome → GO BP). "
          "`strongest_term_any_source` (lowest q, each q from its own source's BH family) is a "
          "descriptive column added after seeing the results, **not** an amendment of the rule; "
          "it is shown because for some modules a Hallmark term with few genes and a weak q wins "
          "under the rule while a much stronger GO/Reactome signal exists. Read both, plus the hubs.",
          "", "## Top terms per module (q < 0.05, up to 5 per source)", ""]
    for m in labels.module:
        md += [f"### {m} — {labels.set_index('module').label[m]}", ""]
        t = top[top.module == int(m[1:])]
        if t.empty:
            md += ["No term with q < 0.05.", ""]
            continue
        t = t.assign(p=t.p.map(lambda v: f"{v:.1e}"), q=t.q.map(lambda v: f"{v:.1e}"))
        md += [t[["source", "set_name", "overlap", "set_size_in_background", "fold_enrichment", "p", "q"]]
               .to_markdown(index=False), ""]
    (ROOT / "docs" / "reports" / f"O6_annotation{tag}.md").write_text("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
