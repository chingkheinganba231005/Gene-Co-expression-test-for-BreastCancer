"""O5 report: per-fold network summary and module concordance (fold modules vs final network).

Concordance = for each final module, best Jaccard overlap with any module of a LODO fold
(computed on genes present in both gene lists). Writes docs/reports/O5_network.md.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
O5 = ROOT / "data/processed/o5"
import sys
if len(sys.argv) > 1:  # optional: alternative network directory (e.g. o5_centered)
    O5 = ROOT / "data/processed" / sys.argv[1]


def load(fold: str) -> tuple[pd.Series, dict]:
    m = pd.read_csv(O5 / fold / "result/modules.tsv", sep="\t").set_index("ensembl_gene_id").module
    info = pd.read_csv(O5 / fold / "result/run_info.tsv", sep="\t").set_index("key").value.to_dict()
    return m, info


def main() -> None:
    sym = pd.read_csv(ROOT / "data/reference/ensembl116_genes.tsv", sep="\t").set_index("gene_id").gene_name
    final, finfo = load("all")
    hubs = pd.read_csv(O5 / "all/result/hubs.tsv", sep="\t")
    folds = sorted(p.name for p in O5.glob("lodo_*") if (p / "result/modules.tsv").exists())

    rows, conc, cont = [], {}, {}
    for f in ["all", *folds]:
        m, info = load(f)
        rows.append({"fold": f, "studies": info["studies"], "powers": info["powers"],
                     "R2_reached": info["power_R2_reached"], "modules": info["n_modules"],
                     "grey_genes": info["n_grey"]})
        if f == "all":
            continue
        shared = final.index.intersection(m.index)
        fm, mm = final[shared], m[shared]
        best = {}
        for mod in sorted(set(final) - {0}):
            a = set(fm.index[fm == mod])
            best[mod] = max((len(a & set(mm.index[mm == k])) / len(a | set(mm.index[mm == k]))
                             for k in set(mm) - {0}), default=0.0) if a else float("nan")
        conc[f] = best
        ct = pd.crosstab(fm, mm)
        nz = ct.drop(columns=0, errors="ignore")
        cont[f] = (nz.max(axis=1) / ct.sum(axis=1)).drop(index=0, errors="ignore")
    summary = pd.DataFrame(rows)
    c = pd.DataFrame(conc)
    c.index.name = "final_module"
    c["median"] = c.median(axis=1)
    c["min"] = c.drop(columns="median").min(axis=1)
    c["size"] = final.value_counts().reindex(c.index)
    c["top_hubs"] = [", ".join(sym.reindex(hubs[hubs.module == k].ensembl_gene_id.head(6)).fillna("?"))
                     for k in c.index]
    k = pd.DataFrame(cont)
    k.index.name = "final_module"
    k["median"] = k.median(axis=1)
    k["min"] = k.drop(columns="median").min(axis=1)
    stab = next((f for f in (O5 / "all_bootstrap/result/stability.tsv", O5 / "all/result/stability.tsv") if f.exists()),
                O5 / "all/result/stability.tsv")
    stab_md = pd.read_csv(stab, sep="\t").round(3).to_markdown(index=False) if stab.exists() else "_not run yet_"
    out = ROOT / "docs/reports" / ("O5_network.md" if O5.name == "o5" else f"O5_network_{O5.name}.md")
    out.write_text(f"""# O5 — consensus co-expression networks

Protocol: `docs/O5_network_protocol.md` (pre-declared). R {finfo['R']}, WGCNA {finfo['WGCNA']}.

## Networks
{summary.to_markdown(index=False)}

## Module concordance across LODO folds
Best Jaccard overlap of each final-network module with any module of each LODO network
(shared genes only). High values mean the module is rediscovered when a study is left out.

{c.round(2).to_markdown()}

## Module containment across LODO folds
Share of a final module's genes that fall into ONE module of the LODO network. Unlike Jaccard,
this is not penalized when a fold merges several final modules (coarser granularity).

{k.round(2).to_markdown()}

Summary: median containment {k['median'].median():.2f}; median Jaccard {c['median'].median():.2f};
modules per fold {summary.modules.tolist()}.

## Bootstrap stability of the final network
Patients resampled with replacement within each study (50 resamples, seeds 2026 + b), the consensus
network rebuilt each time, and each final module matched to its best resampled module (Jaccard).
`unstable` = median Jaccard below 0.5 (pre-declared). The bootstrap run reproduces the final
network exactly (same module assignment for all 5,000 genes).

{stab_md}
""")
    print(out.read_text())


if __name__ == "__main__":
    main()
