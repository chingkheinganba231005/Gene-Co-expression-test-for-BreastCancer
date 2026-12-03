"""O3 (final): fixed gene universe = Ensembl genes measured in every cohort of a registry.

Only gene *presence* is used (no expression values, no labels), so including the locked
external test cohort in the intersection does not leak outcome information; it ensures
within-sample ranks are computed on exactly the same genes at training and test time.
Adding cohorts later (e.g. microarray validation sets) can only shrink the universe and
requires re-running everything downstream.

Outputs:
  data/curation/gene_universe_<model>.tsv            ensembl_gene_id, symbol, biotype
  data/curation/gene_universe_<model>_coverage.tsv   per cohort: genes, in universe, unique losses
  data/curation/gene_universe_<model>_key_genes.tsv  presence of key breast-cancer genes per cohort

Usage:
    python -m coexpr.curation.gene_universe --registry config/model_a_studies.yaml
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[3]
PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}

# Genes the downstream baseline / interpretation depends on: receptors, proliferation,
# immune, and RNA-reportable drug targets. Missing ones are reported, never silently ignored.
KEY_GENES = ["ESR1", "PGR", "ERBB2", "AR", "MKI67", "TOP2A", "AURKA", "CCNB1", "BIRC5",
             "PCNA", "MYBL2", "CD8A", "CD274", "PDCD1", "GZMB", "CXCL9", "CXCL13", "PTPRC",
             "TACSTD2", "FOXA1", "GATA3", "KRT5", "KRT14", "EGFR", "BRCA1", "BRCA2",
             "PIK3CA", "TP53", "RB1", "CDKN2A", "ACTB", "GAPDH"]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", default="config/model_a_studies.yaml")
    args = ap.parse_args()
    reg = yaml.safe_load(open(ROOT / args.registry))
    model = reg["model"]
    ref = pd.read_csv(ROOT / "data/reference/ensembl116_genes.tsv", sep="\t", dtype=str).fillna("")
    ref = ref.set_index("gene_id")

    genesets, extra = {}, {}
    for gse, cfg in reg["studies"].items():
        f = ROOT / "data/processed/counts_ensembl" / f"{gse}.parquet"
        if not f.exists():
            continue
        target = genesets if cfg.get("role") in ("train", "external_test") else extra
        target[gse] = set(pd.read_parquet(f, columns=[]).index)
    universe = set.intersection(*genesets.values())
    universe = {g for g in universe if ref.loc[g, "seqname"] in PRIMARY}

    out = ref.loc[sorted(universe), ["gene_name", "biotype", "seqname"]].rename(
        columns={"gene_name": "symbol"})
    out.index.name = "ensembl_gene_id"
    cur = ROOT / "data/curation"
    out.to_csv(cur / f"gene_universe_{model}.tsv", sep="\t")

    pc_all = set(ref.index[(ref.biotype == "protein_coding") & ref.seqname.isin(PRIMARY)])
    rows = []
    for gse, gs in genesets.items():
        others = set.intersection(*[v for k, v in genesets.items() if k != gse])
        rows.append({
            "gse": gse, "role": reg["studies"][gse]["role"], "genes": len(gs),
            "protein_coding_present": len(gs & pc_all),
            # genes every OTHER cohort has but this one lacks = how much this cohort shrinks the universe
            "universe_loss_due_to_this_cohort": len(others - gs),
            "protein_coding_loss_due_to_this_cohort": len((others - gs) & pc_all),
        })
    cov = pd.DataFrame(rows)
    cov.to_csv(cur / f"gene_universe_{model}_coverage.tsv", sep="\t", index=False)

    sym2id = {s: g for g, s in ref.gene_name[ref.seqname.isin(PRIMARY)].items() if s}
    key = pd.DataFrame({gse: {k: sym2id.get(k) in gs for k in KEY_GENES}
                        for gse, gs in genesets.items()})
    key["in_universe"] = [sym2id.get(k) in universe for k in KEY_GENES]
    key.index.name = "symbol"
    key.to_csv(cur / f"gene_universe_{model}_key_genes.tsv", sep="\t")

    print(f"universe: {len(out)} genes; biotypes: {out.biotype.value_counts().head(6).to_dict()}")
    print(f"protein-coding genes in universe: {(out.biotype == 'protein_coding').sum()} "
          f"of {len(pc_all)} on the primary assembly")
    print(cov.to_string(index=False))
    missing = key.index[~key.in_universe].tolist()
    print("key genes missing from universe:", missing or "none")
    for gse, gs in extra.items():  # cohorts that do not define the universe (e.g. ablation sets)
        miss = universe - gs
        print(f"{gse} (not universe-defining): covers {len(universe) - len(miss)}/{len(universe)} "
              f"universe genes; missing protein-coding: {len(miss & pc_all)}")
        pd.Series(sorted(miss), name="ensembl_gene_id").to_csv(
            cur / f"gene_universe_{model}_missing_in_{gse}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
