# O6 — module annotation protocol (pre-declared 2026-12-03)

Purpose: give each module of the final network (`data/processed/o5_centered/all`) a biological
**label** for interpretation. Annotations are never used as model features or for selecting
modules, so they are computed once on the final network (not inside LODO folds).

## Gene-set sources (versions pinned in `data/curation/annotation_manifest.tsv`)
- **MSigDB Hallmarks** (50 sets; latest release, human symbols → Ensembl via the O3 mapper).
- **Reactome**, all hierarchy levels (`Ensembl2Reactome_All_Levels.txt`, Homo sapiens; native Ensembl IDs).
- **GO Biological Process** (GOA human GAF + `go-basic.obo`). Annotations are propagated up
  `is_a` and `part_of`; `NOT`-qualified annotations and IEA-only annotations are excluded.
  Gene symbols → Ensembl via the O3 mapper.

## Test
- Universe/background: the 5,000 genes that entered the network (not the genome).
- Gene sets restricted to the background; tested only if 10–500 genes remain.
- One-sided hypergeometric test (over-representation) per module × set.
- Benjamini–Hochberg FDR **within each source and across all modules**; significant at q < 0.05.
- Effect size reported: fold enrichment and overlap count.

## Module label (deterministic)
1. Most significant Hallmark with q < 0.05; else
2. most significant Reactome pathway with q < 0.05; else
3. most significant GO BP term with q < 0.05; else
4. `unannotated`.
Top 5 terms per source per module are reported alongside, so the label is never the only evidence.
