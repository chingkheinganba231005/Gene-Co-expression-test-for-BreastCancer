# Curation rules (breast cancer, RNA-seq)

Every study and sample decision is logged with one of the reason codes below.

## Study-level inclusion
| Rule | Requirement | Reason code if failed |
|---|---|---|
| Species / disease | Human primary breast cancer | `WRONG_DISEASE` |
| Assay | Bulk RNA-seq (not single-cell, spatial, miRNA-only, targeted panels) | `WRONG_ASSAY` |
| Tissue | Patient tumour tissue (biopsy or resection); no cell lines, PDX, organoids | `WRONG_TISSUE` |
| Outcome | A treatment-outcome field that can be mapped to the harmonized label | `NO_OUTCOME` |
| Size | ≥ 30 labelled patients **and** ≥ 5 in each class | `TOO_FEW` |
| Raw data | Raw counts (gene-level) or FASTQ in SRA/ENA | `NO_RAW` |
| Integrity | Files download, checksums/parse OK, sample IDs match metadata | `INTEGRITY` |
| Duplicates | Not a re-upload/subset of an already-included cohort | `DUPLICATE` |

## Sample-level inclusion
- Tumour sample taken **before** the treatment whose outcome is the label.
- One sample per patient (keep the pre-treatment sample; log the rest as `REPLICATE`).
- Label present after harmonization, else `NO_OUTCOME`.
- Passes expression QC (library size, detected genes, outlier check), else `QC_FAIL`.

## Label harmonization
`resistant = 1`, `sensitive = 0`. One label definition per model (see the decision below);
each study gets a mapping table `original field/value → harmonized label` in
`data/curation/label_maps/<study>.tsv`.

**Decision (2026-12-02):** two separate models, built in order A then B. Labels are never mixed.
- **A. Neoadjuvant response:** 1 = residual disease after neoadjuvant chemotherapy
  (no pCR / RCB-I–III), 0 = pCR (RCB-0). Pre-treatment biopsy; no follow-up time needed.
- **B. Relapse after adjuvant therapy:** 1 = recurrence within N years of standard treatment,
  0 = recurrence-free with ≥ N years of follow-up; patients censored before N years are excluded.

A and B are different biological questions and must not be mixed in one label.

Model A specifics:
- "Standard treatment" = anthracycline- and/or taxane-based neoadjuvant chemotherapy,
  ± platinum, ± anti-HER2 therapy for HER2+ disease. Endocrine-only neoadjuvant studies are excluded.
- pCR = ypT0/is ypN0 where reported; RCB-0 counts as pCR. Studies using breast-only pCR
  definitions are kept but flagged (`pcr_definition` column).
- Clinical subtype (ER/PR/HER2 or TNBC/HER2+/HR+HER2-) is a required covariate; performance
  is reported overall and within subtype to detect a model that only learns subtype.
- Pre-treatment biopsies only; on-treatment and post-treatment samples are excluded (`WRONG_TIMEPOINT`).

## Gene identifiers (O3)
- Target: Ensembl gene ID (unversioned), **Ensembl release 116**; HGNC snapshot and NCBI
  gene2ensembl pinned by sha256 in `data/curation/gene_mapping/reference_manifest.tsv`.
  Rebuild with `python -m coexpr.curation.fetch_references`.
- Ensembl inputs: version suffix stripped; IDs absent from release 116 resolved through the
  Ensembl stable-ID history (unique replacement only; responses cached for reproducibility).
- Symbol inputs: current HGNC symbol → Ensembl gene name → previous symbol → alias
  (exact, then case-insensitive), then repairs: Excel dates (`1-Mar`), R name mangling
  (`MT.CO3` → `MT-CO3`), NCBI `LOC<id>` via Entrez, R duplicates (`GENE.1`).
- **Many-to-one rule:** a direct mapping (current Ensembl ID / current symbol) always wins.
  A rescued feature that lands on a gene already measured directly is a distinct locus in
  the source annotation → `redundant`, not summed. Collisions among rescued features only
  (e.g. retired IDs merged into one gene) are summed on the linear scale → `collapsed`.
- **One-to-many (ambiguous):** logged and dropped. Never "first match".
- Every input feature is in `data/curation/gene_mapping/<GSE>_audit.tsv` with status
  mapped / collapsed / redundant / ambiguous / unmapped; per-study totals in `summary.tsv`.
- **Gene universe:** Ensembl genes (primary assembly) present in every training and
  external-test cohort (`data/curation/gene_universe_A.tsv`). Uses gene presence only — no
  expression values or labels. Adding cohorts requires recomputing it and everything downstream.

## Sample QC rule (pre-declared 2026-12-03, label-blind)
Computed on the fixed gene universe (`gene_universe_A.tsv`), never using outcome labels.

| Rule | Applies to | Threshold | Reason code |
|---|---|---|---|
| Depth | count cohorts | ≥ 1,000,000 counts assigned to universe genes | `QC_DEPTH` |
| Complexity | count cohorts | ≥ 50% of universe genes with count ≥ 1 | `QC_COMPLEXITY` |
| Expression outlier | all cohorts | median within-study Spearman correlation to other samples not below study median − 5 × MAD | `QC_OUTLIER` |
| Replicates | all cohorts | one sample per patient: keep the replicate with the largest universe library size | `REPLICATE` |

- Failing samples are kept out of training and evaluation and listed in the quarantine set
  (`role: quarantine`) for degradation / low-depth stress tests.
- Author QC flags (e.g. GSE341672 `qc status`) are respected in addition (`QC_FAIL_AUTHOR`).

## Cross-study duplicate check
Within-sample ranks on the gene universe; Spearman correlation for every pair of samples
from different studies. Pairs far above the cross-study background (and close to technical-
replicate level) are flagged and resolved by metadata before any modelling.
GSE191127 (excluded, same group as GSE192341) is included in the check.
