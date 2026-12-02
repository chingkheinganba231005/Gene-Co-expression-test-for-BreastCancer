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

**Decision pending:** which definition of "resistant"
- **A. Neoadjuvant response:** 1 = residual disease after neoadjuvant chemotherapy
  (no pCR / RCB-I–III), 0 = pCR (RCB-0). Pre-treatment biopsy; no follow-up time needed.
- **B. Relapse after adjuvant therapy:** 1 = recurrence within N years of standard treatment,
  0 = recurrence-free with ≥ N years of follow-up; patients censored before N years are excluded.

A and B are different biological questions and must not be mixed in one label.

## Gene identifiers
- Target: Ensembl gene ID (unversioned), Ensembl release pinned in config.
- Symbols are resolved via HGNC current + previous + alias symbols; conflicts logged.
- Per-study mapping audit: mapped / collapsed (many→one, counts summed) / ambiguous / unmapped.
