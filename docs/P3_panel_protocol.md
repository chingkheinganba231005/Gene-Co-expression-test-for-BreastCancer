# P3.3 — can a small gene panel replace the transcriptome? (pre-declared 2026-12-03)

Declared before any panel feature was computed. A clinical test runs on one fixed assay, most
likely a targeted RNA panel on FFPE biopsies. This checks, in silico on the v2 development data,
whether the v2 model keeps its performance when it only sees the genes such a panel would carry.

## Panel
The model genes present on the TRYPHAENA NanoString codeset (GPL24546), so that the v2 locked
panel test (GSE109710) can use exactly the same definition:
- `prolif`: 11 of 11 genes; `immune`: 10 of 18 (CMKLR1, CXCR6, HLA-DQA1, HLA-DRB1, HLA-E, NKG7,
  PSMB10, TIGIT absent); `her2amp`: ERBB2, GRB7; `er`: ESR1, PGR, GATA3, FOXA1, XBP1, NAT1,
  SLC39A6, MAPT.
- Reference (housekeeping) genes: the codeset's 11 — ACTB, TFRC, VPS33B, RPLP0, CLTC, GUSB, PPIA,
  UBC, TMEM55B, GAPDH, TUBB.

## Panel features
Feature = mean log2 expression of the set's panel genes − mean log2 expression of the reference
genes present (at least 8 of 11) — the usual ΔCt-style normalisation of a panel assay. Arrays use
their log2 values; RNA-seq uses log2(CPM + 1).

## Checks (development data, the v2 form chosen in P3.4)
1. Agreement: per cohort, Pearson r between each panel feature and its transcriptome singscore,
   and between the panel model's and the transcriptome model's LOCO scores.
2. Discrimination: the same LOCO procedure with panel features in place of transcriptome features.
**Pass** if the median per-cohort r of the model scores is ≥ 0.95 *or* the panel model's AUROC
within cohort × subtype is within 0.01 of the transcriptome model (bootstrap CI of the difference
above −0.02), overall and within HER2+.

Outputs: `docs/reports/P3_panel.md`, `data/curation/p3_panel*.tsv`.
