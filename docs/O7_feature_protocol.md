# O7 — feature protocol (pre-declared 2026-12-03, before any feature–label association is looked at)

All features are **single-sample**: a patient's features depend only on that patient's own
expression vector and on frozen definitions fitted on the training studies of the fold.
Everything fitted from data is fitted **inside each LODO fold** (`lodo_<GSE>`) and, for
deployment, on the `all` fold. O7 never reads outcome labels.

## Input
- Representation (O4): length-normalize → per-sample length-trend removal → within-sample
  ranks on the fixed 18,030-gene universe (ties averaged). Universe genes absent from a sample's
  matrix are treated as unexpressed (count 0) and listed in the coverage report.
- Network (O5, subtype-centered): per fold, `result/modules.tsv`, `result/kme.tsv`, `result/hubs.tsv`.

## (a) Hub-set module scores — `hub_M<k>`
- Gene set: the fold's hubs of module k (top ≤ 25 by consensus kME with kME ≥ 0.5). If fewer than
  10 qualify, the module's top 10 genes by consensus kME are used and flagged (pre-declared
  fallback; currently every module in every fold has ≥ 11 hubs).
- Score: unidirectional **singscore** (Foroutan et al. 2018) on integer within-sample ranks over
  the universe (N genes, n set genes): `(mean rank − (n+1)/2) / ((2N − n + 1)/2 − (n+1)/2) − 0.5`,
  range [−0.5, 0.5]. Ties are averaged (singscore's default is `min`; averaging keeps the score
  identical to the representation's ranks — stated deviation).

## (b) Module coherence — `coh_M<k>`
Frozen per fold and module, from the fold's included training samples, all module genes:
- μ_g = mean over studies of the within-study mean rank of gene g (study-balanced);
  σ_g = √(mean over studies of the within-study variance) (pooled within-study SD).
- Axis w = first principal component (unit norm) of the module genes after within-study
  subtype-centering (as in Amendment 1) and division by σ_g; sign chosen so that w correlates
  positively with the module's hub genes.

Per sample: z_g = (r_g − μ_g) / σ_g; projection a = w·z;
**coherence = a² / ‖z‖²** ∈ [0, 1] — the fraction of the sample's deviation in this module that
lies on the module's co-expression axis (≈ 1/|module| for structureless noise). Low coherence
means the module's genes do not move together as in training (rewiring, degradation or batch);
it is a candidate predictor (rung R3) and a QC/OOD signal (O9).

## (c) Network-guided hub pairs — candidates for k-TSP
- Candidates: all unordered pairs of hub genes from **different** modules of the fold.
- Feature: 1[r_i > r_j] (0.5 on a tie). O7 stores the hub-gene ranks (`hub_ranks.parquet`) from
  which any pair feature is computed; **pair selection uses labels and is therefore done in O8**,
  nested inside the training folds.

## Baseline features (rung R1) — fixed a priori, not fitted
- `prolif`: singscore of the 11-gene PAM50 proliferation index (Nielsen et al. 2010):
  BIRC5, CCNB1, CDC20, NUF2 (CDCA1), CEP55, NDC80 (KNTC2), MKI67, PTTG1, RRM2, TYMS, UBE2C.
- `immune`: singscore of the 18-gene T cell–inflamed expression profile (Ayers et al. 2017):
  CCL5, CD27, CD274, CD276, CD8A, CMKLR1, CXCL9, CXCR6, HLA-DQA1, HLA-DRB1, HLA-E, IDO1, LAG3,
  NKG7, PDCD1LG2, PSMB10, STAT1, TIGIT.
- `subtype` (clinical; TNBC / HER2+ / HR+/HER2−) is added as a covariate in O8.
- Random size-matched gene sets (rung R0) are generated in O10.

## Samples scored per fold
Fold training samples (in-fold), the held-out study (out-of-fold), quarantined training
samples (stress tests only) and GSE163882 (scaling ablation). **BrighTNess (GSE164458) is not
scored until the freeze (O12)**; microarray validation cohorts are scored in O10.

## Label-blind checks (`docs/reports/O7_features.md`)
1. Single-sample guarantee: features of each sample computed alone equal the batch result.
2. Hub score tracks the WGCNA eigengene: within-study Spearman between `hub_M<k>`
   (subtype-centered within study) and the module eigengene.
3. Redundancy: correlation of module scores with `prolif` and `immune` (expected high for the
   proliferation and immune modules; this is what R2 vs R1 must overcome).
4. Batch sensitivity: fraction of each feature's variance explained by study (η²), training
   studies and GSE163882.
5. Coherence vs its noise expectation (1/|module|), per study.
6. Fold-module correspondence: each fold module matched to the final-network module with the
   highest Jaccard overlap (for interpretation only).
