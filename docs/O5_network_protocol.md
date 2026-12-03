# O5 — consensus co-expression network protocol (pre-declared 2026-12-03)

Fixed before any network was built. Applied identically inside every LODO fold
(fit on the fold's training studies only) and once on all training studies for the final model.
No outcome labels are used anywhere in O5.

## Input
- Representation: O4 decision (`data/curation/representation_A.txt`) —
  length-normalized expression → per-sample rank–length trend removal → within-sample ranks.
  Networks are built in the same space the features are later scored in.
- Samples: `role == train`, `include == True`, of the fold's training studies.

## Gene filter (inside fold)
1. Expressed: value > 0 in ≥ 50% of samples **in every** training study of the fold.
2. Variable: rank genes by the median (across the fold's studies) of the within-study
   variance of the representation; keep the top **5,000**.

## Per-study network (WGCNA definitions)
- Similarity: Spearman correlation across samples within one study.
- Signed adjacency: a = ((1 + cor) / 2)^β.
- Soft threshold β: smallest power in {1..20} with signed scale-free fit R² ≥ 0.80
  (WGCNA `pickSoftThreshold`, `networkType = "signed"`, 10 connectivity bins); if none
  reaches 0.80 in a study, β = 12 (WGCNA FAQ default for signed networks). Each study gets
  its own β.
- Signed TOM (`TOMType = "signed"`).

## Consensus
- Calibration: each study's TOM scaled to a common 0.95 quantile
  (WGCNA `networkCalibration = "single quantile"`).
- Consensus TOM = element-wise minimum across studies (`consensusQuantile = 0`).

## Modules
- Average-linkage hierarchical clustering on 1 − consensus TOM.
- Dynamic tree cut: hybrid method, `deepSplit = 2`, `minClusterSize = 30`,
  `pamRespectsDendro = FALSE`.
- Merge modules whose consensus eigengenes correlate > 0.75 (`mergeCutHeight = 0.25`),
  consensus over studies = minimum correlation.
- Module pruning/reassignment: WGCNA `blockwiseConsensusModules` defaults, stated explicitly:
  `minCoreKME = 0.5`, `minCoreKMESize = minModuleSize / 3`, `minKMEtoStay = 0.2`,
  `reassignThresholdPS = 1e-4`. Single block (`maxBlockSize` > number of genes).
- Unassigned genes (grey) are not a module.

## Hubs
- Per-study kME = Spearman correlation of a gene with its module eigengene in that study.
- Consensus kME = minimum across studies (a hub must be a hub everywhere).
- Hub set per module: top **min(25, module size)** genes by consensus kME with consensus kME ≥ 0.5.

## Stability (reported, not used for selection)
- Final all-training-data network only (per-fold bootstraps would cost ~250 network builds):
  50 bootstrap resamples of samples within study → module-assignment Jaccard with the
  reference modules; modules with median best-match Jaccard < 0.5 flagged as unstable.

## Implementation
R package WGCNA (CRAN) via `Rscript` when available; otherwise a Python port validated
against R. Versions are recorded with every run.
Spearman is implemented exactly as Pearson correlation on per-gene ranks across the study's
samples (WGCNA consensus functions accept only Pearson/bicor), so the standard WGCNA
functions are used unmodified.
Amended 2026-12-03 before any network was built: pruning defaults made explicit; stability
restricted to the final network.

## Amendment 1 (2026-12-03, after the first LODO run; no outcome labels used)
Observation: module granularity depended on the subtype mix of the fold's studies (holding out
the TNBC-only GSE341672 merged 7 luminal/ER modules into one; modules per fold 17/15/19/20/6;
median cross-fold containment 0.67). In mixed-subtype studies, co-expression is dominated by
between-subtype differences, which the baseline model (R1) already contains.

Candidate: **subtype-centered networks** — within each study, subtract each gene's mean within
its clinical subtype from the representation, then compute Spearman correlation as before.
Identical gene lists per fold (only the correlation input changes). The online path is
unchanged (modules only define gene sets; patients are scored on their own sample).

Adoption rule, fixed before running the candidate: adopt if BOTH
(a) median over final modules of the median cross-fold containment is higher, and
(b) the standard deviation of the number of modules across the 4 LODO folds is lower,
than under the original protocol. Otherwise keep the original protocol.

**Amendment 1 outcome:** adopted (both criteria met) — `docs/reports/O5_amendment1.md`, including
caveats on the criteria. All downstream steps use `data/processed/o5_centered`.
