# Roadmap

## Phase 1: Data acquisition
- Download TCGA RNA-seq (STAR counts) + clinical metadata from the GDC API.
- First cohort: **TCGA-BRCA** (breast; ~1,100 tumors, ~110 matched normals).
  Later: LUAD, KIRC, COAD for cross-cancer comparison.

## Phase 2: Preprocessing and QC
- Gene filtering (low expression, low variance), normalization (TPM/log2 or VST).
- Batch/purity checks, outlier sample detection (hierarchical clustering, PCA).

## Phase 3: Co-expression network (WGCNA-style)
- Soft-thresholding power selection (scale-free fit).
- Adjacency → topological overlap matrix (TOM) → hierarchical clustering → dynamic tree cut.
- Module eigengenes; merge similar modules.
- Differential co-expression: tumor vs. normal networks.

## Phase 4: Biomarker discovery
- Module–trait correlation (tumor/normal, stage, subtype, survival).
- Hub genes (intramodular connectivity, module membership).
- Enrichment analysis (GO / KEGG / MSigDB Hallmarks).
- Module preservation in held-out cohorts / GEO datasets.

## Phase 5: AI models
- Features: module eigengenes and hub genes (compared against all-gene baselines).
- Models: regularized logistic regression, random forest, XGBoost.
- Nested cross-validation; untouched test split; external validation on GEO.
- Explainability with SHAP.

## Phase 6: Web app
- FastAPI backend serving the trained pipeline.
- UI: upload an expression profile → QC → module scores → prediction + explanation.
- Network/module visualizations.

## Phase 7: Hardening
- Tests, reproducible configs, model cards, documented limitations.
