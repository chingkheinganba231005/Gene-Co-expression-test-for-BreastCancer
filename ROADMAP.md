# Roadmap

Goal: predict **treatment resistance** (relapse / non-response after standard therapy)
for one cancer type from tumour gene expression, via co-expression pathway scores,
with per-patient explanations and drug–target matches.

Two phases:
- **Offline** — run once. Every fitted setting (gene filters, normalization
  references, batch parameters, modules, scorers, model weights) is **frozen** into
  versioned artifacts.
- **Online** — web app. A new patient sample is processed with the frozen artifacts only.

Leakage rule: **anything fitted from data is fitted inside the training folds only.**
Each leave-one-dataset-out (LODO) held-out study is processed with the *online*
procedure, so every LODO fold is a rehearsal of deployment at a new hospital.

---

## OFFLINE

### O1. Data collection (GEO, ENA/SRA, TCGA/GDC, recount3/ARCHS4)
- Search for studies of the chosen cancer with a treatment-outcome label.
- Prefer uniformly reprocessed RNA-seq (recount3/ARCHS4 from SRA/ENA) or raw CEL files for arrays.

### O2. Curation and integrity
- File integrity: checksums, parseable matrices, sample counts match metadata.
- Exclusion rules (logged per sample/study): no treatment outcome, wrong tissue,
  too few patients, no raw data (counts/CEL/FASTQ).
- Label harmonization: one written definition of "resistant" (e.g. relapse/refractory
  within N months of standard therapy); per-study mapping table from original fields.
- Curated database: samples × (study, platform, tissue type, preservation, label, clinical covariates).

### O3. Gene identifier mapping
- Map everything to Ensembl gene IDs (unversioned) using HGNC including previous/alias symbols.
- Audit report per study: mapped, many-to-one collapsed, ambiguous, unmapped — nothing dropped silently.

### O4. Normalization (choice depends on platform)
- RNA-seq counts: DESeq2 median-of-ratios + VST. **Freeze**: gene geometric-mean
  reference and dispersion trend, so a single new sample can be transformed identically.
- Microarray: RMA from CEL (frozen RMA reference for single-sample use).
- Mixed platforms: evaluate rank-based within-sample representations.

### O5. Batch correction (reComBat), fitted inside each LODO fold
- Batch = study/lab; outcome label is NOT a covariate.
- New-site strategy (to compare under LODO):
  (a) reference-batch correction using a small site calibration set;
  (b) batch-robust single-sample rank scoring.

### O6. Co-expression network (WGCNA), inside each fold
- Gene filtering (expression/variance), Spearman correlation, soft-threshold power
  (scale-free fit), signed adjacency → TOM → hierarchical clustering → dynamic tree cut.
- Modules, eigengenes, module merging, hub genes (kME, intramodular connectivity).
- Module stability across folds/bootstraps.

### O7. NPM1 neighbourhood
- NPM1 module membership and its co-expression partners.
- Reference NPM1 edge set for the per-patient perturbation check (LIONESS / SSN style).
- (If AML) NPM1 mutation status called from RNA-seq as a covariate/feature.

### O8. Modules → biological pathways
- Hypergeometric enrichment (GO via QuickGO, KEGG/Reactome, MSigDB Hallmarks), FDR control.
- Background = genes that entered the network, not the whole genome.

### O9. Per-sample pathway scores
- Candidates compared under LODO: mean of z-scores (frozen training mean/SD),
  eigengene projection (frozen loadings), rank-based (singscore/ssGSEA).

### O10. Resistance model (LODO)
- Baselines: elastic-net logistic regression; then XGBoost / other ensembles.
- Nested tuning inside training folds; probability calibration (Platt/isotonic) inside folds.
- Metrics per held-out study: AUROC, AUPRC, Brier score, calibration curves; final
  model refit on all data with frozen hyperparameters.
- Explanations: SHAP (linear/Tree SHAP) per pathway.

### O11. Drug–target knowledge base
- Sources: Open Targets, DGIdb, ChEMBL, CIViC, openFDA labels, DrugBank (licence permitting),
  Hong Kong Drug Office (local registration).
- Table: drug ↔ gene/pathway, mechanism, evidence level, approval status, source, version date.

### O12. Freeze
- Versioned artifact bundle + model card (data, cohorts, performance per study, limitations).

---

## ONLINE (web app)

1. Upload patient expression + metadata (platform, preservation, DV200/RIN).
2. QC: RNA quality, gene coverage, out-of-distribution check → affects how the result is reported.
3. Frozen normalization + site adjustment.
4. Pathway scores relative to the training reference.
5. NPM1 co-expression perturbation check (does this tumour follow the usual relationships?).
6. Resistance probability (0–1) with SHAP pathway contributions.
7. Driver genes / outlier pathways → drug matches with evidence levels.
8. Report (research use only), including QC caveats.

---

## LATER
- Add blood-based data (e.g. cfDNA / blood transcriptomics) as an additional modality.
