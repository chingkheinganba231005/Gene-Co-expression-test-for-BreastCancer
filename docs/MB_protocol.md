# Model B — relapse after standard treatment, and the blood phase (pre-declared 2026-12-03)

Declared before any relapse or blood data was downloaded. Model B is a separate question from
Model A: not "will chemotherapy clear the tumour before surgery?" but "after standard treatment,
will the cancer come back?". The decision it would inform is how much adjuvant treatment a
patient needs. The traditional tools are clinical: stage, grade, nodes, age, receptor status
(for example PREDICT or the Nottingham Prognostic Index). Model B is only worth building if it
adds to them.

## B1. Data
| role | cohort | content |
|---|---|---|
| development | **SCAN-B** (GSE202203) | ~3,200 primary tumours, RNA-seq raw counts, relapse-free interval (RFI), treatment, stage, grade, nodes, age; population-based (Sweden) |
| development | **TCGA-BRCA** (GDC) | ~1,000 tumours, RNA-seq counts, progression-free interval (PFI), stage, age |
| **locked test** | **METABRIC** (cBioPortal) | ~1,900 tumours, Illumina HT-12, relapse-free status/time, NPI, grade, nodes, size, treatment. Not downloaded until the Model B final test. |
Only the surgical (pre-adjuvant) specimen is used. Patients given neoadjuvant therapy are
excluded (that is Model A's population). Duplicates between SCAN-B series are removed by
patient ID.

## B2. Endpoint
Relapse = any recurrence (local, regional or distant) or death from breast cancer where
recorded; otherwise the cohort's relapse-free interval. Follow-up censored at 10 years. Primary
metric: **Harrell's C within cohort × subtype** (patient-weighted). Secondary: time-dependent
AUC at 5 years.

## B3. Features and models (the same single-sample machinery as Model A)
- **B0 clinical:** age, tumour size / T, nodes (0, 1–3, 4+), grade, subtype, adjuvant
  chemotherapy / endocrine / anti-HER2 received. This is the traditional baseline.
- **B1:** B0 + prolif, immune, er, her2amp (the Model A v2 signatures).
- **B2:** B1 + stable network-v2 hub scores.
Cox models, baseline hazard stratified by cohort × subtype, L2 penalty tuned by
cross-validation inside the development cohorts. Development estimates: train on SCAN-B → test
on TCGA, and the reverse.

## B4. Decision rule (fixed now)
B1 is carried to the locked test if its C-index gain over B0 has a bootstrap 95% CI above 0 in
both directions of the development swap. B2 replaces B1 only if its gain over B1 has a CI above 0
in both directions. **Primary locked hypothesis:** in METABRIC, the chosen model's C within
subtype exceeds B0's (refitted on development data, frozen) with a bootstrap CI above 0.

## B5. Blood phase (exploratory, not a model yet)
Public blood data with treatment outcomes are small: GSE201085 (PBMC RNA-seq, 58 patients with
neoadjuvant response). With no public cohort having paired tumour and blood, late fusion with
Model A **cannot be validated** now. The blood phase is therefore limited to:
1. a GEO screen for blood (PBMC, whole blood, cfRNA, ctDNA expression) breast cancer cohorts
   with response or relapse;
2. on GSE201085, a single pre-declared association test: do the immune signature and
   monocyte abundance in blood relate to pCR (Mann–Whitney, two-sided)? Reported as
   hypothesis-generating;
3. a written design for a paired tumour + blood cohort, which needs a clinical partner (P3.6).

Outputs: `docs/reports/MB_*.md`, `data/curation/mb_*.tsv`.

> *Amendment 1 (2026-12-03, before any blood data was downloaded).* Definitions for B5.2, fixed
> now: **immune signature** = the Model A `immune` gene set, scored by singscore on within-sample
> ranks (as in the tumour). **Monocyte abundance** = singscore of CD14, FCN1, LYZ, S100A8, S100A9,
> VCAN, CSF1R, CD68 (classical monocyte markers; FCN1 is outside the frozen gene universe, so 7 genes are scored). Patients: pre-treatment blood samples with a pCR /
> residual-disease label; one sample per patient (the earliest). Two tests, Mann–Whitney two-sided,
> reported with the rank-biserial effect size and AUROC; no correction claimed beyond reporting both
> p-values. If GSE201085 has no pre-treatment time point or no pCR label, that is reported and no
> substitute test is run. Grade is not recorded in TCGA-BRCA; there it is centred to 0 and adds
> nothing (declared before any model was fitted). The 5-year time-dependent AUC is computed only if
> the cohort's follow-up allows it (more than half of event-free patients followed ≥ 5 years);
> otherwise it is reported as not estimable.

> *Amendment 2 (2026-12-04, before any new relapse data was downloaded).* **A second development
> attempt with longer follow-up.** The first development (SCAN-B ↔ TCGA) did not accept B1, mainly
> for lack of power (median follow-up ≈ 2 years among event-free patients; 246 events). METABRIC
> stays locked. This amendment adds public Affymetrix cohorts with long follow-up and declares a
> new development rule. It is a second attempt, and the report must say so.
>
> **A2.1 Cohorts.** Public GEO series on GPL96 or GPL570, primary operable breast cancer, tumour
> taken at surgery before any systemic treatment (no neoadjuvant therapy), ≥ 100 patients, a
> relapse-type endpoint (distant metastasis-free, relapse-free, disease-free, or breast-cancer-
> specific survival) with time, and **at least two of T (or size), N, grade recorded**. Candidates,
> to be confirmed from series annotations only (field names and value sets, no endpoint values):
> GSE7390 (TRANSBIG), GSE11121 (Mainz), GSE21653 (Marseille), GSE20685 (Taiwan), GSE42568 (Dublin),
> GSE45255, GSE3494 (Uppsala), GSE6532 (tamoxifen-treated, three centres), GSE17705, GSE12093,
> GSE1456 (Stockholm), GSE58812 (TNBC). Excluded in advance: GSE2034 (no T or grade), GSE96058
> (SCAN-B, overlaps GSE202203), GSE25066 and every other neoadjuvant series (Model A), and
> anything from METABRIC. Duplicated patients between series (expression rank r > 0.99 on the same
> platform) are kept once.
>
> **A2.2 Variables.** Endpoint as given, in the order DMFS > RFS/DFS > disease-specific survival
> when a series has several (closest to distant relapse first); censored at 10 years. Subtype: ER
> (and PR) as recorded; HER2 from IHC/FISH where recorded, otherwise from ERBB2 RNA by the P2 rule
> (two-component mixture within the cohort). T from size (≤ 2 cm 1, ≤ 5 cm 2, > 5 cm 3) when only
> size is given; N 0 / 1 (1–3 nodes or "positive") / 2 (≥ 4); grade 1–3; age in decades.
> Treatment: series descriptions give it per cohort (e.g. untreated, tamoxifen only); recorded per
> patient where available. Missing clinical values → stratum mean (0 after centring), as before.
> Features: prolif, immune, er, her2amp by singscore on within-sample ranks (the frozen sets).
>
> **A2.3 Development rule.** Leave-one-cohort-out over all development cohorts (SCAN-B, TCGA and
> the array cohorts): each cohort is predicted by B0 and B1 fitted on all the others (Cox, baseline
> stratified by cohort × subtype, L2 tuned by 5-fold CV inside the training data, as before).
> Metric: Harrell's C within cohort × subtype, patient-weighted, pooled over held-out cohorts.
> **B1 is accepted if the pooled ΔC (B1 − B0) has a bootstrap 95% CI above 0** (2,000 resamples
> within cohort × subtype × event) **and ΔC > 0 in at least half of the held-out cohorts.** B2 is
> not re-tested (it lowered C in both directions of the first development). If B1 is accepted it
> is refitted on all development cohorts, frozen with B0, and only then is METABRIC opened, with
> the B4 primary hypothesis unchanged. The 5-year time-dependent AUC is reported where Amendment 1
> allows it.
