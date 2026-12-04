# Literature check for the Model A paper (December 2026)

**Scope.** This was a targeted search, not a systematic review. I searched PubMed and the web for the
closest prior work on each claim the paper might make. Every reference cited in the manuscript was
then fetched from PubMed by its DOI (`tools/fetch_refs.py` → `refs.json`), so author lists, titles,
volumes and pages come from PubMed itself, not from memory. One DOI I had from memory was wrong (the
McShane *Nature* paper); the PubMed check caught it.

## What is already known (we must cite it and not claim it)

| Topic | Key work | What it means for our claims |
|---|---|---|
| The biology | Desmedt 2008; Ignatiadis 2012 (JCO; 996 patients, 8 datasets, 17 modules: the immune module tracks pCR in all subtypes); Denkert 2018 (TILs, 3,771 patients); Hatzis 2011 | Proliferation, immune, ER and HER2 signals predicting pCR is established. Our scores rediscover them. **No novelty in the biology.** |
| HER2+ tests | HER2DX (Prat 2020 *Lancet Oncol*; Prat 2022 *EBioMedicine*); PAM50 HER2-enriched (Prat 2014, NOAH) | A commercial genomic test for exactly our target group already exists, validated in trial cohorts. We must position against it, **not compete on accuracy**. |
| Multi-cohort transcriptomic predictors | **BRIDGE** (Cantore 2026 *Ann Oncol*: trained on 10 datasets, tested on 24; AUC 0.77 HER2+, 0.73 TNBC, 0.84 ER+/HER2−); Zhang 2026 *Front Oncol* (HER2−, five-gene neural network trained on I-SPY2, AUC 0.773 over 9 external GEO cohorts); Sammut 2022 *Nature* (multi-omic, AUC 0.87 in 75 patients); Fekete 2019 (ROCplot, 3,104 patients) | Others report **higher AUCs** than ours. The numbers are not directly comparable: most pool patients across subtypes or cohorts, whereas we compute AUROC within cohort × subtype, which removes the easy signal from subtype and site. Their test cohorts very likely overlap ours, since all come from the same public archives. **We do not claim better accuracy.** |
| Single-sample / rank methods | singscore (Foroutan 2018); AIMS (Paquet 2015); k-TSP for TNBC pCR (Omar 2023); batch effects and ComBat (Leek 2010; Johnson 2007) | Rank-based single-sample scoring is an existing method. Our contribution is using it at scale (24 cohorts, 8 platforms) with **no batch correction at all**, because a clinical test scores one patient. Others (e.g. a 2026 GEO study) use ComBat, which needs a batch of patients. |
| Overfitting of signatures | Venet 2011 (most random signatures are prognostic) | Motivates pre-registration and locked tests. |
| Validation standards | Simon 2009 (prospective-retrospective designs); McShane 2013 (omics predictor criteria); TRIPOD+AI 2024; Nosek 2018 (preregistration) | Locked, pre-specified validation is standard for **commercial assays in trial samples**. It is uncommon in academic multi-cohort development work from public data. We say "to our knowledge", because this search was not systematic. |
| Heterogeneity and calibration | Debray 2015; Riley 2016; Van Calster 2019; Riley 2021 (sample size for external validation) | Supports our report of between-cohort heterogeneity (τ) and our sample-size reasoning. |
| Clinical context | Cortazar 2014 (pCR and outcome); KATHERINE (von Minckwitz 2019); TAILORx (Sparano 2018); MINDACT (Cardoso 2016) | Residual disease after HER2+ neoadjuvant therapy already triggers T-DM1. So a pre-treatment "likely residual disease" flag matters only if it changes treatment *before* surgery. This is the intended-use question the Discussion must raise. |

## Claims the paper can make (worded as below)

1. **Design.** Hypotheses, candidate models, decision rules and test sets were fixed in version-controlled
   protocols before each analysis. The test sets were opened once with the model frozen. To our
   knowledge this is uncommon among published transcriptomic pCR predictors built from public data.
2. **Single-sample transfer.** Scores computed from within-sample ranks on a fixed gene universe ranked
   patients in held-out cohorts across 8 platforms with no batch correction. Discrimination was modest
   (within-stratum AUROC 0.68 overall, 0.66 in HER2+).
3. **Locked test.** Discrimination replicated in HER2+ anti-HER2-treated patients (AUROC 0.667,
   p = 0.0015), but the pre-declared primary criterion (top-fifth enrichment) was **not met**
   (+13 points, CI −4 to +30; 28 patients in the top fifth).
4. **Transportability.** Rankings transferred, but absolute probabilities did not (between-cohort SD of
   the intercept τ = 0.67 on the logit scale). Fixed percentile cut-offs failed on a platform without its
   own reference. This is a concrete lesson for test developers.
5. **Panel.** A rank-over-codeset panel version matched the transcriptome score (median r 0.96) and gave
   AUROC 0.650 on real NanoString data from TRYPHAENA. This was a second, separately declared attempt;
   the first panel approach failed, and both are reported.
6. **Negative results.** Stable co-expression modules added nothing (+0.003 AUROC). Confirming the
   top-fifth claim needs about 400 HER2+ patients (simulation).

## Claims the paper must not make

- "First" anything, or better accuracy than HER2DX, BRIDGE or other models.
- Clinical utility or readiness for individual treatment decisions.
- Direct AUROC comparisons across studies with different metrics or cohorts.
- That the protocol was externally registered: it was timestamped in git, not lodged on OSF or a
  similar registry.

## Gaps in this check

- Not a systematic review. A reviewer may know a closer pre-registered pCR study.
- HER2DX pooled AUCs (about 0.75 in a 2023 pooled analysis) were seen only in search summaries. The
  paper therefore cites HER2DX qualitatively, with no AUC number.
- The npj Breast Cancer and Breast Cancer Research and Treatment author-guideline pages require a login
  that I could not use, so the format follows the confirmed Nature Portfolio conventions (see
  `outline.md`). Check the official page before you submit.
