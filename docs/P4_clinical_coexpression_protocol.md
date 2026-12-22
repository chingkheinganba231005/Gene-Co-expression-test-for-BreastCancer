# Phase 4 — Single-Sample Gene Co-Expression & Clinical Trial Readiness Protocol (`Model A v3` & `Model B v2`)

> **Pre-declared before downloading or opening any Phase 4 locked external validation cohort.**
> **Regulatory notice:** Research and pre-clinical trial validation package. Prospective wet-lab analytical validation (CLIA / ISO 15189) and IRB-approved prospective clinical validation are required prior to interventional patient management.

---

## 1. Root-Cause Audit of Phases 1–3 Negative Results

1. **First-order summary masked second-order co-expression (`O10a`, `O10b`, `P2.3`, `P3.4 V3`, `Model B B2`):**
   Earlier phases discovered WGCNA modules across cohorts but scored each patient by the **mean within-sample rank (`singscore`)** of module hub genes. In bulk breast biopsies, the largest unsupervised variance modules (`M1` leukocyte infiltration, `M3` mitotic cell cycle) have first-order means nearly collinear with the baseline `immune` ($\rho = 0.86$) and `prolif` ($\rho = 0.94$) signatures, yielding $\Delta\text{AUROC} \approx 0.000$ to $+0.003$. True **second-order single-sample co-expression**—pairwise pathway antagonism/synergy, intra-circuit transcriptional coherence, and differential gene-pair coupling—was never represented in Phase 2/3 models.
2. **Shared subtype-agnostic slopes & coupled L2 regularization (`P3.4 V2`):**
   Forcing identical `prolif` and `immune` slopes across `HR+/HER2−`, `HER2+`, and `TNBC`, omitting `HR+/HER2−` luminal coherence and `TNBC` LAR/mesenchymal resistance circuits, and applying one global L2 penalty across 72 stratum intercepts, 6 regimen indicators, and biological features over-shrank shared slopes and reduced `HR+/HER2−` discrimination (`0.748 → 0.736`).
3. **18,030-gene background tail broke cross-platform percentile transportability (`P3_decision`, `P3_locked_test`):**
   Ranking ~40 biomarker genes against 18,030 universe genes made raw `singscore` quantiles sensitive to platform-specific zero inflation and probe background (shifting `BrighTNess` RNA-seq log2 upward and `GSE130786` Agilent two-colour downward), and prevented `Model A v2` from scoring targeted clinical panels (`TRYPHAENA` NanoString) directly.
4. **Underpowered HER2+ locked test (`n = 141`, 28 patients in top fifth):**
   Evaluating `A_v2` (arrays, $n = 141$) and `A_v2_panel` (`TRYPHAENA` NanoString, $n = 173$) separately split the HER2+ validation power in half.
5. **Model B (`Relapse`) clinical-penalty boundary & short-follow-up weighting (`MB_development_2`):**
   Penalizing `age, T, N, grade` at the grid ceiling ($\lambda = 1.0$) made `B0` weaker than raw `NPI` (`0.619` vs `0.628`), while 2.1-year-follow-up `SCAN-B` carried 60% of patient-weighted C-index weight despite contributing a small fraction of 10-year relapse events.

---

## 2. Phase 4 Single-Sample Co-Expression & Locked Clinical Panel (`CoExpr-Panel`)

Every patient is scored **strictly from their own biopsy alone** using frozen reference parameters—never using batch correction or other samples from the hospital/site.

### 2.1 Unified Clinical Assay Panel (`CoExpr-Panel`)
A compact (~110–130 gene) panel of high-coverage breast cancer functional modules plus stably expressed endogenous housekeeping anchors (`ACTB, RPLP0, PPIA, GUSB, TFRC, CLTC, UBC, GAPDH, TUBB, VPS33B`), designed to be simultaneously measurable on bulk RNA-seq, microarrays (Affymetrix, Agilent, Illumina), and targeted FFPE clinical panels (NanoString / RT-qPCR / targeted RNA-seq). Within-panel normalized ranks $\tilde{r}_g(x) \in [-0.5, +0.5]$ eliminate unexpressed whole-transcriptome tail shifts across platforms.

### 2.2 Biological Functional Circuits (1st-Order Module Axes)
1. `prolif`: Mitotic / E2F / spindle checkpoint circuit (`BIRC5, CCNB1, CDC20, NUF2, CEP55, NDC80, MKI67, PTTG1, RRM2, TYMS, UBE2C, TOP2A, AURKA, CDK1, CCNB2, DLGAP5, ASPM, NEK2, TTK`)
2. `immune_eff`: Cytotoxic T/NK & chemokine effector circuit (`CD8A, CXCL9, CXCL10, CCL5, GZMB, PRF1, NKG7, STAT1, IDO1, CD27, LAG3, HLA-DRA, HLA-DRB1, HLA-E, TIGIT, CD48, CD53, GZMA`)
3. `ifn`: Type-I interferon response module M8 (`OAS1, OAS2, MX1, ISG15, IFIT1, IFIT3, IFI44L, RSAD2`)
4. `er_lum`: Estrogen receptor luminal differentiation circuit (`ESR1, PGR, GATA3, FOXA1, XBP1, TFF1, CA12, NAT1, SLC39A6, MAPT, SCUBE2, STC2, AGR2`)
5. `her2amp`: 17q12 amplicon & core heterodimer circuit (`ERBB2, GRB7, STARD3, PGAP3, MIEN1, ERBB3`)
6. `stroma_emt`: Desmoplastic CAF / TGF-$\beta$ / ECM exclusion module (`FAP, COL11A1, COL1A1, COL3A1, FN1, POSTN, DCN, PDGFRB, VCAN, MMP11, SULF1, TGFB1, FBN1, SPARC`)
7. `lar_apocrine`: Androgen receptor / luminal-apocrine metabolic circuit (`AR, SPDEF, PIP, FASN, FGFR4, ALCAM, CLCA2, DHCR24`)
8. `survival_ddr`: Anti-apoptotic, drug-efflux & redox survival circuit (`BCL2, MCL1, ABCB1, GSTP1, NQO1, GPX4, GCLC, IGF1R, IRS1, MYC, BRCA1, RAD51`)
9. `basal_stem`: Basal cytokeratin / EGFR plastic circuit (`KRT5, KRT14, KRT17, EGFR, FOXC1, MIA, SFRP1, CD274, TACSTD2`)

### 2.3 True Second-Order Single-Sample Co-Expression Features
1. **Pathway Antagonism & Synergistic Co-Expression Coupling:**
   - `coexpr_imm_stroma_diff` & `coexpr_imm_stroma_prod`: Cytotoxic immune effector vs. CAF/stroma exclusion balance and co-activation product (distinguishing unexcluded immune-hot tumours from stroma-excluded tumours).
   - `coexpr_prolif_surv_diff` & `coexpr_prolif_surv_prod`: Mitotic replication drive vs. `BCL2`/survival block (mitotic-catastrophe vulnerability vs. apoptosis-resistant arrest).
   - `coexpr_her2_er_diff` & `coexpr_her2_er_prod`: HER2 amplicon addiction vs. ER/luminal crosstalk escape.
   - `coexpr_lum_prolif_diff`: Luminal differentiation (`er_lum`) vs. proliferation (`prolif`) uncoupling.
   - `coexpr_tnbc_lar_stroma`: Basal-immune sensitivity (`prolif + immune_eff`) vs. LAR/mesenchymal resistance (`lar_apocrine + stroma_emt`).
2. **Intra-Circuit Single-Sample Co-Expression Coherence (Rewiring Scores):**
   - `coh_er_tf_target`: Concordance between upstream ER master regulators (`ESR1, FOXA1, GATA3`) and downstream estrogen-induced effector targets (`PGR, BCL2, SCUBE2, TFF1, STC2`) plus inverse intra-module rank dispersion—measuring intact vs. rewired/decoherent ER signalling.
   - `coh_her2_circuit`: Internal rank Tightness/concordance across `ERBB2, GRB7, STARD3` amplicon genes, distinguishing uniform true amplification from noisy background expression.
   - `coh_immune_circuit`: Concordance between recruitment chemokines (`CXCL9, CXCL10, CCL5`) and cytolytic granule effectors (`GZMB, PRF1, CD8A, NKG7`).
3. **In-Fold Meta-Analytic Differential Co-Expression Gene Pairs (`DiffCoExpr`):**
   - Continuous rank-difference ($\tilde{r}_i - \tilde{r}_j$) and standardized co-expression product ($z_i \cdot z_j$) gene pairs selected **strictly inside each training fold** via stratified cross-cohort Stouffer meta-analytic $Z$-scores (zero out-of-fold leakage).

---

## 3. Model A v3 Development & Pre-Declared Evaluation Rules

### 3.1 Development Benchmark (Exact 24 Phase-3 Cohorts, $n = 4,305$)
To guarantee an exact apples-to-apples comparison against `Model A v1` (`V0`) and `Model A v2` (`V2`), outer Leave-One-Cohort-Out (LOCO) cross-validation is run over the identical 24 cohorts ($n = 4,305$), tuning regularization strictly by inner LOCO:
- **Rung `V2_ref`:** Frozen Phase-3 `Model A v2` architecture.
- **Rung `P4_M1` (1st-order only):** Subtype-aware 1st-order module scores + unpenalized stratum intercepts + regimen covariates.
- **Rung `P4_C1` (`Model A v3` full co-expression):** `P4_M1` + second-order single-sample co-expression coupling, intra-circuit coherence, and in-fold differential co-expression pairs.
- **Unified Panel Model (`A_v3_panel`):** Same architecture operating strictly on within-panel ranks over `CoExpr-Panel` (~120 genes) so one locked model scores whole-transcriptome RNA-seq, microarrays, and targeted panels alike.

**Pre-declared development acceptance criteria:**
1. **Primary Co-Expression Hypothesis:** `P4_C1` outperforms `P4_M1` (1st-order only) AND `V2_ref` (`Model A v2`) on within-stratum (`cohort × subtype`) AUROC across the 24 LOCO cohorts, with 2,000-rep paired bootstrap 95% CI strictly $> 0$ and conditional permutation $p < 0.05$.
2. **Panel Equivalence & Transportability:** `A_v3_panel` achieves Pearson $r \ge 0.93$ with full-transcriptome `A_v3` and within-stratum AUROC within $0.015$ (or higher), while reducing cross-platform percentile shift.

### 3.2 External Validation (Two Pre-Declared Tiers, Run Once After Freeze)
- **Tier 1 — Historical Phase-3 External Benchmark (`GSE230881-Prospective`, `GSE130786`, `GSE109710` TRYPHAENA; $n = 429$ total, $n = 314$ HER2+ anti-HER2):**
  Evaluated using `Model A v3` / `A_v3_panel` trained strictly on the 24 development cohorts (never fitted on these 3 cohorts). Reported transparently with its Phase-3 provenance.
- **Tier 2 — Brand-New Untouched Phase-4 Locked External Validation Cohorts (never opened in Phases 1–3):**
  1. `GSE230881_DevVal`: Untouched `Training` + `Validation` splits of `GSE230881` (`GPL570`, all subtypes, wP-FEC ± Trastuzumab), deduplicated (`rank r > 0.99`) against all GPL570 cohorts and `Prospective.Validation`.
  2. `GSE76360`: Baseline pre-treatment HER2+ biopsies from the `03-311` preoperative Trastuzumab trial (`GPL6947` Illumina BeadChip).
  3. `GSE173839`: Pre-treatment HER2− FFPE biopsies from the randomized `durvalumab + olaparib + paclitaxel` vs. `paclitaxel` control trial (`GPL20078` Agilent; verified 0% patient overlap with `GSE194040`).
  4. `GSE348499`: Pre-treatment fresh-frozen TNBC neoadjuvant chemotherapy cohort (2026).
  5. Additional candidate series (`GSE260693`, `GSE32603`) included **only if** label-blind curation confirms unambiguous pre-treatment subtype, non-ratio single-channel tumour expression, and $\ge 5$ outcomes per class; otherwise logged with exclusion code prior to evaluation.

**Pre-declared Phase-4 external success criteria:**
1. Within-stratum AUROC $> 0.5$ (one-sided permutation $p < 0.01$) in Tier 2 untouched cohorts and pooled external validation, significantly exceeding `Model A v1` and clinical factors (`K2`).
2. **Actionable Clinical Decision Endpoints:**
   - *Escalation (Top Fifth / High-Risk Tier):* Residual-disease rate significantly above stratum baseline (bootstrap 95% CI of difference $> 0$), both in HER2+ anti-HER2 and across pooled external strata.
   - *De-escalation (Bottom Fifth / Low-Risk Tier):* pCR rate significantly above stratum baseline (bootstrap 95% CI of difference $> 0$).
3. **Clinical Utility:** Positive Net Benefit in Decision Curve Analysis (DCA) across clinically actionable threshold probabilities compared with treat-all, treat-none, and clinical covariates alone.

---

## 4. Model B v2 (10-Year Relapse Risk) Development & External Validation

1. **Architecture fixes (declared prior to fitting):**
   - Separate regularization for clinical covariates (`age, T, N, grade`, weakly regularized $\lambda_{\text{clin}} = 10^{-3}$ so clinical prognostic signal is preserved) vs. genomic + single-sample co-expression features ($\lambda_{\text{bio}} \in [10^{-4}, 10^{2}]$ tuned by inner CV).
   - Add single-sample co-expression features (`er_lum` coherence, `er_lum − prolif` uncoupling, `immune_eff − stroma_emt` exclusion, and subtype-specific slopes).
2. **Development Rule (8 cohorts: `SCAN-B, TCGA, GSE7390, GSE11121, GSE21653, GSE42568, GSE45255, GSE6532`):**
   - Must pass **both** patient-weighted AND event-weighted pooled LOCO $\Delta C > 0$ (`Model B v2 − B0`) with 2,000-rep bootstrap 95% CI strictly $> 0$ and $\Delta C > 0$ in $\ge 6/8$ cohorts.
3. **External Validation (Run Once After Freeze):**
   - **Freshly Locked Untouched GEO Survival Cohorts:** `GSE2990` (Sotiriou, `GPL96`) and `GSE19615` (DFCI Harvard, `GPL570`), deduplicated (`rank r > 0.99`) against all 8 development cohorts!
   - **Historical Benchmark:** `METABRIC` ($n = 1,965$, reported transparently as previously opened in v1).
