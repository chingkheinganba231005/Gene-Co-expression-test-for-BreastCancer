# Roadmap

**Model A (first):** predict *resistance to neoadjuvant chemotherapy* in breast cancer —
residual disease (no pCR) vs pathologic complete response — from a pre-treatment tumour
biopsy's gene expression, using co-expression module features, with calibrated uncertainty,
per-patient explanations and evidence-tiered drug context.

**Model B (later):** relapse after standard treatment (separate label, separate model).

> Research use only. Not a medical device; not for diagnosis or treatment decisions.

---

## 0. Principles

1. **Single-sample inference.** The online path depends only on the patient's own sample
   and frozen artifacts — never on other patients or a site batch. Features are computed
   from within-sample ranks on a fixed gene universe.
2. **No leakage.** Everything fitted from data (gene filters, networks, modules, hubs,
   feature definitions, models, calibrators) is fitted inside the training folds of
   leave-one-dataset-out (LODO) cross-validation. LODO measures the *procedure*; the
   deployed model is the same procedure refit on all training data.
3. **Locked external test.** GSE164458 (BrighTNess) is never used for fitting or model
   selection and is evaluated exactly once, after everything is frozen.
4. **Pre-registered primary hypothesis** (below); every other comparison is exploratory.
5. **Every exclusion is rule-based and logged** with a reason code
   (`docs/curation_rules.md`, `config/model_a_studies.yaml`).

**Primary hypothesis.** Consensus co-expression module scores (R2) improve within-subtype
discrimination of residual disease over a clinical/biological baseline of subtype +
proliferation + immune signature (R1), measured by **AUROC within study × subtype**
(patient-weighted mean over strata with both classes) on LODO out-of-fold predictions;
R2 − R1 tested by paired bootstrap within strata and a permutation test.

> *Amendment (2026-12-03, before any real-label metric was computed; decided by the project
> owner):* the metric was originally "stratified within-subtype AUROC on pooled LODO
> out-of-fold predictions". The O8 leak check showed that metric is biased under the null
> (0.39–0.40 on permuted labels, pooled leave-out bias across studies with different outcome
> rates), whereas within study × subtype is unbiased (0.50 / 0.49). The pooled within-subtype
> AUROC is still reported as a secondary metric.

---

## OFFLINE

### O1. Discovery — *done*
GEO screen of 1,544 human breast RNA-seq series (`data/curation/geo_screen.tsv`).
- [x] Cross-study duplicate-patient check: GSE191127 overlaps GSE192341 (2 patients; GSE191127 excluded);
      no overlap among training cohorts or with BrighTNess.

### O2. Curation & integrity — *done (272 training patients, 479 BrighTNess)*
Checksums, count integrity, exact column↔GSM matching, sample filters with reason codes.
- [x] Harmonized clinical table: `ER`, `PR`, `HER2`, `subtype` ∈ {TNBC (incl. ER-low,
      ASCO/CAP 2020), HER2+, HR+/HER2−, unknown}, `regimen`, `preservation`
      (FFPE / fresh-frozen / unknown), `pcr_definition`. Missing values stay `unknown`,
      never imputed in the primary analysis.
- [x] Pre-declared sample QC rule (assigned reads, detected genes, outlier check) replacing
      any manual exclusion. Samples failing it are quarantined for stress testing.
- Regimen is recorded and used for stratified reporting; it is **not** a model input
  (confounded with study at 5 cohorts).

### O3. Gene identifiers — *done (universe: 18,030 genes)*
- Ensembl release 116 and an HGNC snapshot pinned (date + sha256 in a manifest).
- Version suffixes stripped. Symbol resolution: current HGNC symbol → Ensembl name →
  previous symbol → alias, plus repairs for R name mangling (`MT.CO3` → `MT-CO3`),
  Excel dates and NCBI `LOC<id>` placeholders.
- Many-to-one: counts summed on the linear scale (logged as *collapsed*).
  Ambiguous (one input → several genes): logged and dropped. Never "first match".
- **Fixed gene universe** = genes measured in every cohort; coverage report per cohort.

### O4. Expression representation — *decided*
- Offline: per-study DESeq2 VST for QC and as within-study network input.
- Online-safe: length-normalized expression (counts ÷ Ensembl 116 union-exon length) →
  within-sample ranks on the fixed universe. *Decided by pre-declared rule*
  (`docs/reports/O4_representation.md`): count ranks had a lower batch gap but lost
  biological (subtype) signal. BrighTNess treated as length-normalized (length bias + Sailfish/TPM provenance).
- [x] Single-sample removal of the residual rank–length trend: **adopted** by the same rule.
      Bootstrap: batch gap essentially unchanged; small, consistent gain in within-study
      subtype signal. Final online representation: length-normalize → per-sample length-trend
      removal → within-sample ranks (`data/curation/representation_A.txt`).

### O5. Consensus co-expression network (inside each LODO fold) — *networks built*
- Implemented with R WGCNA 1.74 (`docs/O5_network_protocol.md`, pre-declared + Amendment 1:
  subtype-centered correlations, adopted by a pre-declared label-blind rule). Final network:
  10 modules (immune, proliferation, EMT/stroma, CAF, fibroblast, endothelium, interferon, cilia, …).
- [x] Bootstrap stability of the final network (50 resamples): only M1 (immune, median Jaccard
  0.75) and M2 (cell cycle, 0.63) are stable; M3–M10 fall below the pre-declared 0.5
  (`docs/reports/O5_network_o5_centered.md`). Model A v1 scores with the two signatures, not the
  modules, so the frozen model is unchanged; the app marks M3–M10 as less reliable.
- Per-study Spearman correlation → soft threshold (scale-free fit) → signed TOM;
  consensus TOM = element-wise lower quantile across studies → hierarchical clustering →
  dynamic tree cut → modules. No cross-study batch correction needed for discovery.
- Module stability by bootstrap; hub genes by consensus module membership (kME).

### O6. Module annotation — *done*
Hypergeometric enrichment (GO, Reactome, MSigDB Hallmarks; background = network genes;
FDR) used to *label* modules. Features remain module scores, not pathway gene sets.
- [x] Pre-declared protocol (`docs/O6_annotation_protocol.md`); sources pinned (MSigDB 2026.2.Hs,
      Reactome 98, GO 2026-07-26 / GOA 2026-05-21) in `data/curation/annotation_manifest.tsv`.
- [x] Report `docs/reports/O6_annotation.md`, labels `data/curation/module_annotation_A.tsv`.
      Strongly annotated: M1 immune/T cell, M2 cell cycle, M6 ECM/EMT (CAF), M10 inflammatory/IL-6,
      M4 motile cilia, M3 vascular/migration, M9 vasculature (endothelium). Weak: M5 (DNA
      replication/telomere), M7 and M8 (few, marginal terms) — treat their labels as tentative.
      For M3, M4 and M9 the rule's Hallmark label is much weaker than the GO signal; both are shown.

### O7. Features — *done* (`docs/O7_feature_protocol.md`, report `docs/reports/O7_features.md`)
- (a) singscore of each module's hub-gene set (single-sample).
- (b) Module coherence: how well a patient's module genes follow the frozen module
  structure (fraction of the sample's module deviation on the module axis). Captures "rewiring"
  and doubles as a QC / degradation signal.
- (c) Network-guided relative-expression pairs (k-TSP restricted to hub pairs across modules):
  candidates and hub ranks stored; label-based pair selection happens in O8, inside training folds.
- Baseline features: clinical subtype, proliferation (PAM50 11-gene index), immune
  (Ayers 18-gene T cell–inflamed GEP).
- [x] Frozen definition per fold (`src/coexpr/features/extract.py`); features for in-fold,
      held-out, quarantined and GSE163882 samples. BrighTNess not scored until O12.
- [x] Label-blind checks: single-sample recomputation identical to batch (max diff 6e-16);
      hub scores track eigengenes (median within-study ρ 0.96–0.98, min 0.84).
- Findings to carry into O8–O10:
  - Redundancy: `prolif` ~ M2 hub score (ρ 0.82), `immune` ~ M10 (0.88) / M1 (0.73) —
    R2 must add information beyond these.
  - Batch-prone: M5 hub score (η² by study 0.47; also weakly annotated) and `prolif` (0.41,
    partly subtype confounding).
  - Coherence: an unseen *training-type* study looks in-distribution (≤ 6% of held-out
    samples below the in-fold 5th percentile), but GSE163882 (NCBI-reprocessed counts) has
    ~⅓ of normal coherence; removing its own per-gene offsets restores it → module structure is
    intact, the drop is a processing-pipeline offset. Consequences: coherence works as an OOD
    detector for pipeline mismatch; the online path should state the expected quantification
    pipeline (or start from FASTQ); the GSE163882 scaling ablation must be read with this offset in mind.

### O8. Models — *done* (`docs/O8_model_protocol.md`, report `docs/reports/O8_models.md`)
- Primary: L2 / elastic-net logistic regression; subtype as covariate; nested tuning.
- Comparison: constrained XGBoost (depth ≤ 2, strong regularization).
- Explanations: exact linear attributions (coef × centred feature) / TreeSHAP, reported at
  module-cluster level where features are correlated.
- [x] Nested LODO fits for R1–R3 × {elastic net, XGBoost}; deployment fits on all 4 studies;
      out-of-fold predictions stored (no real-label metric computed yet — that is O10).
- [x] Leak check passed: labels permuted within study × subtype → AUROC within study × subtype
      0.50 (enet) / 0.49 (XGBoost).
- Findings to carry into O10:
  - **The pre-registered primary metric is biased under the null.** Within-subtype AUROC on
    pooled LODO predictions is 0.39–0.40 on permuted labels (pooled leave-out bias: no study
    term, so held-out studies with high residual-disease rates get low predictions). O10 must
    use a metric whose null is 0.5 (within study × subtype) or a permutation-calibrated test.
  - Tuning often chooses heavy shrinkage; in one fold (held-out GSE240671) R2/R3 shrink to the
    intercept. Coefficients are small; subtype dominates the explanations.
  - Module signs agree across folds where modules match: immune (M1) and proliferation (M2)
    → pCR; EMT/CAF (M6), vascular (M3) → residual disease. Many fold modules do not match the
    final network (large `unmatched module` share in the explanations) — module instability
    across folds limits per-module interpretation.

### O9. Uncertainty & abstention
- Venn–Abers predictors → calibrated probability intervals.
- Abstention gated by an out-of-distribution score (Mahalanobis distance in module-score
  space) and module coherence.
- Degradation simulation on training cohorts: binomial thinning (depth), length-biased
  dropout, random dropout. Real FFPE check on GSE280902 and GSE163882.
- DV200 is applied online as a reporting rule (no public cohort reports it).

**O9 results** (`docs/O9_uncertainty_protocol.md`, `docs/reports/O9_uncertainty.md`):
- [x] Targets: T1 FAIL (Venn–Abers calibration), T2 pass (but the site-adjusted interval is nearly
      uninformative), T3 pass, T4 pass (R1 clearly, R2 marginally).
- Venn–Abers on a small, heterogeneous calibration set makes probabilities worse (AUROC within
      study × subtype R1 0.667 → 0.610; slope 0.52); the raw E1 probabilities are well calibrated
      (slope 1.01, intercept 0.15).
- Between-study shift is large (τ 0.5–3.5 logit; 1.7–1.9 for the deployment fit): absolute
      probabilities do not transport; the within-subtype percentile does.
- Gate (OOD + coherence) withholds 91% of QC-failed samples and 11% of included ones; it reacts to
      gene dropout and low depth, ignores length bias (removed by the representation), but does not
      improve accuracy among accepted patients and withholds 30% of GSE240671 and 37% of GSE163882.
- Ranking (raw p) is robust to depth down to 100k counts; 20–40% gene dropout costs up to 0.08.
- For O12 (as an amendment): raw probabilities or a smoother calibrator instead of isotonic
      Venn–Abers; within-subtype percentile as the main output; depth rule defined on |Δ logit|.

### O10. Benchmark (LODO + locked BrighTNess)

| Rung | Features | Purpose |
|---|---|---|
| R0 | size-matched random gene sets | null (random signatures predict breast outcome via proliferation) |
| R1 | subtype + proliferation + immune | baseline |
| R2 | + consensus-module singscores | **primary comparison vs R1** |
| R3 | + module coherence / hub-pair features | exploratory |
| R4 | + Venn–Abers + abstention | risk–coverage, coverage under degradation, FFPE |

- Metrics: AUROC within study × subtype (primary); pooled within-subtype AUROC (secondary,
  biased under the null — reported with its permutation null), AUPRC, Brier, calibration
  slope/intercept — all with bootstrap CIs; per-fold and pooled.
- GSE280902 (balanced 29/29 design): discrimination only, no calibration claims.
- BrighTNess reported overall and **by arm**: arm C (paclitaxel → AC, regimen-matched) vs
  arms A/B (platinum ± veliparib, treatment shift). No recalibration on the test set.
- Sensitivity analyses: without GSE341672 (olaparib + durvalumab window); TNBC-only
  training; + GSE163882 (scaling); quarantined low-depth samples.
- **Additional external validation (microarray):** I-SPY2 (GSE194040), GSE25066 and other
  neoadjuvant pCR cohorts — scored with the same rank-based features; never used for training.

**O10a results** (`docs/O10_benchmark_protocol.md`, `docs/reports/O10_benchmark.md`):
- [x] **Primary hypothesis NOT SUPPORTED.** AUROC within study × subtype: R1 0.612, R2 0.587;
      Δ = −0.024 [−0.077, 0.027], conditional permutation p = 0.48 (B = 500).
- R0: real R2 sits at the 43rd percentile of 200 size-matched random gene sets (mean 0.596) —
  the module hub scores carry no more information than random signatures.
- The GSE240671 fold collapsed (log-loss tuning → zero coefficients; 83 patients scored 0.5).
- Exploratory E1 (`docs/O10_exploratory_E1.md`, `docs/reports/O10_E1.md`): tuning on AUROC
  within study × subtype removes the collapse and lifts **both** rungs (R1 0.667, R2 0.642) and
  improves calibration (slope ≈ 1, Brier 0.213), but Δ is unchanged (−0.026 [−0.078, 0.026],
  p = 0.29). The negative primary result is not an artefact of the collapse.
- Exploratory sensitivity: Δ > 0 only when GSE341672 is removed from training (+0.063
  [−0.012, 0.141]) or training is TNBC-only (+0.051 [−0.033, 0.131]) — CIs include 0, several
  analyses run, hypothesis-generating only.
- GSE163882 (different pipeline) as an extra external set: R1 enet within-subtype AUROC 0.704,
  R2 0.697 — the single-sample features transport across processing pipelines.
- Calibration intercept differs strongly between studies (≈ −0.9 to +1.2): outcome rates are
  not transportable without a study term → O9 must address it.
- Coherence is lower in QC-failed samples (median 0.078 vs 0.182) → usable for O9 abstention.

**O10b results** (`docs/O10b_microarray_protocol.md`, `docs/reports/O10b_microarray.md`):
- [x] **NOT SUPPORTED** in GSE25066 (n = 465) + I-SPY2 treatment-rule arms (n = 371), models refitted
      by repeated 5-fold CV on frozen module definitions. Δ: GSE25066 +0.031 (R1 0.704 → R2 0.736),
      I-SPY2 −0.011 (0.697 → 0.686); combined +0.013 [−0.015, +0.045]; permutation p = 0.005
      (B = 200). The hub scores carry more than noise (null mean −0.024) but do not clearly beat R1.
- Secondary: TNBC only +0.083 (GSE25066), +0.145 [0.018, 0.287] (I-SPY2, n = 85), but −0.010 in
      all I-SPY2 arms (n = 363). The TNBC signal is a hypothesis for a future pre-declared test.
- Diagnostic: in GSE25066 TNBC the immune score carries no signal (AUROC 0.50; each of its 15
      genes on the array 0.45–0.55), unlike every other cohort (0.36–0.38), so R1 is weak there.
- To decide at O12: use the E1 tuning criterion for the deployment fit (better discrimination
  and calibration) — requires its own pre-declared amendment.

### P2. Phase 2 — more data, stronger model (declared 2026-12-03, before any new data was downloaded)
Why: O10a/O10b/O9 point to one root cause — too little training data (272 RNA-seq patients in
4 studies). That limits power for the module question, makes between-study shift impossible to
estimate (τ from 2–3 studies), and starves the calibrator. Goal: a model trained on well over
1,000 patients, tested once on cohorts nobody has looked at.
- **Locked test sets (never downloaded or analysed until the final test):** GSE164458
  (BrighTNess, RNA-seq, TNBC) and **GSE41998** (Horak 2013, Affymetrix, all subtypes, n ≈ 279).
  Everything else below is development data.
- **P2.1 Data:** add public pre-treatment microarray cohorts with pCR/RD that meet the Model A
  treatment rule: GSE25066 and I-SPY2 (already curated), GSE32646, GSE20194, GSE20271, GSE22093,
  GSE23988, GSE34138, GSE16446, GSE50948, GSE66305, GSE130788 (each checked against the rule).
  MDACC series overlap each other and GSE25066: duplicates are removed by sample title / near-
  identical expression (r > 0.99) before any outcome is used.
- **P2.2 Platform harmonisation:** a frozen per-platform offset for each feature (estimated on
  development cohorts of that platform, subtype-balanced), so a new patient is still scored on
  their own sample. Checked label-free: features align across platforms within subtype.
- **P2.3 Development:** leave-one-cohort-out over the pooled development cohorts; candidates R1,
  R2, R2 + module × subtype interactions, and a TNBC-specific model; tuning on AUROC within
  cohort × subtype; study-level shift estimated from many cohorts (calibration revisited with
  the O9 lessons). The model is chosen by a rule written before the LOCO results are seen.
- **P2.4 Modules:** keep the O5 modules unless the stability bootstrap shows them unstable; a
  rebuild on the larger data is a separate, declared option. *Outcome:* the bootstrap shows
  M3–M10 unstable (only M1 and M2 hold). They stay as background in the app, labelled as less
  reliable; a rebuild on the larger data remains the declared option for a v2.
- **P2.5 Final test (once):** the frozen model on BrighTNess (arm C first, TNBC hypothesis
  primary there) and GSE41998, with a protocol committed before unlocking.
- **P2.1 done:** 2,117 patients, 14 cohorts, 5 platforms (`docs/reports/P2_cohorts.md`).
- **P2.3 done** (`docs/P2_development_protocol.md`, `docs/reports/P2_development.md`):
  module hypothesis NOT SUPPORTED with 8× the data — C1 0.676 vs C2 0.676, Δ +0.000
  [−0.012, +0.012], p = 0.07. Subtype-specific slopes add nothing (C3 +0.002); the TNBC lead
  does not replicate (TNBC C4 vs C3 −0.026 [−0.048, −0.005]). **C1 chosen** by the pre-declared
  rule. Between-cohort calibration SD τ = 0.77 (was 1.7–1.9 with 4 cohorts).
- **P2.6 done** (`docs/P2_clinical_protocol.md`, `docs/reports/P2_clinical.md`): clinical T, N,
  grade and age add little to the expression model (K3 − C1 +0.006 [−0.011, +0.022]) → C1 kept.
  But **gene expression adds clearly to clinical factors**: K3 − K2 +0.069 [+0.031, +0.108];
  expression alone beats clinical alone by +0.063 [+0.016, +0.111] (1,221 patients, 8 cohorts).
- Honesty rule: Phase 2 can make the model better and the test more powerful; it cannot make
  a hypothesis true. If the locked tests are negative, that is the result.

### O11. Drug evidence layer (hypothesis-generating) — *done, reduced scope*
Protocol `docs/O11_drug_layer_protocol.md`; report `docs/reports/O11_drug_layer.md`; frozen
reference `frozen/model_A_v1/markers.json`; single-patient `coexpr.drugs.o11.MarkerLayer`.
- Six markers (ERBB2, ESR1, PGR, AR, CD274, TACSTD2) as single-sample RNA levels with a
  percentile on the same platform (2,849 patients, 16 cohorts).
- **RNA agrees with the clinical marker (pre-declared targets met):** ERBB2 vs HER2 AUROC 0.880
  [0.848, 0.908]; ESR1 vs HR+/TNBC 0.910 [0.895, 0.926]; PGR 0.819 (descriptive).
- Subtype check ("RNA unusual for the stated subtype — consider confirming"): absolute levels
  shift between studies, so a post-hoc display guard shows it only where it flags ≤ 10% of each
  clinical group (shown: Agilent, GPL570, GPL6884, RNA-seq ESR1; hidden: GPL96, RNA-seq ERBB2).
- Drug evidence: 23 declared drugs; US FDA label indications (openFDA) parsed for breast-cancer
  sentences → 21 shown, each with "label requires X-positive disease" / "also a DNA test" /
  "not selected by this marker"; atezolizumab and (by label) no AR drug not shown. Hong Kong
  Drug Office registration: all 23 registered (snapshot 2026-12-03; DB updated 27-Nov-2026).
- Deferred to LATER: cell-line module–drug associations (modules do not enter the score).
  Not done: per-patient CMap / L1000 reversal.

### O12. Freeze
Versioned artifact bundle, model card (cohorts, per-study and per-subtype performance,
limitations), stable feature-extractor interface.
- **Done:** `frozen/model_A_v1/C1.json` (deployed) and `C2.json` (secondary module test), model
  card `docs/model_card_A_v1.md`, single-sample scorer `src/coexpr/phase2/scorer.py` (RNA-seq
  counts, RNA-seq log2, microarray log2). The scorer reproduces the training features exactly
  for counts and microarray input (log2 path within 0.002).
- **P2.5 locked test done, once** (`docs/P2_locked_test_protocol.md` + curation amendment
  committed before evaluation; `docs/reports/P2_locked_test.md`). **Primary criterion MET:**
  pooled AUROC within strata 0.639 [0.592, 0.685], permutation p = 0.0005, 732 patients
  (BrighTNess 479 TNBC + GSE41998 253). BrighTNess 0.663 [0.612, 0.713] (arm C 0.652, B 0.674,
  A 0.664 — holds under carboplatin ± veliparib); GSE41998 0.594 [0.495, 0.687]; TNBC across
  both 0.637. Module hypothesis, third test: C2 − C1 −0.008 [−0.023, +0.006] → not supported.
  Calibration: BrighTNess arms B/A have lower residual-disease rates than predicted (intercept
  ≈ −1; platinum effect), arm C close; all observed rates fall inside the site interval. The
  percentile output shifts between platforms (BrighTNess log2 input sits high), so percentiles
  are not comparable across platforms. The locked cohorts are now development data for any v2.

---

## ONLINE (web app)

**Built (2026-12-03)** — `app/`. Decision at the start of ONLINE: a web-technology app (Vite +
React + TypeScript, framer-motion springs, three.js) with **all scoring on the device**; the
frozen bundle is static JSON and the engine is a TypeScript port of `coexpr.app.reference`,
checked against it on 22 golden patients (1e-9). Frozen v1 gate added first
(`docs/A_v1_gate_protocol.md`, `docs/reports/A_v1_gate.md`): leave-one-cohort-out withheld
rate 9.7% (O9: 11%); withheld and shown patients have similar outcome rates (65.5% vs 68.9%).
Screens: drop zone → setup sheet → probability dial with site band and within-subtype rank (or a
withheld state with its reason) → 3D hub-gene network glowing with the patient's own ranks →
markers with drug sheets → model card. Light/dark, reduced motion, phone layout (tab bar).
GitHub Pages (2026-12-03): two versions from one code base and one engine — `desktop/` (the
window UI, unchanged) and `mobile/` (iOS layout always on, safe areas, larger touch targets,
"Add to Home Screen"); the site root picks per device (`?v=` overrides). Installable (web
manifests) and offline after the first visit (service worker with a build-generated file list).
Tested under the Pages sub-path: device redirect, full flows in both versions, offline demo run.
Renamed **Genesis** (2026-12-03; the frozen model keeps its research name, Model A v1). Second
pass on clarity: the result explains what moved the number (subtype starting point, then each
signature and treatment in percentage points, with the patient's percentile among the same
subtype from the new `bundle/reference.json`), shows the sample's details and the three quality
checks; the 3D map names its programmes and shows a gene's name on tap; every programme opens to
say what it is, what this sample's level means and how reliable it is; markers became a plain
list with detail sheets; a Help tab (how to use, file format, reading each part, limitations,
privacy, light/dark setting) replaced the model card; popovers close on an outside tap; and a
plain PDF report of the whole analysis is generated on the device (jsPDF).
Desktop packaging (Tauri) is not planned (decided 2026-12-03): the web app installs from the
browser and works offline, which covers the need.

Original plan:

1. Upload expression + metadata (platform, preservation, DV200 / RIN).
2. QC: gene-universe coverage, depth, DV200 reporting rule.
3. Within-sample ranks → module scores, coherence, hub-pair features.
4. Resistance probability with a Venn–Abers interval — or abstain with the reason.
5. Per-module attributions.
6. Evidence-tiered drug context with availability filter (labeled hypothesis-generating).
7. Report with QC caveats and research-use disclaimer.

**Design brief (project owner, 2026-12-03).** The app must feel like a native macOS / iOS
application, not a website or a typical generated web app.
- Native look: window chrome with a sidebar, translucent (vibrancy) panels, system font
  stack (SF Pro / Inter fallback), large rounded corners, soft depth, light and dark mode.
- Minimal: one primary action per screen, little text, few buttons; details are revealed on
  demand (sheets, popovers), never all at once.
- Motion: spring-based transitions and press feedback on every control (Apple-like easing);
  2D and 3D visuals with purpose, e.g. a 3D co-expression network of the patient's modules,
  an animated probability dial whose band is the Venn–Abers interval, and a calm
  "withheld" state that shows why. Respect reduced-motion settings.
- Motion never hides uncertainty: the interval, the withheld reason and the research-use
  notice stay visible on the result screen.
- Delivery: built with web technology so it runs anywhere, and packageable as a desktop app
  (e.g. Tauri) so it opens as a real Mac/Windows application. Decide at the start of ONLINE.
  *Decided:* web app only; packaging not planned.

---

## PHASE 3 — towards a clinical test (started 2026-12-03)

**Goal (project owner):** a test that is reliable enough for clinical use and does better than
what doctors already use, with module explanations that hold up. **Honest starting point:**
Model A v1 has a locked-test AUROC of 0.639; it adds to clinical factors (+0.069) but is far
from good enough for a decision about one patient, its probability shifts between hospitals
and platforms, and only 2 of 10 modules are stable. Phase 3 does not change Model A v1; any
new model is v2 and gets its own locked test.

What a clinical test needs, in order. Each step has a stop rule: if it fails, say so and stop
or change course rather than move on.

- **P3.1 Pick the decision — analysis done** (`docs/P3_decision_protocol.md`,
  `docs/reports/P3_decision.md`). The score picks out groups that differ by 15+ points from the
  subtype average in HER2+ (both ends) and HR+/HER2− (likely pCR), and in TNBC on BrighTNess.
  Better than clinical factors at a decision point only for **HER2+ "likely residual disease"**
  (top fifth 87% vs 69% picked by T, N, grade, age; +18 [+1, +34]; one of eight comparisons,
  uncorrected). The app's fixed percentile cut-offs fail across platforms (3 of 479 BrighTNess
  patients ≤ 20th percentile), so cut-offs must belong to one assay.
- **P3.2 Owner decision:** the target decision. *Proposed:* HER2+ early breast cancer,
  identifying patients likely to have residual disease after chemotherapy plus anti-HER2
  therapy (candidates for escalation trials); TNBC second. Everything below is then tuned to
  that one decision with a pre-declared target (e.g. a group with ≥ 85% residual disease at
  ≥ 20% of patients, lower CI bound above the clinical-factor model).
- **P3.3 One assay, its own reference.** Today the app takes any platform and pipeline. A test
  fixes one: candidates are a targeted RNA panel on FFPE biopsies (NanoString-style or RT-qPCR)
  or a fixed RNA-seq protocol. First, in silico on existing data: does a panel of the signature
  genes plus reference genes reproduce the score (target r ≥ 0.95, same AUROC within 0.01)?
  Then cut-offs and the reference distribution are set on that assay only.
- **P3.4 Better accuracy (v2 candidates, declared before fitting, LOCO on the 16 cohorts now
  available incl. the opened locked cohorts):**
  - for HER2+: ERBB2 RNA level and HER2-enriched intrinsic subtype (known predictors of pCR to
    anti-HER2 therapy; ERBB2 is already computed by the marker layer);
  - regimen-aware terms (platinum, dual anti-HER2, immunotherapy), with I-SPY2 arms as the
    main source;
  - TILs and grade where recorded; on-treatment information (MRI, ctDNA, second biopsy) only
    if a cohort with it can be found, since this is usually the largest gain.
  Stop rule: v2 must beat v1 by a pre-declared margin on cohorts it was not tuned on, or v1
  stays.
- **P3.5 Reliable modules (network v2).** Rebuild the co-expression network on all 2,849
  patients across platforms (consensus per platform), with bootstrap stability as a
  pre-declared filter: only modules with median Jaccard ≥ 0.5 are kept and shown; unstable ones
  leave the app. Expect better explanations, not a higher AUROC (modules added nothing in three
  tests).
- **Status after P3.3–P3.5 and the v2 locked test (2026-12-03).**
  - P3.2: HER2+ "likely residual disease" adopted (owner asked to proceed; TNBC second).
  - P3.3 panel in silico: **pass** (r = 0.96 with the transcriptome score; AUROC −0.007).
  - P3.5 network v2 (`docs/reports/P3_network.md`): 8 modules, **3 stable** (immune, cell cycle,
    interferon); 5 dropped. Stable modules added nothing to Model A (V3 +0.003 [−0.001, +0.009]).
  - P3.4 Model A v2 frozen (`docs/model_card_A_v2.md`): proliferation + immune, HER2-amplicon and
    ER terms in HER2+, regimen terms. LOCO AUROC 0.679 (HER2+ 0.660); HER2+ top fifth 77% vs 54%.
  - **v2 locked test (`docs/reports/P3_locked_test.md`): primary criterion NOT met.** Target group
    (141 HER2+ anti-HER2-treated): AUROC 0.667 [0.574, 0.758], p = 0.0015 (met), but top fifth
    64% vs 52%, +13 [−4, +30] (not met; 28 patients in the top fifth). v2 beat v1 there by +0.089
    [+0.013, +0.160]. Panel model on TRYPHAENA (NanoString, 173): AUROC 0.650, top fifth +22
    [+8, +36]. Percentiles did not transfer to a platform without its own reference.
  - Consequence: ranking is real and transfers; the top-fifth claim needs a larger HER2+ cohort
    (≈ 400+) on one fixed assay — that is P3.6, with a clinical partner.
- **P3.6 Local retrospective validation (needs a clinical partner).** Archived pre-treatment
  FFPE biopsies from patients treated with neoadjuvant therapy in Hong Kong, with known pCR,
  measured on the P3.3 assay; ethics approval (HKU/HA Hong Kong West Cluster IRB) and a protocol
  written before any sample is measured. Also checks calibration in a Chinese population, which
  none of the 16 public cohorts mainly represent.
- **P3.7 Analytical validation (needs a lab).** Repeatability and reproducibility across runs,
  operators and sites; RNA input and tumour-content limits; FFPE age.
- **P3.8 Prospective validation and clinical utility.** A prospective cohort or trial in which
  the test result is recorded before surgery; utility needs a design where using the test
  changes management and improves outcomes.
- **P3.9 Regulatory and quality.** IVD software and assay under a quality system (ISO 13485 /
  IEC 62304); listing with Hong Kong's Medical Device Division, and FDA or CE-IVDR if used
  abroad. Until then the app stays research-use only.

Not in Phase 3: changing Model A v1, or calling anything here clinical before P3.6–P3.8.

---

## LATER

- **Cell-line module–drug associations — done** (`docs/CL_protocol.md`, `docs/reports/CL_drug_associations.md`).
  61 breast lines, GDSC2 + PRISM. H1 (HER2 amplicon → lapatinib) passed in GDSC2 (ρ −0.57), not
  replicated in PRISM (21 lines); H2–H5 (palbociclib, taxanes, epirubicin) not supported. By the
  declared rule nothing is cited in the app. Exploratory leads: basal-like lines → DNA-damage-checkpoint
  inhibitors; HER2-amplified → afatinib, alpelisib.

- **Model B (relapse) — development done, not accepted** (`docs/MB_protocol.md`,
  `docs/reports/MB_development.md`). SCAN-B (2,893 patients, 155 relapses) and TCGA-BRCA (903,
  91 events), Cox model stratified by cohort × subtype. Signatures over clinical factors (B1 − B0,
  C within subtype): +0.017 [−0.023, +0.057] trained on SCAN-B, −0.008 [−0.031, +0.016] trained on
  TCGA. The rule needs a CI above 0 in both directions, so B1 is not accepted and **METABRIC stays
  locked**. Limits: median follow-up about 2 years among event-free patients; too few events to
  rule a +0.02 gain in or out.
  Network-v2 modules (B2) made it worse in both directions (−0.017, −0.010; CIs below 0).
- **Model B, second attempt (Amendment 2) — not accepted** (`docs/reports/MB_development_2.md`).
  Six long-follow-up Affymetrix cohorts added (GSE7390, GSE11121, GSE21653, GSE42568, GSE45255,
  GSE6532; 1,013 patients, 294 events); leave-one-cohort-out over 8 cohorts. B1 − B0 pooled
  ΔC +0.013 [−0.004, +0.030] (rule: CI above 0, not met); ΔC > 0 in 8 of 8 held-out cohorts (met).
  Post hoc: the patient weights sit on SCAN-B (60% of patients, 2-year follow-up); in the
  long-follow-up cohorts alone ΔC +0.048 [+0.022, +0.071].
- **Model B METABRIC test (Amendment 3, owner decision, run once)** (`docs/reports/MB_metabric_test.md`).
  Frozen B0/B1 (`frozen/model_B_v1/`), 1,965 patients, 664 relapses: C 0.642 vs 0.619, ΔC +0.023
  [+0.014, +0.031], **primary hypothesis met**; HR+/HER2− +0.028 [+0.018, +0.038], HER2+ and TNBC
  intervals include 0. Reported together with the failed development rule. METABRIC is now spent.
  In the app (Genesis 2.1) as a research-only Relapse tab: rank within subtype, no absolute risk.
  Next (needs partner data): comparison with PREDICT / commercial signatures.
- **Blood phase — screen done** (`docs/reports/MB_blood.md`; GEO and ArrayExpress). No public
  blood transcriptome cohort with outcomes is large enough. GSE201085's blood was drawn at surgery (after NAC), so
  the declared pre-treatment test could not be run. A paired tumour + blood design for a
  clinical partner is written down there.
- Other cancer types reuse the same pipeline with their own registries.
