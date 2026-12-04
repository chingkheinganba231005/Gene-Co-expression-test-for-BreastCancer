<h1 align="center">Gene Co-expression Test for Breast Cancer</h1>

<h3 align="center">Predicting, before treatment starts, whether a breast tumour will resist chemotherapy,<br>from the gene expression of a single biopsy.</h3>

<p align="center">
  <a href="https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/"><img src="docs/images/hero.jpg" alt="The Genesis app on desktop and mobile: a dial showing the chance of residual disease after chemotherapy, and the 3D gene co-expression network" width="100%"></a>
</p>

<p align="center">
  <a href="https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/"><b>Open the app</b></a> · desktop and mobile · runs in your browser, nothing is uploaded
</p>

A research pipeline that reads the gene expression of a **pre-treatment breast tumour biopsy**
and estimates how likely the tumour is to **resist neoadjuvant chemotherapy**: residual disease
at surgery instead of a pathologic complete response (pCR). It is built around
**gene co-expression modules** (groups of genes that rise and fall together across tumours,
such as a proliferation programme or an immune programme) and it scores every patient
**from their own sample alone**.

> ⚠️ **Research use only.** Not a medical device. Not for diagnosis, screening or treatment
> decisions.

## What the product returns

Upload one tumour expression profile (plus its clinical subtype and planned treatment) and the product returns :

| Output | Meaning |
|---|---|
| **Resistance score** | The patient's percentile among training patients of the same subtype, plus a probability. |
| **Uncertainty** | How far the probability can move between hospitals (sites differ in their base rates). |
| **Withheld, with a reason** | No score when the sample is unlike anything the model was trained on, or when its modules lose their usual structure (degraded or failed sample). |
| **What moved the number** | Cell division and immune activity (all subtypes), HER2 amplification and estrogen signalling (HER2+), and each planned treatment, in percentage points. |
| **Module view** | Where the tumour sits on the three co-expression programmes that passed the stability filter (immune cells, cell cycle, interferon). Background only. |
| **Marker and drug context** | RNA levels of six treatment markers (HER2, ER, PR, AR, PD-L1, TROP-2), a check against the stated subtype, and the drugs whose US label refers to them, with Hong Kong registration. Context only: never a recommendation. |

## Architecture

```
                        OFFLINE (built once, then frozen)                           ONLINE (per patient)
┌──────────────┐  ┌────────────────┐  ┌──────────────────┐  ┌────────────────┐     ┌──────────────────────┐
│ 1. Curation  │→ │ 2. Single-     │→ │ 3. Consensus     │→ │ 4. Features    │     │ upload profile       │
│ public GEO   │  │ sample         │  │ co-expression    │  │ module scores, │     │   ↓                  │
│ cohorts, QC, │  │ representation │  │ network (WGCNA)  │  │ coherence,     │     │ QC + representation  │
│ dedup, rules │  │ ranks on fixed │  │ → 10 modules,    │  │ baselines      │     │   ↓                  │
└──────────────┘  │ gene universe  │  │ hubs, annotation │  └───────┬────────┘     │ frozen features      │
                  └────────────────┘  └──────────────────┘          ↓              │   ↓                  │
┌───────────────────┐  ┌──────────────────────┐  ┌─────────────────────────┐       │ model + gate         │
│ 7. Freeze         │← │ 6. Uncertainty +     │← │ 5. Models + validation  │  ───→ │   ↓                  │
│ versioned bundle, │  │ abstention gate,     │  │ leave-one-cohort-out,   │       │ score · uncertainty  │
│ model card        │  │ degradation tests    │  │ permutation tests       │       │ · module view        │
└───────────────────┘  └──────────────────────┘  └─────────────────────────┘       └──────────────────────┘
```

### 1. Curation
Public cohorts from GEO with pre-treatment tumour expression and pCR / residual disease after
anthracycline- and/or taxane-based chemotherapy (± platinum, ± anti-HER2). Every inclusion
and exclusion follows a written rule with a logged reason (`docs/curation_rules.md`,
`config/model_a_studies.yaml`). Genes are mapped to a fixed Ensembl universe; duplicated
patients across series are removed by expression similarity.

**Development data:** 2,117 patients in 14 cohorts on 5 platforms (RNA-seq, Affymetrix
U133A / U133 Plus 2, Agilent, Illumina). **Locked test data:** two independent cohorts
(GSE164458 BrighTNess, GSE41998) are never opened until the model is frozen.

### 2. Single-sample representation
Each sample is turned into within-sample ranks on a fixed gene universe (RNA-seq: length
normalisation and per-sample length-trend removal first). Nothing is pooled across patients,
so the online path depends only on the patient's own sample and frozen references, with no
batch correction and no "other patients from your site".

### 3. Co-expression network
A consensus WGCNA network across studies (R, `WGCNA`), with subtype differences removed first
so modules reflect variation *within* subtypes. It yields 10 modules with hub genes and
bootstrap stability, annotated against Hallmark, Reactome and GO:

| Module | Main programme | Module | Main programme |
|---|---|---|---|
| M1 | immune / interferon | M6 | epithelial–mesenchymal transition |
| M2 | proliferation (G2M, E2F) | M7 | developmental regulation |
| M3 | KRAS signalling | M8 | TGF-β signalling |
| M4 | estrogen response | M9 | adipogenesis / stroma |
| M5 | telomere maintenance | M10 | IL-6 / JAK–STAT3 |

### 4. Features
Per sample: a hub-gene **singscore** per module, a **coherence** score (how well the sample's
module genes still move together, a quality signal), and two established baselines: the
PAM50 **proliferation** index and the T-cell–inflamed **immune** signature.

### 5. Models and validation
Penalised logistic regression (and gradient-boosted trees in earlier stages), built in rungs so
each layer must earn its place:

| Rung | Inputs |
|---|---|
| R1 | subtype + proliferation + immune (baseline) |
| R2 | R1 + module hub scores |
| R3 | R2 + coherence and hub-pair features |

Validation is **leave-one-cohort-out**: every cohort is predicted by a model that never saw
it. The primary metric is AUROC *within cohort × subtype*, which is not fooled by differences
in outcome rates between hospitals or subtypes. Every hypothesis is written down
(`docs/*_protocol.md`) before its result is computed, and tested with permutation tests
and bootstrap confidence intervals.

### 6. Uncertainty and abstention
- Between-site variation in outcome rates is estimated across cohorts and reported as the
  uncertainty of the probability.
- An abstention gate withholds the score when a sample is out of distribution (Mahalanobis
  distance in module-score space) or incoherent. In simulations it catches heavy gene dropout
  and low depth.
- The representation itself absorbs fragmentation (FFPE-type) bias.

### 7. Freeze
A versioned bundle of the gene universe, module definitions, feature references, model,
platform references and gate thresholds, with a model card. It is then tested once on the
locked cohorts.

## Where it stands

| Stage | Status |
|---|---|
| Curation, representation, network, annotation, features | done |
| Models and benchmark on RNA-seq cohorts | done |
| External microarray validation | done |
| Uncertainty and abstention | done |
| Phase 2: 2,117 patients, 14 cohorts | done (model chosen) |
| Freeze (Model A v1, model card) | done |
| One-time locked test (732 patients) | done: AUROC 0.64 [0.59, 0.69], criterion met |
| Drug-evidence layer (markers + FDA / Hong Kong label context) | done |
| App: Genesis (on-device scoring, gate, 3D modules, markers, report) | done; live on GitHub Pages |
| Phase 3: Model A v2 (4,305 patients, 24 cohorts), network v2, panel version | frozen ([model card](docs/model_card_A_v2.md)) |
| v2 locked test (HER2+ anti-HER2, 141 patients) | done: AUROC 0.667 [0.574, 0.758]; top-fifth criterion not met |
| App on Model A v2 + Model B v1 relapse tab (Genesis 2.1) | done; live on GitHub Pages |

Development performance (leave-one-cohort-out, 2,117 patients): AUROC ≈ 0.68 within
cohort × subtype, comparable to published expression predictors of chemotherapy response.
The module hub scores do not add discrimination beyond proliferation + immune
(Δ = 0.000 [−0.012, +0.012]), so the scoring model uses subtype, treatment, proliferation and
immune; the modules power the quality gate and the explanation view.
Full results are in [`docs/reports/`](docs/reports); the plan is in [ROADMAP.md](ROADMAP.md).

### Phase 3: towards a clinical test (current)

Each step was declared in a protocol before its data were analysed.

| Step | Result |
|---|---|
| Target decision | HER2+ patients on chemotherapy + anti-HER2 therapy: flag the top fifth of the score as *likely residual disease* (TNBC second). |
| Development data | 4,305 patients, 24 cohorts, 8 platforms (incl. I-SPY2 arms with platinum, pembrolizumab, T-DM1, pertuzumab). |
| **Model A v2** ([model card](docs/model_card_A_v2.md)) | Proliferation + immune, plus HER2-amplicon and ER signatures in HER2+, plus regimen terms. Leave-one-cohort-out AUROC 0.679 (HER2+ 0.660, up from 0.621); HER2+ top fifth 77% residual disease vs 54% average. |
| Network v2 ([report](docs/reports/P3_network.md)) | 20-cohort consensus network; 8 modules, **3 survive** a 20-resample bootstrap stability filter (immune cells, cell cycle, interferon). They add nothing to prediction (+0.003). |
| Panel version | The score recomputed on a 758-gene NanoString panel correlates r = 0.96 with the full-transcriptome score. |
| **v2 locked test**, run once ([report](docs/reports/P3_locked_test.md)) | Target group (141 HER2+ patients, 2 new cohorts): **AUROC 0.667** [0.574, 0.758], p = 0.0015, and v2 beat v1 by +0.089 [+0.013, +0.160]. Top fifth 64% vs 52% residual disease: +13 points [−4, +30], **not confirmed** (28 patients in the top fifth), so the pre-declared primary criterion was **not met**. Panel model on TRYPHAENA (173 patients, real NanoString data): AUROC 0.650, top fifth +22 points [+8, +36]. |
| Model B: relapse after standard treatment ([1st](docs/reports/MB_development.md), [2nd](docs/reports/MB_development_2.md), [**METABRIC test**](docs/reports/MB_metabric_test.md)) | Development: signatures beat clinical factors in all 8 held-out cohorts, but the pooled gain +0.013 [−0.004, +0.030] missed the pre-declared rule. By an explicit later decision (Amendment 3), the frozen model was tested once on **METABRIC** (1,965 patients, 664 relapses, 10-year follow-up): C-index 0.642 vs 0.619 for clinical factors, **ΔC +0.023 [+0.014, +0.031], primary hypothesis met**, mainly in HR+/HER2− (+0.028). |
| Blood ([report](docs/reports/MB_blood.md)) | GEO and ArrayExpress screened: no public pre-treatment blood cohort with outcomes exists; a paired tumour + blood study design is written. |
| Cell-line drug context ([report](docs/reports/CL_drug_associations.md)) | 61 breast cancer cell lines (GDSC2, PRISM). The scores pick out the known HER2-amplified and ER+ lines; HER2 amplicon → lapatinib sensitivity ρ = −0.57 (passes in GDSC2, not replicated in PRISM's 21 lines). Taxane, palbociclib and anthracycline hypotheses not supported. Nothing added to the app. |

**In short:** the score's ranking is real and transfers to new hospitals, platforms and a
clinical-style gene panel; the specific "top fifth" claim needs a larger HER2+ cohort on one
fixed assay, which requires a clinical partner ([ROADMAP.md](ROADMAP.md), P3.6 onwards).

## App: Genesis

**Genesis 2.1** runs the frozen Model A v2 (score) behind the frozen v1 quality gate, plus the frozen Model B v1 (relapse, research) on its own tab. **All scoring runs on the user's device**:
the frozen model is exported as static files and re-implemented in TypeScript, and a golden test
checks that it reproduces the Python reference to 1e-9 on 22 patients across every platform,
including withheld ones (Model B too).

Open a gene-level file, set the subtype, data type and planned treatment (taxane, platinum,
immunotherapy and, for HER2+, the anti-HER2 drug), and Genesis shows:

- **Result:** the chance of residual disease with its hospital range, the rank among patients of
  the same subtype, and what moved the number (the subtype's starting point, then cell division,
  immune activity, and for HER2+ tumours HER2 amplification and estrogen signalling, then each
  treatment term, in percentage points with a plain explanation). Below that
  are the sample's details and the three quality checks. If a check fails, no number is shown
  and the reason is given instead.
- **Relapse (research, Model B v1):** after entering age, tumour size, nodes, grade and the
  treatment after surgery (any can be left unknown), the risk of relapse after surgery-first
  treatment as a rank among development patients of the same subtype, the rank from the clinical
  details alone, and what moved it. No absolute percentage is shown. The tab states that Model B
  missed its development rule and was then confirmed once on METABRIC.
- **Modules:** a 3D map of the 75 hub genes of the three network-v2 programmes that passed the
  bootstrap stability filter (immune cells, cell cycle, interferon response), sized and lit by the
  sample's own expression (tap a dot for the gene), and a list saying where the sample sits for
  each signature and programme compared with the same subtype, what it is and how reliable it is.
- **Markers:** RNA levels of HER2, ER, PR, AR, PD-L1 and TROP-2 with related drugs (US label,
  Hong Kong registration).
- **Help:** how to use it, how to prepare the file, how to read every part, limitations, and
  settings (light or dark, desktop or mobile layout).
- **Report:** a plain PDF of the whole analysis, made on the device.

<p align="center"><img src="docs/images/app_result.png" width="49%" alt="Result view"> <img src="docs/images/app_modules.png" width="49%" alt="3D module network, dark mode"></p>

**Live app (GitHub Pages):** https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/
— opens the **desktop** version on computers and the **mobile** version on phones
(`…/desktop/`, `…/mobile/`; add `?v=desktop` or `?v=mobile` to the address to choose). Both can be
installed as an app (Chrome / Edge "Install", Safari "Add to Dock" / "Add to Home Screen") and work
offline after the first visit. The site serves only the frozen model files; a dropped expression
file is read inside the browser and never uploaded.

```bash
cd app && npm install
npm run dev        # http://localhost:5173/desktop/ and /mobile/
npm test           # engine golden tests
npm run build      # static site in app/dist (root picks the version per device)
```

Deployment: `.github/workflows/pages.yml` runs the engine tests, builds and publishes `app/dist`
on every push to `main` that touches `app/` (or manually from the Actions tab). One-time setup:
repository Settings → Pages → Source: **GitHub Actions**.

## Repository layout

```
src/coexpr/
  curation/     cohort discovery, gene mapping, gene universe, QC, cohort tables
  preprocess/   single-sample representation
  network/      consensus WGCNA (R) and network reports
  annotation/   gene-set enrichment of modules
  features/     frozen feature definitions and single-sample extractor
  models/       training, nested tuning, uncertainty layer (Venn–Abers, gate)
  evaluate/     benchmarks, microarray validation, uncertainty evaluation
  phase2/       pooled multi-cohort curation, development, frozen scorer, locked test
  phase3/       v2 cohorts, decision analysis, panel, network v2, model v2, freeze, v2 locked test
  modelb/       Model B (relapse): SCAN-B / TCGA / array curation, Cox development
  blood/        screens for blood transcriptome cohorts (GEO, ArrayExpress)
  celllines/    cell-line score-drug associations
  drugs/        treatment markers and drug-label context
  app/          frozen gate, single-patient reference, app bundle export
app/            the application (React + TypeScript; on-device engine in app/src/engine)
frozen/         frozen Model A v1 (model, gate, marker reference) and Model A v2 (model, panel version, clinical comparator)
config/         study registry and curation configuration
docs/           pre-declared protocols; docs/reports/ holds the generated results
paper/          manuscript on Model A (LaTeX, Breast Cancer Research and Treatment format; medRxiv preprint build)
data/curation/  small curated tables and result tables (tracked)
data/raw/, data/processed/   downloaded and derived data (git-ignored)
tests/          unit tests
```

## Setup

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# R + WGCNA for the network stage: see docs/setup_R.md
pytest -q
```

Main stages (each writes a report to `docs/reports/`):

```bash
python -m coexpr.features.build           # features from the frozen network
python -m coexpr.models.train             # rung models, nested leave-one-dataset-out
python -m coexpr.evaluate.benchmark       # benchmark on the RNA-seq cohorts
python -m coexpr.evaluate.o10b            # external microarray validation
python -m coexpr.evaluate.o9              # uncertainty, abstention, degradation
python -m coexpr.phase2.cohorts           # pooled development cohorts
python -m coexpr.phase2.develop           # leave-one-cohort-out development
python -m coexpr.phase2.freeze            # freeze Model A v1 + model card
python -m coexpr.drugs.o11                # treatment markers and drug context
python -m coexpr.app.gate                 # frozen withheld gate
python -m coexpr.phase3.develop           # Model A v2 candidates, leave-one-cohort-out
python -m coexpr.phase3.network_v2        # network v2 stability filter and hub scores
python -m coexpr.phase3.freeze            # freeze Model A v2 + panel version
python -m coexpr.phase3.locked_test --curate / --evaluate   # v2 locked test (run once)
python -m coexpr.modelb.develop           # Model B development (relapse), SCAN-B <-> TCGA
python -m coexpr.modelb.arrays            # Model B Amendment 2: long-follow-up array cohorts
python -m coexpr.modelb.develop2          # Model B second attempt, leave-one-cohort-out
python -m coexpr.modelb.freeze            # freeze Model B v1 (B0, B1)
python -m coexpr.modelb.metabric          # Model B METABRIC test (run once)
python -m coexpr.celllines.associations   # cell-line score-drug associations (GDSC2, PRISM)
python -m coexpr.app.export               # app bundle (Model A v2) + golden test vectors
```

Raw data are public (GEO) and downloaded by the curation scripts; nothing patient-identifying
is stored in the repository.
