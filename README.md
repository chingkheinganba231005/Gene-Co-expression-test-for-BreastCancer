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
| **Module view** | Which programmes (proliferation, immune, estrogen response, stroma …) push the score up or down. |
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
| App on Model A v2 | done on the development branch |

Development performance (leave-one-cohort-out, 2,117 patients): AUROC ≈ 0.68 within
cohort × subtype, comparable to published expression predictors of chemotherapy response.
The module hub scores do not add discrimination beyond proliferation + immune
(Δ = 0.000 [−0.012, +0.012]), so the scoring model uses subtype, treatment, proliferation and
immune; the modules power the quality gate and the explanation view.
Full results are in [`docs/reports/`](docs/reports); the plan is in [ROADMAP.md](ROADMAP.md).

## App: Genesis

**Genesis 2.0** runs the frozen Model A v2 (score) behind the frozen v1 quality gate. **All scoring runs on the user's device**:
the frozen model is exported as static files and re-implemented in TypeScript, and a golden test
checks that it reproduces the Python reference to 1e-9 on 22 patients across every platform,
including withheld ones.

Open a gene-level file, set the subtype, data type and planned treatment (taxane, platinum,
immunotherapy and, for HER2+, the anti-HER2 drug), and Genesis shows:

- **Result:** the chance of residual disease with its hospital range, the rank among patients of
  the same subtype, and what moved the number (the subtype's starting point, then cell division,
  immune activity, and for HER2+ tumours HER2 amplification and estrogen signalling, then each
  treatment term, in percentage points with a plain explanation). Below that
  are the sample's details and the three quality checks. If a check fails, no number is shown
  and the reason is given instead.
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
  drugs/        treatment markers and drug-label context
  app/          frozen gate, single-patient reference, app bundle export
app/            the application (React + TypeScript; on-device engine in app/src/engine)
frozen/        frozen Model A v1 (model, gate, marker reference)
config/         study registry and curation configuration
docs/           pre-declared protocols; docs/reports/ holds the generated results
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
python -m coexpr.app.export               # app bundle + golden test vectors
```

Raw data are public (GEO) and downloaded by the curation scripts; nothing patient-identifying
is stored in the repository.
