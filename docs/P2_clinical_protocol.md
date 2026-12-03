# P2.6 — clinical factors (pre-declared 2026-12-03)

Decided by the project owner after P2.3 (modules add nothing; C1 chosen). Declared after
listing which clinical fields each cohort records and before any clinical factor was linked
to outcome. Development evidence only; the confirmatory test remains the locked cohorts.

## Clinical factors (pre-treatment, as recorded by each study)
| factor | coding |
|---|---|
| `cT` | clinical T stage 1–4 (T0 → 1); GSE240671 from maximum diameter: ≤ 20 mm → 1, ≤ 50 mm → 2, > 50 mm → 3 |
| `cN` | clinically node-positive (N ≥ 1) = 1, else 0 |
| `grade` | histological grade 1–3 (indeterminate → missing) |
| `age` | years (per 10 years); age bins (GSE16446, GSE341672) → missing |

Sources: GSE25066, GSE16446, GSE20194, GSE20271, GSE22093, GSE32646, GSE192341, GSE240671,
GSE50948 (grade, age). Not recorded: I-SPY2, GSE34138, GSE66305, GSE280902, GSE341672.

**Missing values:** factors are centred within cohort × subtype like the expression features;
a missing value is set to its stratum mean (0 after centring), and a cohort without a factor
contributes 0 for it. At deployment an unknown factor is likewise neutral (0).

## Candidates (same model form, LOCO and tuning as `docs/P2_development_protocol.md`)
| | inputs |
|---|---|
| **C1** | subtype, treatment covariates, prolif, immune (the P2.3 choice) |
| **K2** | subtype, treatment covariates, cT, cN, grade, age (clinical only) |
| **K3** | C1 + cT, cN, grade, age (clinico-genomic) |
All candidates are trained on all 14 cohorts.

## Evaluation set
Cohorts that record at least two of cT, cN, grade: GSE25066, GSE16446, GSE20194, GSE20271,
GSE22093, GSE32646, GSE192341, GSE240671. Elsewhere K3 equals C1 by construction.
Metric: AUROC within cohort × subtype of the LOCO predictions; paired bootstrap (2,000; within
cohort × subtype × class).

## Comparisons
- **Primary:** K3 − C1 (do clinical factors add to the expression model?).
- **Key secondary:** K3 − K2 (does gene expression add to clinical factors? This is what
  justifies an expression test at all).
- Per subtype; all 14 cohorts (K3 vs C1); per-factor coefficients of the final fit.

## Decision rule (fixed now)
Adopt **K3** for the locked test if K3 − C1 has a bootstrap 95% CI entirely above 0; otherwise
keep C1. K2 is never deployed (it needs no expression test); K3 − K2 is reported as the value
of the expression component.

Outputs: `docs/reports/P2_clinical.md`, `data/curation/p2_clinical*.tsv`.
