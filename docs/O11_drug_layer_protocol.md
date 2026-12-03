# O11 — drug-evidence layer, reduced scope (pre-declared 2026-12-03)

Written before any marker statistic was computed. Hypothesis-generating context only: the
layer never changes the resistance score and never recommends a treatment.

## Scope decision
- **Kept:** for one patient, the RNA level of six breast-cancer treatment markers, a check of
  that RNA against the stated clinical subtype, and the drugs whose approved breast-cancer label
  refers to the marker or its target, with label text and Hong Kong registration status.
- **Deferred to LATER:** module–drug associations from cell lines (DepMap / GDSC / PRISM). The
  modules do not enter the frozen score (three negative tests), so a module-based drug layer
  would explain a component the model does not use.
- **Not done (unchanged):** per-patient CMap / L1000 signature reversal.

## Markers
| gene | target / clinical marker | clinical label available here |
|---|---|---|
| ERBB2 | HER2 | yes: HER2+ vs not (from subtype) |
| ESR1 | estrogen receptor | yes: HR+/HER2− vs TNBC (from subtype) |
| PGR | progesterone receptor | same as ESR1 (descriptive) |
| AR | androgen receptor | no (level only) |
| CD274 | PD-L1 | no (level only) |
| TACSTD2 | TROP-2 | no (level only) |

**Single-sample level:** the gene's within-sample rank in the fixed universe (RNA-seq: the frozen
representation; microarray: rank among universe genes present, divided by their number), shown
as a percentile among development patients **on the same platform** (GPL571 → GPL96).

## Validation (data: all included Phase 2 patients plus the two former locked cohorts, which
became development data after P2.5)
- **T1 (HER2):** ERBB2 level vs HER2+ (vs HR+/HER2− and TNBC): AUROC within cohort,
  patient-weighted over cohorts with ≥ 10 patients in each class. Pass: estimate ≥ 0.85 and
  bootstrap 95% CI lower bound ≥ 0.80 (2,000; resampled within cohort × class).
- **T2 (ER):** ESR1 level, HR+/HER2− vs TNBC, same metric. Pass: ≥ 0.90 and lower bound ≥ 0.85.
- Circularity rule (added before any statistic was computed): HER2 status that was itself derived
  from ERBB2 RNA is not used for T1 or the HER2 subtype check — GSE22093 (HER2 from an ERBB2
  expression call) and GSE16446 (ERBB2 expression fallback when FISH is missing) are left out of T1.
- PGR (same contrast as T2) reported without a target.
- **Consequence:** a marker that fails its target is shown as a level only, with no subtype
  check. AR, CD274 and TACSTD2 are always level only.
- **Subtype check (descriptive):** on each platform, a patient stated HER2− whose ERBB2 level is
  above the median of that platform's HER2+ patients, or stated HER2+ and below the median of
  HER2− patients, is flagged "RNA unusual for stated HER2 status"; the same for ESR1 (HR+/HER2−
  vs TNBC). Flag rates are reported by platform and subtype. The flag asks for confirmation; it
  never overrides the clinical subtype.

## Drug evidence
- Drug list declared in `config/drug_markers.yaml` (marker, drug, Hong Kong search name).
- **US FDA label** (openFDA, retrieved on the run date): the indications text is stored, and
  flags are computed from it: mentions breast cancer; mentions HER2; hormone receptor; PD-L1;
  triple-negative; a DNA marker (PIK3CA, AKT1, PTEN, ESR1 mutation, BRCA). A drug is shown only
  if its label mentions breast cancer. The wording shown is derived from the flags: "label
  requires <marker>-positive disease", "label also requires a DNA test", or "breast-cancer label,
  not selected by this marker".
- **Hong Kong availability:** Department of Health Drug Office registered-product search,
  snapshot on the run date (product names, certificate holders, registration numbers).
  Registration ≠ approved indication ≠ public reimbursement; shown as "registered in Hong Kong:
  yes / not found (date)".
- Every displayed statement says that marker RNA is not the test used to select these drugs
  (IHC / ISH / sequencing are) and that the output is for research only.

## Outputs
`docs/reports/O11_drug_layer.md`; `data/curation/o11_markers.tsv` (per-patient levels),
`data/curation/o11_drugs.tsv`; frozen reference `frozen/model_A_v1/markers.json` (platform
reference distributions, subtype-check thresholds, pass / fail per marker, drug table snapshot).
