# Cell-line module–drug associations (pre-declared 2026-12-04)

Written before any cell-line expression or drug-response file was downloaded. Deferred from O11.
Research context only: nothing here changes the frozen Model A v2 score, and nothing here is a
treatment recommendation. Cell lines have no immune cells, no stroma and grow on plastic.

## Question
Do the single-sample scores the app shows (the Model A v2 signatures and the three stable
network-v2 modules) track drug sensitivity in breast cancer cell lines in the expected direction?
This checks that the scores read the intended biology, and gives cautious drug context for the
module view.

## Data
| role | source | content |
|---|---|---|
| expression | Sanger Cell Model Passports, `rnaseq_all_20220624` | RNA-seq TPM for Sanger and Broad cell lines |
| cell lines | Cell Model Passports `model_list_20240110` | tissue, cancer type, COSMIC and Broad IDs |
| primary drug data | GDSC2, release 8.5 (`GDSC2_fitted_dose_response_27Oct23`) | fitted AUC per line × drug |
| replication | PRISM Repurposing 19Q4 secondary screen (figshare 9393293) | fitted AUC per line × drug |

The DepMap portal blocks automated downloads; these are the same public data from their primary hosts.

**Cell lines:** tissue = breast, cancer models only. One RNA-seq profile per model (Sanger-processed
preferred, otherwise Broad). **Response:** AUC of the fitted dose–response curve (lower = more
sensitive); IC50s are often extrapolated beyond the tested range and are not used. A drug measured
more than once (several screening IDs) uses the screening with the most breast lines.

## Scores
Fixed gene sets from `frozen/model_A_v2`: prolif, immune, er, her2amp, and net_M1 (immune cells),
net_M3 (cell cycle), net_M8 (interferon). Each is a singscore on within-sample ranks over the frozen
18,030-gene universe. No refitting.

> *Clarification (2026-12-04, after download, before any score or drug value was computed).* The
> app's RNA-seq path normalises counts by gene length; TPM is already length-normalised, so applying
> it would normalise twice. Primary: within-sample ranks of log2(TPM + 1) over the universe genes
> present (the app's microarray path, which uses ranks only). Sensitivity: the app's RNA-seq path
> applied anyway; the primary table is repeated with it.

## Primary hypotheses (GDSC2, breast lines; Spearman ρ between score and AUC, one-sided, expected ρ < 0)
| | score | drug | rationale |
|---|---|---|---|
| H1 | her2amp | lapatinib | HER2-amplified lines depend on HER2 |
| H2 | er | palbociclib | ER+ luminal lines are CDK4/6-dependent |
| H3 | prolif | paclitaxel | taxanes kill dividing cells |
| H4 | prolif | docetaxel | as H3 |
| H5 | prolif | epirubicin (doxorubicin if epirubicin is absent from GDSC2) | anthracyclines, as in Model A cohorts |

Holm correction across H1–H5 at α = 0.05. A hypothesis whose drug is absent is reported as not
tested (no substitute other than the one written above). **Replication:** the same five pairs in
PRISM (same direction, one-sided p < 0.05 each, no correction), where the drug and ≥ 15 breast lines
are present.

**Expected weak points, declared now:** proliferation in cell lines is partly growth rate, and growth
rate itself affects AUC, so H3–H5 test "fast-growing lines are more sensitive", not tumour
biology. `immune` and net_M1 measure immune cells, which cell lines do not contain; they are
reported but no association is expected.

## Exploratory screen
Every drug × score in GDSC2 and in PRISM (breast lines, drugs with ≥ 15 lines): Spearman ρ,
two-sided, Benjamini–Hochberg within each dataset × score. Reported as a lead only if q < 0.10 in
one dataset **and** the same direction with p < 0.05 in the other. Leads are hypotheses, not
evidence.

## Use in the app
Only primary hypotheses that pass and replicate may be cited in the module view's help text, as
"in breast cancer cell lines, …", with the caveats above. Exploratory leads stay in the report.

Outputs: `docs/reports/CL_drug_associations.md`, `data/curation/cl_*.tsv`; code `src/coexpr/celllines/`.
