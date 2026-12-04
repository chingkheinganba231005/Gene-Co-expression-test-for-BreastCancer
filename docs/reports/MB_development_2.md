# Model B — development, second attempt (Amendment 2, leave-one-cohort-out)

**This is a second development attempt.** The first (SCAN-B ↔ TCGA, `MB_development.md`) did not accept B1. Amendment 2 (`docs/MB_protocol.md`, committed before any new relapse data was downloaded) added long-follow-up Affymetrix cohorts and declared the rule below. METABRIC stays locked unless B1 is accepted.

## Data

SCAN-B and TCGA as in the first development, plus GSE7390 (TRANSBIG, node-negative, untreated), GSE11121 (Mainz, node-negative, untreated; ER not annotated, so only RNA-called HER2+ patients have a subtype), GSE21653 (Marseille), GSE42568 (Dublin), GSE45255 (Bordet/Oxford/Singapore; treatment per patient) and GSE6532 (tamoxifen-treated and untreated parts, two platforms, held out together). Endpoint DMFS where given, else RFS/DFS; censored at 10 years. Curation and exclusions: `data/curation/mb_arrays_notes.md`. No duplicate patients between series (rank r > 0.99; a sensitivity check on the 1,000 most variable probes found no pair above 0.9 either).

Patients (events) by held-out cohort and subtype:

| loco     |   ('patients', 'HER2+') |   ('patients', 'HR+/HER2-') |   ('patients', 'TNBC') |   ('events', 'HER2+') |   ('events', 'HR+/HER2-') |   ('events', 'TNBC') |
|:---------|------------------------:|----------------------------:|-----------------------:|----------------------:|--------------------------:|---------------------:|
| GSE11121 |                      20 |                         nan |                    nan |                     7 |                       nan |                  nan |
| GSE21653 |                      30 |                         129 |                     82 |                    11 |                        38 |                   25 |
| GSE42568 |                      17 |                          58 |                     27 |                    12 |                        18 |                   16 |
| GSE45255 |                      60 |                          55 |                     18 |                    19 |                         8 |                    4 |
| GSE6532  |                      42 |                         256 |                     21 |                    17 |                        61 |                    8 |
| GSE7390  |                      26 |                         125 |                     47 |                     7 |                        25 |                   18 |
| SCANB    |                     387 |                        2204 |                    302 |                    28 |                        84 |                   43 |
| TCGA     |                     180 |                         568 |                    155 |                    18 |                        47 |                   26 |

## Results (each cohort predicted by models fitted on all the others)

Harrell's C within cohort × subtype, patient-weighted. AUC5 = 5-year AUC (cases: event ≤ 5 y; controls: event-free beyond 5 y), shown only where more than half of event-free patients were followed 5 years (Amendment 1); n/e = not estimable.

| held_out   |   patients |   events |   median follow-up event-free (y) |   C B0 |   C B1 | AUC5 B0   | AUC5 B1   |    dC |
|:-----------|-----------:|---------:|----------------------------------:|-------:|-------:|:----------|:----------|------:|
| SCANB      |       2893 |      155 |                               2.1 |  0.669 |  0.671 | n/e       | n/e       | 0.002 |
| TCGA       |        903 |       91 |                               2.1 |  0.652 |  0.661 | n/e       | n/e       | 0.009 |
| GSE7390    |        198 |       50 |                              10   |  0.554 |  0.606 | 0.570     | 0.663     | 0.052 |
| GSE11121   |         20 |        7 |                              10   |  0.641 |  0.728 | 0.709     | 0.836     | 0.087 |
| GSE6532    |        319 |       86 |                               9.4 |  0.613 |  0.663 | 0.650     | 0.701     | 0.05  |
| GSE45255   |        133 |       31 |                               5.1 |  0.679 |  0.706 | 0.723     | 0.742     | 0.026 |
| GSE21653   |        241 |       74 |                               5.6 |  0.586 |  0.644 | 0.621     | 0.705     | 0.058 |
| GSE42568   |        102 |       46 |                               6.7 |  0.685 |  0.713 | 0.789     | 0.803     | 0.028 |
| pooled     |       4809 |      540 |                               3.5 |  0.654 |  0.667 | 0.675     | 0.686     | 0.013 |

By subtype (pooled held-out predictions; bootstrap 95% CI of ΔC):

| subtype   |   patients |   events |   C B0 |   C B1 |     dC |     lo |     hi |
|:----------|-----------:|---------:|-------:|-------:|-------:|-------:|-------:|
| HR+/HER2- |       3395 |      281 | +0.653 | +0.663 | +0.011 | -0.011 | +0.032 |
| HER2+     |        762 |      119 | +0.650 | +0.679 | +0.029 | -0.007 | +0.064 |
| TNBC      |        652 |      140 | +0.664 | +0.670 | +0.006 | -0.030 | +0.039 |

B1 coefficients by held-out cohort (per unit of the centred feature; log hazard ratio):

| held_out   |   prolif |   immune |     er |   her2amp |   lambda |
|:-----------|---------:|---------:|-------:|----------:|---------:|
| SCANB      |    0.782 |   -1.33  | -0.189 |    0.38   |    0.316 |
| TCGA       |    0.254 |   -0.214 | -0.187 |    0.0894 |    1     |
| GSE7390    |    0.217 |   -0.236 | -0.147 |   -0.0044 |    1     |
| GSE11121   |    0.222 |   -0.233 | -0.143 |    0.0683 |    1     |
| GSE6532    |    0.193 |   -0.24  | -0.135 |    0.064  |    1     |
| GSE45255   |    0.221 |   -0.229 | -0.142 |    0.0539 |    1     |
| GSE21653   |    0.487 |   -0.496 | -0.313 |    0.181  |    0.316 |
| GSE42568   |    0.218 |   -0.22  | -0.1   |    0.043  |    1     |

## Decision (A2.3)

- Pooled ΔC (B1 − B0) = +0.0129, bootstrap 95% CI [-0.0042, +0.0300] → not above 0.
- ΔC > 0 in 8 of 8 held-out cohorts (needs ≥ 4).
- **B1 not accepted.**

A 20-resample smoke test of the same code was run once before the declared run (its lower bound was +0.0001); the decision above is from the declared 2,000-resample run, and nothing was changed between the two.

By the protocol no expression model is frozen and **METABRIC stays locked**.

## Post hoc (descriptive; added after the decision, not a test)

- **Where the weight sits.** The pooled C is patient-weighted. SCAN-B carries 60% of the weight but 29% of the events (median follow-up of event-free patients 2.1 years), TCGA 19% / 17%. In both, ΔC is close to 0.
- **Long-follow-up cohorts only** (the six array cohorts, 1013 patients, 294 events; same held-out predictions): ΔC = +0.048 [+0.022, +0.071]. Positive in every one of them.
- **Penalty at the grid edge.** The tuned L2 penalty was the largest in the grid (λ = 1) in 10 of 16 fits. The grid was fixed by the first development and was not changed.

Reading. The signatures seem to add to clinical factors when follow-up is long enough to see relapses (most relapses of ER+ disease come after year 2), and not in the two short-follow-up RNA-seq cohorts that dominate the patient weights. This is an explanation, not evidence: the rule was declared in advance and B1 did not pass it. METABRIC (median follow-up > 10 years) is the natural test of this explanation; opening it now would need a new, explicit decision recorded before it is downloaded (see the README / ROADMAP).
