# O7 — features (label-blind checks)

Protocol: `docs/O7_feature_protocol.md` (pre-declared). No outcome label was read.

## Coverage

| study     |   samples |   universe_genes_missing |   missing_among_feature_genes |
|:----------|----------:|-------------------------:|------------------------------:|
| GSE163882 |       191 |                       84 |                            27 |
| GSE192341 |        85 |                        0 |                             0 |
| GSE240671 |        93 |                        0 |                             0 |
| GSE280902 |        56 |                        0 |                             0 |
| GSE341672 |        49 |                        0 |                             0 |

Missing genes are scored as unexpressed. Affected `all`-fold features:

| study     | feature (`all` fold)   |   genes_missing |   set_size |
|:----------|:-----------------------|----------------:|-----------:|
| GSE163882 | hub_M8                 |               2 |         19 |
| GSE163882 | coh_M1                 |               3 |        645 |
| GSE163882 | coh_M7                 |               1 |        105 |
| GSE163882 | coh_M8                 |               2 |         97 |

## 1. Single-sample guarantee

40 random samples recomputed alone from raw counts: max |difference| vs batch = 5.55e-16 (PASS).

Representation identical to the one the O5 networks were built from: max |diff| = 0.00e+00.

## 2. Hub score tracks the WGCNA eigengene

Within-study Spearman between the hub singscore (subtype-centered within study) and the module eigengene, over every fold × training study × module.

| fold           |   median |   min |
|:---------------|---------:|------:|
| all            |    0.972 | 0.835 |
| lodo_GSE192341 |    0.964 | 0.926 |
| lodo_GSE240671 |    0.969 | 0.87  |
| lodo_GSE280902 |    0.957 | 0.894 |
| lodo_GSE341672 |    0.977 | 0.952 |

Cases with ρ < 0.7: 0

## 3. Redundancy with the R1 baseline (`all` fold, training samples, Spearman)

|        |   prolif |   immune |   hub_M1 |   hub_M2 |   hub_M3 |   hub_M4 |   hub_M5 |   hub_M6 |   hub_M7 |   hub_M8 |   hub_M9 |   hub_M10 |
|:-------|---------:|---------:|---------:|---------:|---------:|---------:|---------:|---------:|---------:|---------:|---------:|----------:|
| prolif |     1    |     0.43 |    -0.1  |     0.82 |    -0.52 |    -0.61 |     0.13 |    -0.31 |    -0.3  |    -0.01 |    -0.52 |      0.5  |
| immune |     0.43 |     1    |     0.73 |     0.28 |    -0.17 |    -0.55 |    -0.02 |    -0.28 |    -0.12 |    -0.07 |    -0.16 |      0.88 |

Max |ρ| between module hub scores: 0.85.

## 4. Batch sensitivity (`all` fold): fraction of variance explained

η² by study (training studies; and with GSE163882 added) next to η² by subtype for reference. Study and subtype are partly confounded (GSE341672 is TNBC-only).

| feature   |   eta2_study_train |   eta2_study_train+GSE163882 |   eta2_subtype_train |
|:----------|-------------------:|-----------------------------:|---------------------:|
| prolif    |              0.408 |                        0.312 |                0.21  |
| immune    |              0.135 |                        0.213 |                0.181 |
| hub_M1    |              0.071 |                        0.134 |                0.066 |
| hub_M2    |              0.293 |                        0.213 |                0.067 |
| hub_M3    |              0.046 |                        0.096 |                0.046 |
| hub_M4    |              0.124 |                        0.096 |                0.508 |
| hub_M5    |              0.466 |                        0.518 |                0.034 |
| hub_M6    |              0.004 |                        0.011 |                0.028 |
| hub_M7    |              0.018 |                        0.019 |                0.014 |
| hub_M8    |              0.149 |                        0.243 |                0.008 |
| hub_M9    |              0.166 |                        0.112 |                0.007 |
| hub_M10   |              0.142 |                        0.112 |                0.172 |
| coh_M1    |              0.036 |                        0.148 |                0.021 |
| coh_M2    |              0.007 |                        0.098 |                0.003 |
| coh_M3    |              0.027 |                        0.15  |                0.051 |
| coh_M4    |              0.071 |                        0.278 |                0.128 |
| coh_M5    |              0.236 |                        0.411 |                0.001 |
| coh_M6    |              0.025 |                        0.168 |                0.057 |
| coh_M7    |              0.061 |                        0.148 |                0.023 |
| coh_M8    |              0.025 |                        0.117 |                0.02  |
| coh_M9    |              0.018 |                        0.158 |                0.029 |
| coh_M10   |              0.018 |                        0.09  |                0.023 |

## 5. Coherence (`all` fold): median per study vs structureless-noise expectation

| module   |   genes |   noise_1/n |   GSE163882 (scaling_ablation) |   GSE192341 |   GSE240671 |   GSE240671 (quarantine) |   GSE280902 |   GSE280902 (quarantine) |   GSE341672 |
|:---------|--------:|------------:|-------------------------------:|------------:|------------:|-------------------------:|------------:|-------------------------:|------------:|
| M1       |     645 |      0.0016 |                          0.086 |       0.316 |       0.163 |                    0.077 |       0.151 |                    0.294 |       0.17  |
| M2       |     247 |      0.004  |                          0.088 |       0.174 |       0.199 |                    0.228 |       0.189 |                    0.474 |       0.202 |
| M3       |     188 |      0.0053 |                          0.038 |       0.137 |       0.143 |                    0.029 |       0.073 |                    0.083 |       0.145 |
| M4       |     167 |      0.006  |                          0.047 |       0.307 |       0.128 |                    0.055 |       0.093 |                    0     |       0.151 |
| M5       |     167 |      0.006  |                          0.026 |       0.162 |       0.072 |                    0.087 |       0.419 |                    0.412 |       0.224 |
| M6       |     134 |      0.0075 |                          0.056 |       0.254 |       0.211 |                    0.045 |       0.187 |                    0.056 |       0.203 |
| M7       |     105 |      0.0095 |                          0.042 |       0.116 |       0.074 |                    0.015 |       0.054 |                    0.062 |       0.208 |
| M8       |      97 |      0.0103 |                          0.035 |       0.084 |       0.098 |                    0.04  |       0.068 |                    0.218 |       0.137 |
| M9       |      67 |      0.0149 |                          0.039 |       0.216 |       0.152 |                    0.025 |       0.223 |                    0.339 |       0.226 |
| M10      |      46 |      0.0217 |                          0.088 |       0.215 |       0.213 |                    0.277 |       0.171 |                    0.133 |       0.238 |

### 5b. Coherence of an unseen study (LODO folds)

Per-sample median coherence across the fold's modules; last column = fraction of held-out samples below the in-fold 5th percentile (≈ 0.05 if an unseen study looks like the training studies).

| fold           |   median_coh_in_fold |   median_coh_held_out |   median_coh_scaling_ablation |   held_out_below_in_fold_5th_pct |
|:---------------|---------------------:|----------------------:|------------------------------:|---------------------------------:|
| lodo_GSE192341 |                0.162 |                 0.188 |                         0.044 |                             0    |
| lodo_GSE240671 |                0.155 |                 0.182 |                         0.057 |                             0.01 |
| lodo_GSE280902 |                0.175 |                 0.133 |                         0.053 |                             0.04 |
| lodo_GSE341672 |                0.14  |                 0.099 |                         0.045 |                             0.06 |

## 6. Fold modules ↔ final modules (best Jaccard; interpretation only)

| fold           | module   |   size | best_final   | final_label                                  |   jaccard |
|:---------------|:---------|-------:|:-------------|:---------------------------------------------|----------:|
| lodo_GSE192341 | M1       |    575 | M1           | allograft rejection                          |      0.76 |
| lodo_GSE192341 | M2       |    295 | M5           | Extension of Telomeres                       |      0.32 |
| lodo_GSE192341 | M3       |    286 | M2           | g2m checkpoint                               |      0.62 |
| lodo_GSE192341 | M4       |    233 | M2           | g2m checkpoint                               |      0.01 |
| lodo_GSE192341 | M5       |    221 | M10          | il6 jak stat3 signaling                      |      0.21 |
| lodo_GSE192341 | M6       |    185 | M2           | g2m checkpoint                               |      0.01 |
| lodo_GSE192341 | M7       |    154 | M3           | kras signaling up                            |      0.46 |
| lodo_GSE192341 | M8       |    144 | M7           | negative regulation of developmental process |      0.41 |
| lodo_GSE192341 | M9       |    143 | M4           | estrogen response early                      |      0.31 |
| lodo_GSE192341 | M10      |    134 | M6           | epithelial mesenchymal transition            |      0.64 |
| lodo_GSE192341 | M11      |    114 | M4           | estrogen response early                      |      0.19 |
| lodo_GSE192341 | M12      |    100 | M8           | tgf beta signaling                           |      0.31 |
| lodo_GSE192341 | M13      |     85 | M6           | epithelial mesenchymal transition            |      0.03 |
| lodo_GSE240671 | M1       |    616 | M1           | allograft rejection                          |      0.7  |
| lodo_GSE240671 | M2       |    283 | M2           | g2m checkpoint                               |      0.61 |
| lodo_GSE240671 | M3       |    256 | M10          | il6 jak stat3 signaling                      |      0.16 |
| lodo_GSE240671 | M4       |    229 | M3           | kras signaling up                            |      0.46 |
| lodo_GSE240671 | M5       |    222 | M4           | estrogen response early                      |      0.31 |
| lodo_GSE240671 | M6       |    177 | M8           | tgf beta signaling                           |      0.23 |
| lodo_GSE240671 | M7       |    172 | M5           | Extension of Telomeres                       |      0.51 |
| lodo_GSE240671 | M8       |    136 | M4           | estrogen response early                      |      0.02 |
| lodo_GSE240671 | M9       |    112 | M6           | epithelial mesenchymal transition            |      0.63 |
| lodo_GSE240671 | M10      |     55 | M9           | adipogenesis                                 |      0.05 |
| lodo_GSE280902 | M1       |    644 | M1           | allograft rejection                          |      0.82 |
| lodo_GSE280902 | M2       |    301 | M5           | Extension of Telomeres                       |      0.41 |
| lodo_GSE280902 | M3       |    278 | M2           | g2m checkpoint                               |      0.64 |
| lodo_GSE280902 | M4       |    216 | M8           | tgf beta signaling                           |      0.27 |
| lodo_GSE280902 | M5       |    163 | M9           | adipogenesis                                 |      0.18 |
| lodo_GSE280902 | M6       |    151 | M8           | tgf beta signaling                           |      0    |
| lodo_GSE280902 | M7       |    146 | M6           | epithelial mesenchymal transition            |      0.53 |
| lodo_GSE280902 | M8       |    136 | M9           | adipogenesis                                 |      0.05 |
| lodo_GSE280902 | M9       |    132 | M3           | kras signaling up                            |      0.23 |
| lodo_GSE280902 | M10      |    114 | M10          | il6 jak stat3 signaling                      |      0.3  |
| lodo_GSE280902 | M11      |     64 | M3           | kras signaling up                            |      0.13 |
| lodo_GSE280902 | M12      |     38 | M6           | epithelial mesenchymal transition            |      0.02 |
| lodo_GSE341672 | M1       |    684 | M1           | allograft rejection                          |      0.76 |
| lodo_GSE341672 | M2       |    677 | M6           | epithelial mesenchymal transition            |      0.18 |
| lodo_GSE341672 | M3       |    437 | M2           | g2m checkpoint                               |      0.41 |
| lodo_GSE341672 | M4       |     99 | M9           | adipogenesis                                 |      0.2  |

## 7. Distribution shift by study (`all`-fold modules)

Median expression profile vs the median of the *other* training studies; median within-study gene–gene Spearman inside the final modules (how strongly the modules co-express in that study).

| study     | preservation   | library_prep             |   profile_rho_vs_other_train |   median_abs_rank_shift |   shift_vs_log_length_rho |   within_module_coexpression |
|:----------|:---------------|:-------------------------|-----------------------------:|------------------------:|--------------------------:|-----------------------------:|
| GSE163882 | FFPE           | unknown                  |                        0.824 |                  0.075  |                     0.069 |                        0.257 |
| GSE192341 | fresh_frozen   | polyA                    |                        0.938 |                  0.0375 |                    -0.076 |                        0.357 |
| GSE240671 | FFPE           | total_RNA_rRNA_depletion |                        0.903 |                  0.0601 |                     0.116 |                        0.271 |
| GSE280902 | FFPE           | exome_capture            |                        0.847 |                  0.0785 |                    -0.148 |                        0.315 |
| GSE341672 | fresh_frozen   | polyA                    |                        0.932 |                  0.0442 |                     0.091 |                        0.382 |

### 7b. Is low coherence structure loss or a study-level offset? (diagnostic, not single-sample)

Median over modules of the per-module median coherence, as computed online and after subtracting the scored study's own per-gene mean deviation (a batch correction that is not available online). Recovery to the held-out level means the module structure is intact and the drop comes from systematic per-gene offsets (processing pipeline).

| fold           | scored                       |   coherence_as_is |   after_removing_study_gene_offsets |
|:---------------|:-----------------------------|------------------:|------------------------------------:|
| lodo_GSE192341 | GSE192341 (held_out)         |             0.184 |                               0.221 |
| lodo_GSE192341 | GSE163882 (scaling_ablation) |             0.041 |                               0.139 |
| lodo_GSE240671 | GSE240671 (held_out)         |             0.137 |                               0.159 |
| lodo_GSE240671 | GSE163882 (scaling_ablation) |             0.062 |                               0.16  |
| lodo_GSE280902 | GSE280902 (held_out)         |             0.088 |                               0.103 |
| lodo_GSE280902 | GSE163882 (scaling_ablation) |             0.055 |                               0.119 |
| lodo_GSE341672 | GSE341672 (held_out)         |             0.09  |                               0.165 |
| lodo_GSE341672 | GSE163882 (scaling_ablation) |             0.039 |                               0.131 |

## Feature counts per fold

| fold           |   modules |   hub_genes |   candidate_hub_pairs |   hub_fallback_used |
|:---------------|----------:|------------:|----------------------:|--------------------:|
| lodo_GSE192341 |        13 |         300 |                 41454 |                   0 |
| lodo_GSE240671 |        10 |         247 |                 27450 |                   0 |
| lodo_GSE280902 |        12 |         259 |                 30586 |                   0 |
| lodo_GSE341672 |         4 |         100 |                  3750 |                   0 |
| all            |        10 |         222 |                 22101 |                   0 |

