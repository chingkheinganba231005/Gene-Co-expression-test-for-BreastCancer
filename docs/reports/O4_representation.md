# O4 — expression representation for within-sample ranking

Pre-declared rule: lower batch gap wins unless its within-study subtype gap is >20% below the
other candidate's. Training cohorts only (272 samples, 4 studies);
no outcome labels used. Gene universe: 18030 genes.

## Batch vs biology
|                   |   batch_gap |   within_study_corr |   cross_study_corr |   subtype_gap_within_study |   knn10_study_purity |
|:------------------|------------:|--------------------:|-------------------:|---------------------------:|---------------------:|
| counts            |      0.0869 |              0.8955 |             0.8086 |                     0.02   |               0.9934 |
| length_normalized |      0.1018 |              0.8697 |             0.7679 |                     0.0327 |               0.9945 |

**Decision: `length_normalized`** (lower batch gap: `counts`; biology guardrail failed).

Supporting (not part of the rule): biology-to-batch ratio (subtype gap / batch gap):
{'counts': 0.23, 'length_normalized': 0.321}. Count ranks are dominated by gene length, a property shared by all samples,
which compresses both batch and biological differences.

Residual length bias after normalization (table below) differs by protocol — a remaining
protocol batch effect. Candidate follow-up, evaluated with the same rule before adoption:
single-sample removal of the rank–length trend (fitted within each sample; online-safe).

## Gene-length bias per cohort
Spearman correlation between each gene's median within-sample rank and log gene length.
Count ranks favour long genes; length normalization removes that, except where the protocol
itself is length-biased (exome capture, FFPE fragmentation, 3' protocols).

| gse       |   counts |   length_normalized |
|:----------|---------:|--------------------:|
| GSE192341 |    0.435 |               0.181 |
| GSE240671 |    0.612 |               0.356 |
| GSE280902 |    0.553 |               0.313 |
| GSE341672 |    0.394 |               0.146 |

## BrighTNess (GSE164458) scale identification
Label-blind; used only to interpret its values correctly, not to choose anything.

|                                                                  |   value |
|:-----------------------------------------------------------------|--------:|
| spearman(BrighTNess median, log_length)                          |   0.338 |
| spearman(BrighTNess median, train count-rank median)             |   0.884 |
| spearman(BrighTNess median, train length-normalized-rank median) |   0.888 |

BrighTNess log2 values are treated as **length_normalized** expression (profile-correlation margin +0.004 is inconclusive (<0.01); decided by length bias 0.338 vs training ranges counts 0.394-0.612, length-normalized 0.146-0.356. Consistent with provenance: GEO processing notes name Sailfish, which reports TPM.) Conversion between scales uses the
frozen Ensembl 116 gene lengths (per-sample constants do not affect within-sample ranks).
