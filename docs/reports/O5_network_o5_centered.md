# O5 — consensus co-expression networks

Protocol: `docs/O5_network_protocol.md` (pre-declared). R R version 4.3.3 (2024-02-29), WGCNA 1.74.

## Networks
| fold           | studies                                 | powers   | R2_reached          |   modules |   grey_genes |
|:---------------|:----------------------------------------|:---------|:--------------------|----------:|-------------:|
| all            | GSE192341,GSE240671,GSE280902,GSE341672 | 4,6,5,9  | TRUE,TRUE,TRUE,TRUE |        10 |         3137 |
| lodo_GSE192341 | GSE240671,GSE280902,GSE341672           | 6,4,9    | TRUE,TRUE,TRUE      |        13 |         2331 |
| lodo_GSE240671 | GSE192341,GSE280902,GSE341672           | 4,4,9    | TRUE,TRUE,TRUE      |        10 |         2742 |
| lodo_GSE280902 | GSE192341,GSE240671,GSE341672           | 4,6,9    | TRUE,TRUE,TRUE      |        12 |         2617 |
| lodo_GSE341672 | GSE192341,GSE240671,GSE280902           | 4,6,5    | TRUE,TRUE,TRUE      |         4 |         3103 |

## Module concordance across LODO folds
Best Jaccard overlap of each final-network module with any module of each LODO network
(shared genes only). High values mean the module is rediscovered when a study is left out.

|   final_module |   lodo_GSE192341 |   lodo_GSE240671 |   lodo_GSE280902 |   lodo_GSE341672 |   median |   min |   size | top_hubs                                        |
|---------------:|-----------------:|-----------------:|-----------------:|-----------------:|---------:|------:|-------:|:------------------------------------------------|
|              1 |             0.85 |             0.77 |             0.9  |             0.86 |     0.85 |  0.77 |    645 | NCKAP1L, ITGAL, DOCK2, ARHGAP9, IL10RA, LCK     |
|              2 |             0.72 |             0.72 |             0.72 |             0.48 |     0.72 |  0.48 |    247 | CEP55, BUB1, KIF14, CENPF, CENPE, TPX2          |
|              3 |             0.52 |             0.53 |             0.28 |             0.19 |     0.4  |  0.19 |    188 | ZEB1, FHL1, CRISPLD2, JAM3, CCDC80, ADGRA2      |
|              4 |             0.39 |             0.36 |             0.1  |             0.02 |     0.23 |  0.02 |    167 | CFAP69, TPRG1, CACNA1D, DNAAF1, CEP126, EFHC1   |
|              5 |             0.4  |             0.62 |             0.5  |             0.12 |     0.45 |  0.12 |    167 | PPP1R16A, TONSL, SLC19A1, TOP1MT, THEM6, TIGD5  |
|              6 |             0.7  |             0.69 |             0.61 |             0.19 |     0.65 |  0.19 |    134 | ANTXR1, ADAMTS12, FAP, DACT1, SRPX2, COL8A1     |
|              7 |             0.45 |             0.24 |             0.22 |             0.1  |     0.23 |  0.1  |    105 | OLFML3, EVC, SRPX, NDN, PDGFRL, SNAI2           |
|              8 |             0.34 |             0.28 |             0.29 |             0.07 |     0.29 |  0.07 |     97 | CLEC11A, ARSI, SYDE1, ID3, UNC5B, LZTS1         |
|              9 |             0.1  |             0.08 |             0.2  |             0.22 |     0.15 |  0.08 |     67 | CD34, TIE1, ADCY4, ADAM33, ROBO4, NOTCH4        |
|             10 |             0.23 |             0.2  |             0.32 |             0.06 |     0.22 |  0.06 |     46 | ADAMDEC1, CXCL11, TNF, TNFSF13B, CCR1, TMEM150B |

## Module containment across LODO folds
Share of a final module's genes that fall into ONE module of the LODO network. Unlike Jaccard,
this is not penalized when a fold merges several final modules (coarser granularity).

|   final_module |   lodo_GSE192341 |   lodo_GSE240671 |   lodo_GSE280902 |   lodo_GSE341672 |   median |   min |
|---------------:|-----------------:|-----------------:|-----------------:|-----------------:|---------:|------:|
|              1 |             0.89 |             0.85 |             0.96 |             0.97 |     0.92 |  0.85 |
|              2 |             0.91 |             0.92 |             0.87 |             0.92 |     0.91 |  0.87 |
|              3 |             0.65 |             0.79 |             0.38 |             0.7  |     0.68 |  0.38 |
|              4 |             0.5  |             0.66 |             0.2  |             0.05 |     0.35 |  0.05 |
|              5 |             0.76 |             0.83 |             0.89 |             0.43 |     0.79 |  0.43 |
|              6 |             0.84 |             0.79 |             0.84 |             0.94 |     0.84 |  0.79 |
|              7 |             0.73 |             0.5  |             0.41 |             0.7  |     0.6  |  0.41 |
|              8 |             0.5  |             0.62 |             0.73 |             0.55 |     0.58 |  0.5  |
|              9 |             0.28 |             0.32 |             0.56 |             0.44 |     0.38 |  0.28 |
|             10 |             1    |             1    |             0.86 |             0.95 |     0.98 |  0.86 |

Summary: median containment 0.74; median Jaccard 0.34;
modules per fold ['10', '13', '10', '12', '4'].

## Bootstrap stability of the final network
Patients resampled with replacement within each study (50 resamples, seeds 2026 + b), the consensus
network rebuilt each time, and each final module matched to its best resampled module (Jaccard).
`unstable` = median Jaccard below 0.5 (pre-declared). The bootstrap run reproduces the final
network exactly (same module assignment for all 5,000 genes).

|   module |   median_jaccard |   q25 | unstable   |
|---------:|-----------------:|------:|:-----------|
|        1 |            0.749 | 0.686 | False      |
|        2 |            0.628 | 0.602 | False      |
|        3 |            0.238 | 0.189 | True       |
|        4 |            0.029 | 0.015 | True       |
|        5 |            0.173 | 0.015 | True       |
|        6 |            0.328 | 0.271 | True       |
|        7 |            0.186 | 0.152 | True       |
|        8 |            0.156 | 0.07  | True       |
|        9 |            0.189 | 0.143 | True       |
|       10 |            0.172 | 0.058 | True       |
