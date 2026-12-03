# O5 — consensus co-expression networks

Protocol: `docs/O5_network_protocol.md` (pre-declared). R R version 4.3.3 (2024-02-29), WGCNA 1.74.

## Networks
| fold           | studies                                 | powers   | R2_reached          |   modules |   grey_genes |
|:---------------|:----------------------------------------|:---------|:--------------------|----------:|-------------:|
| all            | GSE192341,GSE240671,GSE280902,GSE341672 | 7,6,5,9  | TRUE,TRUE,TRUE,TRUE |        17 |         1712 |
| lodo_GSE192341 | GSE240671,GSE280902,GSE341672           | 6,5,9    | TRUE,TRUE,TRUE      |        15 |         1752 |
| lodo_GSE240671 | GSE192341,GSE280902,GSE341672           | 7,5,9    | TRUE,TRUE,TRUE      |        19 |         1452 |
| lodo_GSE280902 | GSE192341,GSE240671,GSE341672           | 6,6,9    | TRUE,TRUE,TRUE      |        20 |         1434 |
| lodo_GSE341672 | GSE192341,GSE240671,GSE280902           | 7,6,5    | TRUE,TRUE,TRUE      |         6 |         1719 |

## Module concordance across LODO folds
Best Jaccard overlap of each final-network module with any module of each LODO network
(shared genes only). High values mean the module is rediscovered when a study is left out.

|   final_module |   lodo_GSE192341 |   lodo_GSE240671 |   lodo_GSE280902 |   lodo_GSE341672 |   median |   min |   size | top_hubs                                         |
|---------------:|-----------------:|-----------------:|-----------------:|-----------------:|---------:|------:|-------:|:-------------------------------------------------|
|              1 |             0.92 |             0.74 |             0.92 |             0.87 |     0.9  |  0.74 |    666 | NCKAP1L, DOCK2, ITGAL, LCK, PTPN7, IL10RA        |
|              2 |             0.7  |             0.72 |             0.77 |             0.56 |     0.71 |  0.56 |    304 | KIF14, TPX2, FOXM1, KIF20A, CEP55, MELK          |
|              3 |             0.51 |             0.6  |             0.6  |             0.31 |     0.56 |  0.31 |    258 | KRT16, KRT17, MICALL1, KRT6B, CHST3, GSDMC       |
|              4 |             0.61 |             0.61 |             0.51 |             0.27 |     0.56 |  0.27 |    255 | TMEM144, CCDC125, DNAAF1, SPEF2, CACNA1D, CFAP69 |
|              5 |             0.53 |             0.29 |             0.5  |             0.17 |     0.4  |  0.17 |    245 | PIGQ, STARD10, CCDC24, RAB11FIP3, FAAH, RAB17    |
|              6 |             0.47 |             0.51 |             0.57 |             0.34 |     0.49 |  0.34 |    235 | ANTXR1, CDH11, NID2, SRPX2, ADAM12, DACT1        |
|              7 |             0.35 |             0.54 |             0.66 |             0.11 |     0.44 |  0.11 |    214 | NME3, NUDT16L1, TFF3, ANTKMT, TCEAL1, OCEL1      |
|              8 |             0.23 |             0.5  |             0.46 |             0.23 |     0.35 |  0.23 |    202 | TCF7L1, ZNF462, CRYAB, SLC25A37, RSU1, TTLL4     |
|              9 |             0.47 |             0.33 |             0.53 |             0.21 |     0.4  |  0.21 |    131 | EVC, NDN, PDGFRL, OLFML3, CLEC11A, FMOD          |
|             10 |             0.3  |             0.19 |             0.45 |             0.18 |     0.24 |  0.18 |    130 | TGFB1I1, EFEMP2, BMP1, PODN, PHLDB1, THY1        |
|             11 |             0.36 |             0.5  |             0.52 |             0.08 |     0.43 |  0.08 |    116 | RRP1, KIFC3, CDC42EP1, POR, MELTF, MCM5          |
|             12 |             0.19 |             0.25 |             0.43 |             0.17 |     0.22 |  0.17 |    108 | SLC7A8, TBC1D9, INPP4B, ATOSA, CCDC170, ANKRD30A |
|             13 |             0.19 |             0.31 |             0.2  |             0.09 |     0.19 |  0.09 |    101 | KDM4B, P4HTM, IDUA, BAIAP3, EME2, TMEM175        |
|             14 |             0.44 |             0.28 |             0.59 |             0.06 |     0.36 |  0.06 |     84 | ICAM1, TNF, ADAMDEC1, HK3, BCL2A1, PIM1          |
|             15 |             0.18 |             0.14 |             0.41 |             0.07 |     0.16 |  0.07 |     83 | ATP8B1, FRS2, GASK1B, NUDT12, MYO5C, SPRED2      |
|             16 |             0.04 |             0.03 |             0.51 |             0.07 |     0.06 |  0.03 |     79 | PLA2G12A, TOM1L1, SCOC, SLC19A2, TMTC3, CDS1     |
|             17 |             0.27 |             0.47 |             0.25 |             0.11 |     0.26 |  0.11 |     77 | CD34, CDH5, DIPK2B, IGF1, RHOJ, PREX2            |

## Module containment across LODO folds
Share of a final module's genes that fall into ONE module of the LODO network. Unlike Jaccard,
this is not penalized when a fold merges several final modules (coarser granularity).

|   final_module |   lodo_GSE192341 |   lodo_GSE240671 |   lodo_GSE280902 |   lodo_GSE341672 |   median |   min |
|---------------:|-----------------:|-----------------:|-----------------:|-----------------:|---------:|------:|
|              1 |             0.96 |             0.81 |             0.98 |             0.96 |     0.96 |  0.81 |
|              2 |             0.88 |             0.91 |             0.86 |             0.75 |     0.87 |  0.75 |
|              3 |             0.63 |             0.83 |             0.83 |             0.86 |     0.83 |  0.63 |
|              4 |             0.8  |             0.8  |             0.6  |             0.93 |     0.8  |  0.6  |
|              5 |             0.72 |             0.39 |             0.69 |             0.7  |     0.7  |  0.39 |
|              6 |             0.53 |             0.71 |             0.65 |             0.8  |     0.68 |  0.53 |
|              7 |             0.4  |             0.82 |             0.8  |             0.53 |     0.67 |  0.4  |
|              8 |             0.43 |             0.65 |             0.63 |             0.82 |     0.64 |  0.43 |
|              9 |             0.73 |             0.41 |             0.61 |             0.9  |     0.67 |  0.41 |
|             10 |             0.34 |             0.47 |             0.62 |             0.76 |     0.55 |  0.34 |
|             11 |             0.87 |             0.6  |             0.79 |             0.56 |     0.69 |  0.56 |
|             12 |             0.42 |             0.36 |             0.68 |             0.44 |     0.43 |  0.36 |
|             13 |             0.58 |             0.71 |             0.6  |             0.79 |     0.65 |  0.58 |
|             14 |             0.74 |             0.81 |             0.74 |             0.5  |     0.74 |  0.5  |
|             15 |             0.49 |             0.49 |             0.69 |             0.76 |     0.59 |  0.49 |
|             16 |             0.18 |             0.15 |             0.67 |             0.8  |     0.43 |  0.15 |
|             17 |             0.91 |             0.59 |             0.51 |             0.73 |     0.66 |  0.51 |

Summary: median containment 0.67; median Jaccard 0.40;
modules per fold ['17', '15', '19', '20', '6'].

## Bootstrap stability of the final network
_not run yet_
