# O6 — module annotation (`o5_centered/all`, final network)

Protocol: `docs/O6_annotation_protocol.md` (pre-declared). Labels are for interpretation only; they are not model features and were not used to select modules.

Background: the 5,000 network genes. Sets tested if 10–500 genes remain after restriction. One-sided hypergeometric test; BH FDR within source across all modules; q < 0.05.

## Sources

| file                            | version                               | retrieved   |
|:--------------------------------|:--------------------------------------|:------------|
| h.all.v2026.2.Hs.symbols.gmt    | MSigDB 2026.2.Hs                      | 2026-12-03  |
| Ensembl2Reactome_All_Levels.txt | Reactome release 98                   | 2026-12-03  |
| goa_human.gaf.gz                | GOA human, generated 2026-05-21T08:10 | 2026-12-03  |
| go-basic.obo                    | GO releases/2026-07-26                | 2026-12-03  |

## Gene-set mapping

`members` = distinct set members in the source (Hallmark: set–gene pairs; Reactome: human ENSG rows; GO: annotated symbols after filters); `unmapped` = not resolvable to a unique Ensembl 116 gene (dropped). GO lines excluded: `NOT`-qualified, IEA, ComplexPortal (protein complexes, not genes; not named in the protocol — decided here), terms not current in BP.

| source   |   sets_total |   sets_tested |   members |   unmapped |   lines_used |   lines_iea |   lines_not_qualified |   lines_term_not_current_bp |   lines_complexportal |
|:---------|-------------:|--------------:|----------:|-----------:|-------------:|------------:|----------------------:|----------------------------:|----------------------:|
| Hallmark |           50 |            49 |      7322 |          0 |              |             |                       |                             |                       |
| Reactome |         2843 |           743 |    181219 |         66 |              |             |                       |                             |                       |
| GO_BP    |        12984 |          2617 |     17338 |        476 |       135108 |       64632 |                   620 |                          51 |                  4508 |

## Module labels

| module   |   size | label                                        | label_source   | strongest_term_any_source                                       |   n_sig_hallmark |   n_sig_reactome |   n_sig_go_bp | top_hubs                                                          |
|:---------|-------:|:---------------------------------------------|:---------------|:----------------------------------------------------------------|-----------------:|-----------------:|--------------:|:------------------------------------------------------------------|
| M1       |    645 | allograft rejection                          | Hallmark       | immune response (GO_BP, q=9.4e-86)                              |                8 |               77 |           409 | NCKAP1L, ITGAL, DOCK2, ARHGAP9, IL10RA, LCK, PTPN7, WDFY4         |
| M2       |    247 | g2m checkpoint                               | Hallmark       | cell cycle (GO_BP, q=9.7e-91)                                   |                6 |              109 |           201 | CEP55, BUB1, KIF14, CENPF, CENPE, TPX2, KIF4A, KIF20A             |
| M3       |    188 | kras signaling up                            | Hallmark       | circulatory system development (GO_BP, q=9.6e-08)               |                3 |               10 |           122 | ZEB1, FHL1, CRISPLD2, JAM3, CCDC80, ADGRA2, AKAP12, LRRC32        |
| M4       |    167 | estrogen response early                      | Hallmark       | cilium movement (GO_BP, q=1.9e-08)                              |                1 |                5 |            31 | CFAP69, TPRG1, CACNA1D, DNAAF1, CEP126, EFHC1, DRC3, NOSTRIN      |
| M5       |    167 | Extension of Telomeres                       | Reactome       | DNA metabolic process (GO_BP, q=1.5e-04)                        |                0 |                6 |            17 | PPP1R16A, TONSL, SLC19A1, TOP1MT, THEM6, TIGD5, SLC33A2, ARHGAP39 |
| M6       |    134 | epithelial mesenchymal transition            | Hallmark       | epithelial mesenchymal transition (Hallmark, q=3.0e-15)         |                1 |               13 |            16 | ANTXR1, ADAMTS12, FAP, DACT1, SRPX2, COL8A1, NID2, CDH11          |
| M7       |    105 | negative regulation of developmental process | GO_BP          | negative regulation of developmental process (GO_BP, q=2.7e-02) |                0 |                0 |             4 | OLFML3, EVC, SRPX, NDN, PDGFRL, SNAI2, GAS1, PLSCR4               |
| M8       |     97 | tgf beta signaling                           | Hallmark       | tgf beta signaling (Hallmark, q=1.7e-02)                        |                1 |                2 |             2 | CLEC11A, ARSI, SYDE1, ID3, UNC5B, LZTS1, RFLNB, C11orf96          |
| M9       |     67 | adipogenesis                                 | Hallmark       | vasculature development (GO_BP, q=1.1e-04)                      |                2 |                3 |            54 | CD34, TIE1, ADCY4, ADAM33, ROBO4, NOTCH4, PREX2, FLT4             |
| M10      |     46 | il6 jak stat3 signaling                      | Hallmark       | immune response (GO_BP, q=6.5e-11)                              |                5 |                8 |            75 | ADAMDEC1, CXCL11, TNF, TNFSF13B, CCR1, TMEM150B, FPR3, BCL2A1     |

`label` follows the pre-declared rule (Hallmark → Reactome → GO BP). `strongest_term_any_source` (lowest q, each q from its own source's BH family) is a descriptive column added after seeing the results, **not** an amendment of the rule; it is shown because for some modules a Hallmark term with few genes and a weak q wins under the rule while a much stronger GO/Reactome signal exists. Read both, plus the hubs.

## Top terms per module (q < 0.05, up to 5 per source)

### M1 — allograft rejection

| source   | set_name                                                                 |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-------------------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | allograft rejection                                                      |        75 |                      106 |              5.48 | 5.1e-44 | 8.3e-42 |
| Hallmark | interferon gamma response                                                |        63 |                       99 |              4.93 | 8.8e-33 | 1.1e-30 |
| Hallmark | interferon alpha response                                                |        29 |                       44 |              5.11 | 3.1e-16 | 2.2e-14 |
| Hallmark | complement                                                               |        31 |                       74 |              3.25 | 3.9e-10 | 2.4e-08 |
| Hallmark | inflammatory response                                                    |        40 |                      119 |              2.61 | 3e-09   | 1.6e-07 |
| Reactome | Adaptive Immune System                                                   |       128 |                      282 |              3.52 | 3e-44   | 4.5e-41 |
| Reactome | Innate Immune System                                                     |       121 |                      299 |              3.14 | 1.7e-35 | 1e-32   |
| Reactome | Cytokine Signaling in Immune system                                      |       107 |                      253 |              3.28 | 2.6e-33 | 1.3e-30 |
| Reactome | Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell |        43 |                       64 |              5.21 | 4.7e-24 | 1.9e-21 |
| Reactome | Signaling by the B Cell Receptor (BCR)                                   |        25 |                       28 |              6.92 | 8.6e-20 | 3e-17   |
| GO_BP    | immune response                                                          |       208 |                      399 |              4.04 | 1.1e-89 | 9.4e-86 |
| GO_BP    | regulation of immune response                                            |       182 |                      340 |              4.15 | 7.5e-80 | 3.9e-76 |
| GO_BP    | positive regulation of immune system process                             |       184 |                      357 |              4    | 3.9e-77 | 1.5e-73 |
| GO_BP    | leukocyte activation                                                     |       130 |                      209 |              4.82 | 1.4e-66 | 4.6e-63 |
| GO_BP    | positive regulation of immune response                                   |       137 |                      235 |              4.52 | 3.5e-65 | 1e-61   |

### M2 — g2m checkpoint

| source   | set_name                   |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:---------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | g2m checkpoint             |        57 |                       73 |             15.81 | 1.2e-62 | 6e-60   |
| Hallmark | e2f targets                |        52 |                       75 |             14.04 | 2.3e-52 | 5.6e-50 |
| Hallmark | mitotic spindle            |        28 |                       58 |              9.77 | 4.6e-22 | 4.5e-20 |
| Hallmark | spermatogenesis            |        10 |                       41 |              4.94 | 2.1e-05 | 0.00073 |
| Hallmark | myc targets v1             |         5 |                       11 |              9.2  | 0.0001  | 0.0029  |
| Reactome | Cell Cycle                 |        91 |                      169 |             10.9  | 3.6e-79 | 2.7e-75 |
| Reactome | Cell Cycle, Mitotic        |        81 |                      138 |             11.88 | 4.5e-74 | 1.7e-70 |
| Reactome | Cell Cycle Checkpoints     |        52 |                       75 |             14.04 | 2.3e-52 | 5.6e-49 |
| Reactome | M Phase                    |        47 |                       74 |             12.86 | 1.8e-44 | 3.4e-41 |
| Reactome | Mitotic Prometaphase       |        37 |                       49 |             15.29 | 1.7e-39 | 2.1e-36 |
| GO_BP    | cell cycle                 |       115 |                      239 |              9.74 | 3.7e-95 | 9.7e-91 |
| GO_BP    | cell cycle process         |       111 |                      225 |              9.99 | 5.7e-93 | 7.4e-89 |
| GO_BP    | mitotic cell cycle         |        91 |                      156 |             11.81 | 1.3e-83 | 8.6e-80 |
| GO_BP    | mitotic cell cycle process |        84 |                      138 |             12.32 | 6e-79   | 2.6e-75 |
| GO_BP    | chromosome segregation     |        56 |                       83 |             13.66 | 2e-55   | 3.7e-52 |

### M3 — kras signaling up

| source   | set_name                                       |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-----------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | kras signaling up                              |        15 |                      108 |              3.69 | 9.8e-06 | 0.0004  |
| Hallmark | uv response dn                                 |         9 |                       63 |              3.8  | 0.00051 | 0.012   |
| Hallmark | angiogenesis                                   |         4 |                       16 |              6.65 | 0.0025  | 0.045   |
| Reactome | Hemostasis                                     |        21 |                      218 |              2.56 | 5.6e-05 | 0.0026  |
| Reactome | Signaling by FGFR                              |         6 |                       21 |              7.6  | 8.8e-05 | 0.004   |
| Reactome | Signaling by FGFR1                             |         5 |                       14 |              9.5  | 0.00011 | 0.0046  |
| Reactome | Signaling by Receptor Tyrosine Kinases         |        18 |                      191 |              2.51 | 0.00026 | 0.0099  |
| Reactome | Cell surface interactions at the vascular wall |         9 |                       61 |              3.92 | 0.0004  | 0.015   |
| GO_BP    | circulatory system development                 |        30 |                      229 |              3.48 | 9.9e-10 | 9.6e-08 |
| GO_BP    | regulation of cell migration                   |        36 |                      339 |              2.82 | 6.3e-09 | 5.4e-07 |
| GO_BP    | regulation of locomotion                       |        37 |                      356 |              2.76 | 6.8e-09 | 5.8e-07 |
| GO_BP    | regulation of cell motility                    |        36 |                      349 |              2.74 | 1.4e-08 | 1.1e-06 |
| GO_BP    | vasculature development                        |        21 |                      139 |              4.02 | 3.3e-08 | 2.6e-06 |

### M4 — estrogen response early

| source   | set_name                                                        |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:----------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | estrogen response early                                         |        13 |                      136 |              2.86 | 0.00055 | 0.013   |
| Reactome | Transmission across Chemical Synapses                           |        11 |                       85 |              3.87 | 0.0001  | 0.0046  |
| Reactome | Activation of NMDA receptors and postsynaptic events            |         6 |                       26 |              6.91 | 0.00017 | 0.0067  |
| Reactome | Neuronal System                                                 |        13 |                      132 |              2.95 | 0.00041 | 0.015   |
| Reactome | Metabolism of amino acids and derivatives                       |        10 |                       90 |              3.33 | 0.00075 | 0.026   |
| Reactome | Neurotransmitter receptors and postsynaptic signal transmission |         8 |                       61 |              3.93 | 0.00085 | 0.029   |
| GO_BP    | cilium movement                                                 |        15 |                       56 |              8.02 | 1.9e-10 | 1.9e-08 |
| GO_BP    | microtubule-based movement                                      |        19 |                      110 |              5.17 | 2.2e-09 | 2.1e-07 |
| GO_BP    | cilium assembly                                                 |        17 |                       87 |              5.85 | 2.3e-09 | 2.1e-07 |
| GO_BP    | cilium organization                                             |        17 |                       99 |              5.14 | 1.8e-08 | 1.5e-06 |
| GO_BP    | motile cilium assembly                                          |         9 |                       23 |             11.72 | 2.3e-08 | 1.8e-06 |

### M5 — Extension of Telomeres

| source   | set_name                                                      |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:--------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Reactome | Extension of Telomeres                                        |         5 |                       12 |             12.48 | 2.6e-05 | 0.0013  |
| Reactome | rRNA processing                                               |         5 |                       15 |              9.98 | 9e-05   | 0.004   |
| Reactome | Telomere Maintenance                                          |         5 |                       22 |              6.8  | 0.00065 | 0.023   |
| Reactome | Chromosome Maintenance                                        |         6 |                       33 |              5.44 | 0.00066 | 0.024   |
| Reactome | Major pathway of rRNA processing in the nucleolus and cytosol |         4 |                       13 |              9.21 | 0.00068 | 0.024   |
| GO_BP    | DNA metabolic process                                         |        16 |                      123 |              3.89 | 2.5e-06 | 0.00015 |
| GO_BP    | DNA replication                                               |        10 |                       48 |              6.24 | 2.9e-06 | 0.00017 |
| GO_BP    | nucleobase-containing compound metabolic process              |        27 |                      353 |              2.29 | 3.3e-05 | 0.0016  |
| GO_BP    | telomere organization                                         |         5 |                       13 |             11.52 | 4.1e-05 | 0.0019  |
| GO_BP    | telomere maintenance                                          |         5 |                       13 |             11.52 | 4.1e-05 | 0.0019  |

### M6 — epithelial mesenchymal transition

| source   | set_name                                                  |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:----------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | epithelial mesenchymal transition                         |        25 |                      111 |              8.4  | 3.7e-17 | 3e-15   |
| Reactome | Extracellular matrix organization                         |        24 |                      155 |              5.78 | 1.2e-12 | 2e-10   |
| Reactome | Collagen formation                                        |        10 |                       42 |              8.88 | 9.7e-08 | 8.3e-06 |
| Reactome | Collagen biosynthesis and modifying enzymes               |         8 |                       28 |             10.66 | 4.3e-07 | 3.1e-05 |
| Reactome | Collagen degradation                                      |         7 |                       26 |             10.05 | 3.6e-06 | 0.00022 |
| Reactome | Degradation of the extracellular matrix                   |         9 |                       55 |              6.11 | 1.2e-05 | 0.00066 |
| GO_BP    | external encapsulating structure organization             |        23 |                      113 |              7.59 | 8.2e-15 | 1.2e-12 |
| GO_BP    | extracellular matrix organization                         |        23 |                      113 |              7.59 | 8.2e-15 | 1.2e-12 |
| GO_BP    | extracellular structure organization                      |        23 |                      114 |              7.53 | 1e-14   | 1.4e-12 |
| GO_BP    | collagen fibril organization                              |         8 |                       26 |             11.48 | 2.2e-07 | 1.6e-05 |
| GO_BP    | regulation of cellular response to growth factor stimulus |        11 |                      100 |              4.1  | 6.3e-05 | 0.0028  |

### M7 — negative regulation of developmental process

| source   | set_name                                     |   overlap |   set_size_in_background |   fold_enrichment |       p |     q |
|:---------|:---------------------------------------------|----------:|-------------------------:|------------------:|--------:|------:|
| GO_BP    | negative regulation of developmental process |        14 |                      256 |              2.6  | 0.00083 | 0.027 |
| GO_BP    | negative regulation of cell differentiation  |        11 |                      185 |              2.83 | 0.0016  | 0.046 |
| GO_BP    | purine nucleotide metabolic process          |         6 |                       62 |              4.61 | 0.0018  | 0.05  |
| GO_BP    | positive regulation of angiogenesis          |         6 |                       62 |              4.61 | 0.0018  | 0.05  |

### M8 — tgf beta signaling

| source   | set_name                                        |   overlap |   set_size_in_background |   fold_enrichment |       p |     q |
|:---------|:------------------------------------------------|----------:|-------------------------:|------------------:|--------:|------:|
| Hallmark | tgf beta signaling                              |         3 |                       10 |             15.46 | 0.00077 | 0.017 |
| Reactome | IL-6-type cytokine receptor ligand interactions |         3 |                       10 |             15.46 | 0.00077 | 0.027 |
| Reactome | Interleukin-6 family signaling                  |         3 |                       11 |             14.06 | 0.001   | 0.035 |
| GO_BP    | intermediate filament cytoskeleton organization |         4 |                       25 |              8.25 | 0.0012  | 0.037 |
| GO_BP    | intermediate filament-based process             |         4 |                       26 |              7.93 | 0.0014  | 0.042 |

### M9 — adipogenesis

| source   | set_name                                         |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | adipogenesis                                     |         5 |                       60 |              6.22 | 0.0011  | 0.023   |
| Hallmark | il6 jak stat3 signaling                          |         4 |                       40 |              7.46 | 0.0019  | 0.035   |
| Reactome | ABC-family protein mediated transport            |         4 |                       20 |             14.93 | 0.00012 | 0.0051  |
| Reactome | ABC transporters in lipid homeostasis            |         3 |                       10 |             22.39 | 0.00026 | 0.0099  |
| Reactome | ECM proteoglycans                                |         4 |                       37 |              8.07 | 0.0014  | 0.045   |
| GO_BP    | vasculature development                          |        11 |                      139 |              5.91 | 1.7e-06 | 0.00011 |
| GO_BP    | extracellular matrix assembly                    |         5 |                       19 |             19.64 | 3.7e-06 | 0.00021 |
| GO_BP    | regulation of anatomical structure morphogenesis |        14 |                      256 |              4.08 | 5.1e-06 | 0.00028 |
| GO_BP    | cell adhesion                                    |        16 |                      339 |              3.52 | 6.5e-06 | 0.00036 |
| GO_BP    | circulatory system development                   |        13 |                      229 |              4.24 | 7.8e-06 | 0.00042 |

### M10 — il6 jak stat3 signaling

| source   | set_name                                                                  |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:--------------------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | il6 jak stat3 signaling                                                   |         6 |                       40 |             16.3  | 1.3e-06 | 5.9e-05 |
| Hallmark | allograft rejection                                                       |         7 |                      106 |              7.18 | 4.3e-05 | 0.0014  |
| Hallmark | inflammatory response                                                     |         7 |                      119 |              6.39 | 9e-05   | 0.0028  |
| Hallmark | interferon gamma response                                                 |         6 |                       99 |              6.59 | 0.00026 | 0.007   |
| Hallmark | tnfa signaling via nfkb                                                   |         6 |                      105 |              6.21 | 0.00035 | 0.0091  |
| Reactome | Chemokine receptors bind chemokines                                       |         4 |                       28 |             15.53 | 0.00011 | 0.0047  |
| Reactome | Interleukin-4 and Interleukin-13 signaling                                |         5 |                       57 |              9.53 | 0.00015 | 0.0062  |
| Reactome | Peptide ligand-binding receptors                                          |         5 |                       61 |              8.91 | 0.00021 | 0.0084  |
| Reactome | Signaling by Interleukins                                                 |         7 |                      147 |              5.18 | 0.00034 | 0.013   |
| Reactome | Cytokine Signaling in Immune system                                       |         9 |                      253 |              3.87 | 0.0004  | 0.015   |
| GO_BP    | immune response                                                           |        22 |                      399 |              5.99 | 5.3e-13 | 6.5e-11 |
| GO_BP    | defense response                                                          |        19 |                      372 |              5.55 | 1.5e-10 | 1.5e-08 |
| GO_BP    | defense response to other organism                                        |        14 |                      186 |              8.18 | 5e-10   | 5.1e-08 |
| GO_BP    | biological process involved in interspecies interaction between organisms |        17 |                      318 |              5.81 | 9.7e-10 | 9.5e-08 |
| GO_BP    | response to external biotic stimulus                                      |        16 |                      293 |              5.94 | 2.6e-09 | 2.3e-07 |

