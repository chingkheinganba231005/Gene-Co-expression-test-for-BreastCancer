# O6 — module annotation (`phase3/network/all`, final network)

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
| Hallmark |           50 |            50 |      7322 |          0 |              |             |                       |                             |                       |
| Reactome |         2843 |           920 |    181219 |         66 |              |             |                       |                             |                       |
| GO_BP    |        12984 |          2856 |     17338 |        476 |       135108 |       64632 |                   620 |                          51 |                  4508 |

## Module labels

| module   |   size | label                             | label_source   | strongest_term_any_source                               |   n_sig_hallmark |   n_sig_reactome |   n_sig_go_bp | top_hubs                                                        |
|:---------|-------:|:----------------------------------|:---------------|:--------------------------------------------------------|-----------------:|-----------------:|--------------:|:----------------------------------------------------------------|
| M1       |    543 | allograft rejection               | Hallmark       | immune response (GO_BP, q=5.8e-83)                      |                9 |               84 |           497 | CD48, ARHGAP25, IL10RA, CD53, SLA, HCLS1, PLEK, SASH3           |
| M2       |    456 | epithelial mesenchymal transition | Hallmark       | epithelial mesenchymal transition (Hallmark, q=1.4e-37) |                8 |               37 |           205 | FBN1, ANGPTL2, ADGRA2, ECM2, PDGFRB, CAVIN1, GLT8D2, DCN        |
| M3       |    407 | e2f targets                       | Hallmark       | Cell Cycle (Reactome, q=5.6e-74)                        |                8 |              168 |           249 | NCAPG, CEP55, DLGAP5, ASPM, CDK1, CCNA2, NEK2, TTK              |
| M4       |    255 | myc targets v2                    | Hallmark       | Metabolism of RNA (Reactome, q=9.4e-06)                 |                1 |                7 |            14 | FARSA, GPS1, EXOSC4, SLC52A2, MLST8, SLC25A10, RECQL4, NR2F6    |
| M5       |    232 | fatty acid metabolism             | Hallmark       | cilium organization (GO_BP, q=8.3e-05)                  |                1 |                3 |            26 | TMEM106B, DMXL1, ANKRA2, DYNC2LI1, CETN3, ZFYVE16, SCAMP1, POLI |
| M6       |    143 | g2m checkpoint                    | Hallmark       | nucleic acid metabolic process (GO_BP, q=6.4e-05)       |                1 |                4 |            30 | POLQ, TROAP, CENPA, RAD54L, AUNIP, E2F1, BLM, PKMYT1            |
| M7       |     73 | epithelial mesenchymal transition | Hallmark       | epithelial mesenchymal transition (Hallmark, q=1.7e-09) |                6 |                7 |            36 | PLAU, SULF1, MMP11, MMP13, CEMIP, GREM1, TNFAIP6, COL11A1       |
| M8       |     44 | interferon alpha response         | Hallmark       | interferon alpha response (Hallmark, q=3.8e-49)         |                4 |               19 |            98 | OAS2, IFI44L, MX1, OAS1, RSAD2, IFIT3, IFIT1, ISG15             |

`label` follows the pre-declared rule (Hallmark → Reactome → GO BP). `strongest_term_any_source` (lowest q, each q from its own source's BH family) is a descriptive column added after seeing the results, **not** an amendment of the rule; it is shown because for some modules a Hallmark term with few genes and a weak q wins under the rule while a much stronger GO/Reactome signal exists. Read both, plus the hubs.

## Top terms per module (q < 0.05, up to 5 per source)

### M1 — allograft rejection

| source   | set_name                                                                 |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-------------------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | allograft rejection                                                      |        82 |                      113 |              6.68 | 7.5e-56 | 1.5e-53 |
| Hallmark | inflammatory response                                                    |        52 |                      122 |              3.92 | 5.8e-20 | 3.3e-18 |
| Hallmark | interferon gamma response                                                |        46 |                      105 |              4.03 | 2.4e-18 | 1.2e-16 |
| Hallmark | complement                                                               |        36 |                       97 |              3.42 | 5.7e-12 | 2.1e-10 |
| Hallmark | il6 jak stat3 signaling                                                  |        21 |                       42 |              4.6  | 2.3e-10 | 7.2e-09 |
| Reactome | Innate Immune System                                                     |       128 |                      357 |              3.3  | 1.1e-39 | 2e-36   |
| Reactome | Adaptive Immune System                                                   |       115 |                      340 |              3.11 | 1.2e-32 | 1.3e-29 |
| Reactome | Cytokine Signaling in Immune system                                      |       103 |                      308 |              3.08 | 1.3e-28 | 1.2e-25 |
| Reactome | Immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell |        36 |                       47 |              7.05 | 3.7e-26 | 2.1e-23 |
| Reactome | Signaling by Interleukins                                                |        69 |                      181 |              3.51 | 7.2e-23 | 2.6e-20 |
| GO_BP    | immune response                                                          |       191 |                      403 |              4.36 | 2.5e-87 | 5.8e-83 |
| GO_BP    | regulation of immune response                                            |       169 |                      342 |              4.55 | 9.9e-80 | 1.1e-75 |
| GO_BP    | positive regulation of immune system process                             |       170 |                      349 |              4.49 | 5.6e-79 | 4.3e-75 |
| GO_BP    | leukocyte activation                                                     |       122 |                      216 |              5.2  | 7.9e-65 | 3e-61   |
| GO_BP    | regulation of leukocyte activation                                       |       112 |                      198 |              5.21 | 2.4e-59 | 6e-56   |

### M2 — epithelial mesenchymal transition

| source   | set_name                                    |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:--------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | epithelial mesenchymal transition           |        71 |                      136 |              5.72 | 2.1e-39 | 1.4e-37 |
| Hallmark | coagulation                                 |        20 |                       64 |              3.43 | 4.6e-07 | 1e-05   |
| Hallmark | uv response dn                              |        24 |                       88 |              2.99 | 5.6e-07 | 1.2e-05 |
| Hallmark | angiogenesis                                |        11 |                       22 |              5.48 | 9e-07   | 1.6e-05 |
| Hallmark | apical junction                             |        24 |                      103 |              2.55 | 1.1e-05 | 0.00018 |
| Reactome | Extracellular matrix organization           |        58 |                      154 |              4.13 | 6.8e-23 | 2.6e-20 |
| Reactome | ECM proteoglycans                           |        17 |                       36 |              5.18 | 2.6e-09 | 2.4e-07 |
| Reactome | Collagen formation                          |        18 |                       43 |              4.59 | 9.7e-09 | 7.9e-07 |
| Reactome | Degradation of the extracellular matrix     |        21 |                       59 |              3.9  | 1.8e-08 | 1.4e-06 |
| Reactome | Collagen biosynthesis and modifying enzymes |        14 |                       28 |              5.48 | 2.8e-08 | 1.9e-06 |
| GO_BP    | circulatory system development              |        80 |                      253 |              3.47 | 1.5e-25 | 4e-23   |
| GO_BP    | vasculature development                     |        54 |                      156 |              3.8  | 2.3e-19 | 4e-17   |
| GO_BP    | tube development                            |        59 |                      205 |              3.16 | 1e-16   | 1.5e-14 |
| GO_BP    | blood vessel development                    |        48 |                      144 |              3.65 | 1.5e-16 | 2.1e-14 |
| GO_BP    | blood vessel morphogenesis                  |        46 |                      134 |              3.76 | 1.9e-16 | 2.6e-14 |

### M3 — e2f targets

| source   | set_name                       |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | e2f targets                    |        83 |                      111 |              9.19 | 2.1e-69 | 8.3e-67 |
| Hallmark | g2m checkpoint                 |        70 |                      104 |              8.27 | 4.4e-53 | 5.9e-51 |
| Hallmark | mitotic spindle                |        32 |                       92 |              4.27 | 2.5e-13 | 1.1e-11 |
| Hallmark | myc targets v1                 |        17 |                       27 |              7.74 | 8.7e-13 | 3.5e-11 |
| Hallmark | dna repair                     |        17 |                       41 |              5.09 | 5.3e-09 | 1.5e-07 |
| Reactome | Cell Cycle                     |       124 |                      235 |              6.48 | 7.6e-78 | 5.6e-74 |
| Reactome | Cell Cycle, Mitotic            |       105 |                      196 |              6.58 | 5.2e-66 | 1.9e-62 |
| Reactome | Cell Cycle Checkpoints         |        63 |                      101 |              7.66 | 1.3e-44 | 3.2e-41 |
| Reactome | M Phase                        |        58 |                      115 |              6.2  | 6.4e-34 | 9.4e-31 |
| Reactome | Mitotic Prometaphase           |        44 |                       80 |              6.76 | 6.3e-28 | 4.6e-25 |
| GO_BP    | cell cycle process             |       121 |                      270 |              5.51 | 3.7e-65 | 2.1e-61 |
| GO_BP    | cell cycle                     |       124 |                      285 |              5.35 | 4.8e-65 | 2.2e-61 |
| GO_BP    | mitotic cell cycle             |       102 |                      204 |              6.14 | 4.2e-60 | 1.4e-56 |
| GO_BP    | mitotic cell cycle process     |        97 |                      185 |              6.44 | 1.6e-59 | 4.5e-56 |
| GO_BP    | nucleic acid metabolic process |       136 |                      441 |              3.79 | 4.9e-50 | 7.1e-47 |

### M4 — myc targets v2

| source   | set_name                                                      |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:--------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | myc targets v2                                                |         9 |                       28 |              6.3  | 6e-06   | 9.9e-05 |
| Reactome | Metabolism of RNA                                             |        20 |                      103 |              3.81 | 1.5e-07 | 9.4e-06 |
| Reactome | Major pathway of rRNA processing in the nucleolus and cytosol |         7 |                       26 |              5.28 | 0.00024 | 0.0067  |
| Reactome | rRNA processing in the nucleus and cytosol                    |         7 |                       27 |              5.08 | 0.0003  | 0.0084  |
| Reactome | rRNA processing                                               |         7 |                       28 |              4.9  | 0.00039 | 0.011   |
| Reactome | Nucleotide Excision Repair                                    |         6 |                       25 |              4.71 | 0.0013  | 0.031   |
| GO_BP    | ribonucleoprotein complex biogenesis                          |        17 |                       80 |              4.17 | 3.5e-07 | 1.6e-05 |
| GO_BP    | ribosome biogenesis                                           |        12 |                       59 |              3.99 | 3.1e-05 | 0.001   |
| GO_BP    | nucleic acid metabolic process                                |        42 |                      441 |              1.87 | 4e-05   | 0.0013  |
| GO_BP    | protein-RNA complex assembly                                  |         8 |                       31 |              5.06 | 0.00012 | 0.0034  |
| GO_BP    | rRNA processing                                               |         9 |                       41 |              4.3  | 0.00017 | 0.0048  |

### M5 — fatty acid metabolism

| source   | set_name                                                               |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-----------------------------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | fatty acid metabolism                                                  |        11 |                       69 |              3.44 | 0.00028 | 0.0038  |
| Reactome | Assembly of the 9+0 primary cilium                                     |        10 |                       59 |              3.65 | 0.00032 | 0.0088  |
| Reactome | Cilium Assembly                                                        |        10 |                       69 |              3.12 | 0.0012  | 0.028   |
| Reactome | Intraflagellar transport                                               |         5 |                       19 |              5.67 | 0.0014  | 0.033   |
| GO_BP    | cilium organization                                                    |        16 |                       88 |              3.92 | 2e-06   | 8.3e-05 |
| GO_BP    | intracellular transport                                                |        31 |                      285 |              2.34 | 5.6e-06 | 0.00021 |
| GO_BP    | cilium assembly                                                        |        14 |                       78 |              3.87 | 1e-05   | 0.00039 |
| GO_BP    | regulation of intracellular steroid hormone receptor signaling pathway |         7 |                       21 |              7.18 | 2.8e-05 | 0.00096 |
| GO_BP    | cellular localization                                                  |        40 |                      452 |              1.91 | 3.7e-05 | 0.0012  |

### M6 — g2m checkpoint

| source   | set_name                                          |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:--------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | g2m checkpoint                                    |        11 |                      104 |              3.7  | 0.00016 | 0.0023  |
| Reactome | DNA Repair                                        |        10 |                       97 |              3.6  | 0.0004  | 0.011   |
| Reactome | Negative epigenetic regulation of rRNA expression |         4 |                       18 |              7.77 | 0.0014  | 0.034   |
| Reactome | Transcriptional Regulation by TP53                |        10 |                      117 |              2.99 | 0.0017  | 0.04    |
| Reactome | Homology Directed Repair                          |         6 |                       47 |              4.46 | 0.002   | 0.045   |
| GO_BP    | nucleic acid metabolic process                    |        31 |                      441 |              2.46 | 1.5e-06 | 6.4e-05 |
| GO_BP    | cell cycle process                                |        23 |                      270 |              2.98 | 1.8e-06 | 7.3e-05 |
| GO_BP    | cell cycle                                        |        23 |                      285 |              2.82 | 4.4e-06 | 0.00017 |
| GO_BP    | microtubule cytoskeleton organization             |        15 |                      168 |              3.12 | 7.6e-05 | 0.0023  |
| GO_BP    | nucleic acid biosynthetic process                 |        19 |                      263 |              2.53 | 0.00015 | 0.0043  |

### M7 — epithelial mesenchymal transition

| source   | set_name                                      |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:----------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | epithelial mesenchymal transition             |        16 |                      136 |              8.06 | 5.2e-11 | 1.7e-09 |
| Hallmark | inflammatory response                         |         8 |                      122 |              4.49 | 0.00036 | 0.0046  |
| Hallmark | tgf beta signaling                            |         4 |                       27 |             10.15 | 0.00057 | 0.0071  |
| Hallmark | tnfa signaling via nfkb                       |         8 |                      137 |              4    | 0.00078 | 0.0094  |
| Hallmark | hypoxia                                       |         7 |                      119 |              4.03 | 0.0016  | 0.019   |
| Reactome | Extracellular matrix organization             |        15 |                      154 |              6.67 | 3.4e-09 | 3e-07   |
| Reactome | Collagen formation                            |         6 |                       43 |              9.56 | 3.1e-05 | 0.0012  |
| Reactome | Collagen biosynthesis and modifying enzymes   |         5 |                       28 |             12.23 | 4.4e-05 | 0.0015  |
| Reactome | Collagen degradation                          |         5 |                       31 |             11.05 | 7.3e-05 | 0.0023  |
| Reactome | ECM proteoglycans                             |         5 |                       36 |              9.51 | 0.00015 | 0.0045  |
| GO_BP    | extracellular matrix organization             |        14 |                       92 |             10.42 | 2.8e-11 | 2.3e-09 |
| GO_BP    | extracellular structure organization          |        14 |                       93 |             10.31 | 3.3e-11 | 2.6e-09 |
| GO_BP    | external encapsulating structure organization |        14 |                       93 |             10.31 | 3.3e-11 | 2.6e-09 |
| GO_BP    | skeletal system development                   |        15 |                      123 |              8.35 | 1.4e-10 | 1e-08   |
| GO_BP    | regulation of plasminogen activation          |         4 |                       10 |             27.4  | 8.2e-06 | 0.00031 |

### M8 — interferon alpha response

| source   | set_name                                             |   overlap |   set_size_in_background |   fold_enrichment |       p |       q |
|:---------|:-----------------------------------------------------|----------:|-------------------------:|------------------:|--------:|--------:|
| Hallmark | interferon alpha response                            |        28 |                       45 |             70.71 | 3.8e-51 | 3.8e-49 |
| Hallmark | interferon gamma response                            |        32 |                      105 |             34.63 | 2e-46   | 1.6e-44 |
| Hallmark | inflammatory response                                |         8 |                      122 |              7.45 | 8.5e-06 | 0.00014 |
| Hallmark | tnfa signaling via nfkb                              |         7 |                      137 |              5.81 | 0.00016 | 0.0023  |
| Reactome | Interferon alpha/beta signaling                      |        19 |                       32 |             67.47 | 3e-33   | 3.7e-30 |
| Reactome | Interferon Signaling                                 |        23 |                      107 |             24.43 | 4.7e-28 | 3.8e-25 |
| Reactome | Cytokine Signaling in Immune system                  |        25 |                      308 |              9.22 | 1e-19   | 2.6e-17 |
| Reactome | Antimicrobial mechanism of IFN-stimulated genes      |        13 |                       59 |             25.04 | 8.3e-16 | 1.7e-13 |
| Reactome | Modulation of host responses by IFN-stimulated genes |         7 |                       10 |             79.55 | 2.9e-13 | 4.8e-11 |
| GO_BP    | defense response to virus                            |        26 |                       84 |             35.17 | 8.5e-37 | 6.5e-34 |
| GO_BP    | response to virus                                    |        28 |                      114 |             27.91 | 9.7e-37 | 6.9e-34 |
| GO_BP    | response to other organism                           |        34 |                      328 |             11.78 | 1.6e-32 | 7e-30   |
| GO_BP    | response to external biotic stimulus                 |        34 |                      328 |             11.78 | 1.6e-32 | 7e-30   |
| GO_BP    | response to biotic stimulus                          |        34 |                      342 |             11.3  | 6.7e-32 | 2.9e-29 |

