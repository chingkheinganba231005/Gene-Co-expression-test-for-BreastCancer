# Cell-line module–drug associations

Protocol: `docs/CL_protocol.md` (committed before download). Research context only; nothing here changes the frozen score or recommends a treatment.

## Data

Expression file: `rnaseq_tpm_20220624.csv` (Cell Model Passports). Gene-set coverage: prolif 11/11, immune 18/18, er 10/10, her2amp 5/5, net_M1 25/25, net_M3 25/25, net_M8 25/25.

|                          |    n |
|:-------------------------|-----:|
| lines with RNA-seq       |   61 |
| Sanger source            |   11 |
| GDSC2 lines              |   51 |
| GDSC2 drugs (≥ 15 lines) |  276 |
| PRISM lines              |   22 |
| PRISM drugs (≥ 15 lines) | 1389 |

Highest-scoring lines (sanity check): her2amp — HCC1954, EFM-192A, UACC-893, HCC1419, ZR-75-30, UACC-812; er — HCC1500, MDA-MB-330, HCC1428, ZR-75-30, BT-483, ZR-75-1.

Correlation between scores across lines (Spearman):

|         |   prolif |   immune |    er |   her2amp |   net_M1 |   net_M3 |   net_M8 |
|:--------|---------:|---------:|------:|----------:|---------:|---------:|---------:|
| prolif  |     1    |     0.4  | -0.55 |     -0.36 |     0.31 |     0.92 |     0.31 |
| immune  |     0.4  |     1    | -0.59 |     -0.41 |     0.74 |     0.28 |     0.65 |
| er      |    -0.55 |    -0.59 |  1    |      0.54 |    -0.47 |    -0.45 |    -0.28 |
| her2amp |    -0.36 |    -0.41 |  0.54 |      1    |    -0.39 |    -0.24 |    -0.21 |
| net_M1  |     0.31 |     0.74 | -0.47 |     -0.39 |     1    |     0.17 |     0.59 |
| net_M3  |     0.92 |     0.28 | -0.45 |     -0.24 |     0.17 |     1    |     0.24 |
| net_M8  |     0.31 |     0.65 | -0.28 |     -0.21 |     0.59 |     0.24 |     1    |

## Primary hypotheses (GDSC2, Holm across H1–H5; replication in PRISM)

ρ = Spearman between score and AUC; negative = higher score, more sensitive.

| hypothesis   | score   | drug        |   GDSC2 lines |   GDSC2 rho |   GDSC2 p (one-sided) |   PRISM lines |   PRISM rho |   PRISM p (one-sided) |   GDSC2 p Holm | passes   | replicates (PRISM)   |
|:-------------|:--------|:------------|--------------:|------------:|----------------------:|--------------:|------------:|----------------------:|---------------:|:---------|:---------------------|
| H1           | her2amp | lapatinib   |            50 |     -0.571  |              7.48e-06 |            21 |      -0.295 |                0.0973 |       3.74e-05 | True     | no                   |
| H2           | er      | palbociclib |            51 |     -0.176  |              0.109    |            21 |       0.25  |                0.862  |       0.218    | False    | no                   |
| H3           | prolif  | paclitaxel  |            50 |     -0.243  |              0.0446   |            22 |      -0.315 |                0.077  |       0.134    | False    | no                   |
| H4           | prolif  | docetaxel   |            51 |     -0.281  |              0.023    |            22 |      -0.249 |                0.132  |       0.0921   | False    | no                   |
| H5           | prolif  | epirubicin  |            50 |     -0.0552 |              0.352    |            11 |     nan     |              nan      |       0.352    | False    | not tested           |

Sensitivity (app RNA-seq path, double length normalisation):

| hypothesis   | score   | drug        |   GDSC2 rho |   GDSC2 p Holm |   PRISM rho |
|:-------------|:--------|:------------|------------:|---------------:|------------:|
| H1           | her2amp | lapatinib   |    -0.564   |       5.01e-05 |     -0.355  |
| H2           | er      | palbociclib |    -0.184   |       0.313    |      0.225  |
| H3           | prolif  | paclitaxel  |    -0.178   |       0.313    |     -0.074  |
| H4           | prolif  | docetaxel   |    -0.201   |       0.313    |      0.0119 |
| H5           | prolif  | epirubicin  |    -0.00197 |       0.495    |    nan      |

## Exploratory screen

GDSC2: 276 drugs, PRISM: 1389 drugs with ≥ 15 breast lines. Leads = q < 0.10 in one dataset and same direction with p < 0.05 in the other.

| score   | drug       | direction                     |   lines GDSC2 |   rho GDSC2 |   q GDSC2 |   lines PRISM |   rho PRISM |   q PRISM |
|:--------|:-----------|:------------------------------|--------------:|------------:|----------:|--------------:|------------:|----------:|
| er      | mk-1775    | higher score → more resistant |            50 |       0.661 |  2.38e-05 |            22 |       0.677 |     0.107 |
| er      | azd7762    | higher score → more resistant |            51 |       0.656 |  2.38e-05 |            21 |       0.575 |     0.239 |
| er      | ve-822     | higher score → more resistant |            45 |       0.56  |  0.00434  |            22 |       0.644 |     0.161 |
| er      | foretinib  | higher score → more resistant |            49 |       0.403 |  0.0419   |            22 |       0.551 |     0.239 |
| er      | bi-2536    | higher score → more resistant |            44 |       0.418 |  0.0471   |            22 |       0.677 |     0.107 |
| er      | dasatinib  | higher score → more resistant |            50 |       0.369 |  0.0613   |            21 |       0.53  |     0.268 |
| her2amp | tozasertib | higher score → more resistant |            48 |       0.509 |  0.0106   |            21 |       0.444 |     0.34  |
| her2amp | alpelisib  | higher score → more sensitive |            50 |      -0.498 |  0.0106   |            22 |      -0.584 |     0.18  |
| her2amp | afatinib   | higher score → more sensitive |            49 |      -0.456 |  0.0344   |            21 |      -0.597 |     0.18  |
| her2amp | ibrutinib  | higher score → more sensitive |            42 |      -0.49  |  0.0344   |            21 |      -0.577 |     0.203 |
| her2amp | mk-1775    | higher score → more resistant |            50 |       0.442 |  0.0363   |            22 |       0.571 |     0.2   |
| her2amp | azd7762    | higher score → more resistant |            51 |       0.414 |  0.0417   |            21 |       0.438 |     0.347 |
| net_M1  | trametinib | higher score → more sensitive |            50 |      -0.584 |  0.00119  |            22 |      -0.447 |     0.687 |
| net_M1  | uprosertib | higher score → more resistant |            49 |       0.419 |  0.0838   |            22 |       0.512 |     0.616 |
| prolif  | ve-822     | higher score → more sensitive |            45 |      -0.654 |  0.000311 |            22 |      -0.474 |     0.55  |
| prolif  | mk-1775    | higher score → more sensitive |            50 |      -0.541 |  0.00465  |            22 |      -0.578 |     0.418 |

Number of drugs with q < 0.10, by score:

| score   |   GDSC2 |   PRISM |
|:--------|--------:|--------:|
| er      |      49 |       2 |
| her2amp |      29 |       6 |
| immune  |       0 |       2 |
| net_M1  |       9 |       5 |
| net_M3  |       5 |       0 |
| net_M8  |       4 |       1 |
| prolif  |       8 |       0 |

## Reading

- **The scores read the intended biology in cell lines.** The highest her2amp lines are the known HER2-amplified lines and the highest er lines are the known ER+ luminal lines.
- **Primary hypotheses:** H1 passed in GDSC2 after Holm correction; none also replicated in PRISM. HER2 amplicon → lapatinib is the strongest (ρ ≈ −0.57 in 50 lines); PRISM has only about 21 breast lines with RNA-seq, and its estimate points the same way without reaching p < 0.05. Taxane sensitivity follows proliferation weakly (ρ ≈ −0.25, not significant after correction); palbociclib and epirubicin do not follow the expected scores.
- **Exploratory leads** are mainly one pattern: lines with low ER and high proliferation (basal-like) are more sensitive to DNA-damage-checkpoint inhibitors (WEE1: MK-1775; CHK1: AZD7762; ATR: VE-822; PLK1: BI-2536), and HER2-amplified lines to pan-HER (afatinib) and PI3Kα (alpelisib) inhibitors. These are known cell-line patterns; here they are leads, not evidence.
- **Immune scores** (immune, net_M1, net_M8) have no immune cells to measure in cell lines; their few associations reflect tumour-cell expression of the same genes and are not interpreted.
- **Use in the app (rule declared in the protocol):** only hypotheses that pass and replicate are cited. None qualifies, so the app's text is unchanged.
