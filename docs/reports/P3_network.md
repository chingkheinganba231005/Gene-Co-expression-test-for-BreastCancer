# P3.5 — network v2

Protocol: `docs/P3_model_protocol.md` (network v2). No outcome was used.

- Sets: 20 cohorts (GSE123845,GSE163882,GSE164458,GSE16446,GSE192341,GSE194040,GSE20194,GSE20271,GSE22093,GSE231629,GSE240671,GSE243375,GSE25066,GSE32646,GSE34138,GSE41998,GSE42822,GSE4779,GSE50948,GSE66305).
- Genes: 5,000; modules: 8; unassigned (grey): 2,847.
- Soft-threshold powers: 4,5,4,6,4,4,4,2,4,5,6,3,3,5,5,3,2,7,2,7.
- Stability: 20 resamples (cohorts with replacement, then patients within each drawn cohort); a module is kept if its median best-match Jaccard ≥ 0.5.
- **Kept: 3 of 8 modules.**

| module   |   genes |   hubs |   median Jaccard |   q25 | kept   | label                             | top hubs                                                        |
|:---------|--------:|-------:|-----------------:|------:|:-------|:----------------------------------|:----------------------------------------------------------------|
| M1       |     543 |     25 |             0.8  |  0.72 | yes    | allograft rejection               | CD48, ARHGAP25, IL10RA, CD53, SLA, HCLS1, PLEK, SASH3           |
| M2       |     456 |     25 |             0.48 |  0.42 | no     | epithelial mesenchymal transition | FBN1, ANGPTL2, ADGRA2, ECM2, PDGFRB, CAVIN1, GLT8D2, DCN        |
| M3       |     407 |     25 |             0.63 |  0.57 | yes    | e2f targets                       | NCAPG, CEP55, DLGAP5, ASPM, CDK1, CCNA2, NEK2, TTK              |
| M4       |     255 |     15 |             0.31 |  0.04 | no     | myc targets v2                    | FARSA, GPS1, EXOSC4, SLC52A2, MLST8, SLC25A10, RECQL4, NR2F6    |
| M5       |     232 |     12 |             0.31 |  0.13 | no     | fatty acid metabolism             | TMEM106B, DMXL1, ANKRA2, DYNC2LI1, CETN3, ZFYVE16, SCAMP1, POLI |
| M6       |     143 |     14 |             0.17 |  0.06 | no     | g2m checkpoint                    | POLQ, TROAP, CENPA, RAD54L, AUNIP, E2F1, BLM, PKMYT1            |
| M7       |      73 |     14 |             0.16 |  0.11 | no     | epithelial mesenchymal transition | PLAU, SULF1, MMP11, MMP13, CEMIP, GREM1, TNFAIP6, COL11A1       |
| M8       |      44 |     25 |             0.52 |  0.06 | yes    | interferon alpha response         | OAS2, IFI44L, MX1, OAS1, RSAD2, IFIT3, IFIT1, ISG15             |

## Hub scores of the kept modules vs the existing signatures
Spearman correlation across included v2 development patients, after centring within cohort × subtype. A module that is mostly a copy of proliferation or immune cannot add much.

|    |   prolif |   immune |    er |   her2amp |
|:---|---------:|---------:|------:|----------:|
| M1 |    -0.06 |     0.86 | -0.19 |     -0.21 |
| M3 |     0.94 |     0.04 | -0.28 |     -0.1  |
| M8 |     0.18 |     0.51 | -0.08 |     -0.13 |


## Reading

- **Kept (3):** M1 immune / allograft rejection (leukocyte genes: CD48, IL10RA, CD53), M3 cell cycle
  (E2F / mitosis: CDK1, CCNA2, ASPM), M8 interferon-α response (OAS1/2, MX1, IFIT1/3, ISG15).
- **Dropped (5):** stroma (M2, just below the cut at 0.48), MYC / RNA metabolism (M4), luminal-like
  fatty-acid / cilium (M5), DNA repair (M6) and the invasive MMP / COL11A1 module (M7). They appear in the
  main network but split, merge or disappear when cohorts and patients are resampled, so they are not
  used as model inputs and are not reported as findings.
- M8 passes on its median, but its lower quartile (0.06) shows it is absent in about a quarter of
  resamples: a small module that is clear when it forms but does not always form.
- M1 and M3 are close copies of the existing immune and proliferation signatures (ρ 0.86 and 0.94 after
  centring). Their stability confirms those two biological axes; it gives them little room to add to
  Model A or Model B. The only distinct candidate input is M8 (interferon), ρ 0.51 with immune.
