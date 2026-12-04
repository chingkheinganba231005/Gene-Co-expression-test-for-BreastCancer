# Model B blood phase (B5): result

Protocol: `docs/MB_protocol.md` B5 and Amendment 1 (definitions fixed before any blood data was
downloaded).

## B5.1 GEO screen
`python -m coexpr.blood.screen` read only series annotations: 590 breast series with ≥ 20 samples
matched the query (`data/curation/mb_blood_screen.tsv`). Series whose title names blood, serum,
plasma, PBMC or circulating RNA and that record an outcome-like field:

| series | n | what it is | usable for a blood model? |
|---|---|---|---|
| GSE201085 | 58 | PBMC RNA-seq; NAC response (pCR 10, RD 24, no NAC 24) | the only mRNA series with NAC response (see B5.2) |
| GSE49035 | 42 | circulating miRNA, locally advanced; relapse Y 11 / N 31 | miRNA only, 11 events |
| GSE118782 | 40 | plasma small RNA; DFS (10 events) | small RNA, 10 events |
| GSE122426 | 30 | serum miRNA; response to trastuzumab/pertuzumab/taxane (metastatic) | metastatic, miRNA |
| GSE241785 | 24 | plasma vesicle miRNA; relapse 4 | too small |
| GSE16443 | 130 | blood cells, cancer vs healthy | detection, no outcome |

**Conclusion:** there is no public blood transcriptome cohort with enough patients and an outcome
to build or validate a blood model. Paired tumour + blood cohorts with outcomes do not exist
publicly.

### B5.1b ArrayExpress / BioStudies (extension)
`python -m coexpr.blood.screen_ae` searched ArrayExpress with 12 queries (breast cancer with blood,
PBMC, whole blood, plasma, serum, circulating RNA, vesicles, platelets, leukocytes, neoadjuvant):
1,573 unique studies (`data/curation/mb_blood_screen_arrayexpress.tsv`). Most are GEO mirrors
(E-GEOD-*, already covered above). Native ArrayExpress studies naming breast cancer and a blood
compartment: 9, none usable:

| study | what it is | why not |
|---|---|---|
| E-MEXP-136, E-MEXP-476 | circulating tumour / endothelial cells, breast and other cancers | tiny, mostly metastatic, no outcome |
| E-MTAB-6652 | serum miRNA, patients vs healthy | detection, miRNA, no outcome |
| E-MTAB-12014 | plasma vesicle RNA at diagnosis and after surgery | no treatment-response or relapse label |
| E-MTAB-10555 | circulating miRNA and distant recurrence, ER+ | miRNA, not a transcriptome |
| E-MTAB-12362, E-MTAB-9750, E-MTAB-15809, E-MTAB-7905 | cell lines, mouse or cattle | not patients |

Controlled-access archives (EGA, dbGaP) may hold trial blood data, but access needs an
institutional data-access application, so they are left for a clinical/academic partner.

**Conclusion unchanged:** no public pre-treatment blood cohort with outcomes exists.

## B5.2 GSE201085: the pre-declared test cannot be run
The amendment requires **pre-treatment** blood. The metadata (`GSE201085_metadata_4571MA.csv`)
give the dates of treatment start, end, surgery and blood collection. For all 32 NAC patients with
dates, blood was collected **at surgery, after neoadjuvant chemotherapy** (43–777 days after the
start; median about 30 days after the last dose). No sample is pre-treatment.

As declared, **no substitute test is run**. A post-treatment PBMC sample cannot answer "should
this patient's treatment change?", and testing it after seeing this would be a new, undeclared
analysis.

*Note, not a test:* the metadata also contain a pre-treatment blood count (absolute monocytes,
`PreMonAbs`). This is the variable the original study reported. It is a routine full blood count,
not transcriptome data, so it is outside this protocol. It is a reason to ask any clinical partner
for pre-treatment blood counts.

## B5.3 What a blood study needs (design for a clinical partner, P3.6)
- Prospective or biobank cohort: pre-treatment core biopsy **and** pre-treatment blood (PAXgene
  whole blood or PBMC) from the same patients, plus routine blood counts; neoadjuvant treatment;
  pCR / RCB, then relapse follow-up.
- Size: about 300 patients gives about 75–100 residual-disease events in HER2+ or TNBC. That is enough
  to test whether a blood score adds to the tumour score (late fusion) with a pre-declared
  ΔAUROC.
- Blood features fixed in advance: Model A immune score applied to blood, the monocyte set
  above, neutrophil-to-lymphocyte ratio and absolute monocyte count from the blood count.
- Analysis as Model A: frozen tumour model, blood score added, one locked test.
