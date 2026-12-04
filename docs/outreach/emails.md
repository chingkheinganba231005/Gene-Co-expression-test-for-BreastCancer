# Emails to send (fill in the [brackets])

Attach to every email: `Genesis_Project_Summary.pdf` and `Collaboration_Proposal.pdf`.
Send each email separately, from your university address. If you have a supervisor, copy them
or ask them to introduce you: a cold email from a student to a senior professor works much
better with a named supervisor on it.

## Who to send to

Only what I could verify from the pages themselves is listed as a fact. Check each name on the
page before sending.

| Order | Who | What is verified | Email to use |
|---|---|---|---|
| 1 | **Prof. Ava Kwong**, Chief of Division of Breast Surgery, Dept of Surgery, HKU; Daniel C K Yu Professor in Breast Cancer Research | HKU Surgery "Breast Surgery" page lists her, her titles and the email. The division offers neoadjuvant chemotherapy, runs clinical trials, and she founded the Hong Kong Hereditary Breast Cancer Family Registry. | avakwong@hku.hk (published on that page) |
| 2 | **Dr. Roland Leung** and **Dr. Joanne Chiu**, HKU Medical Oncology breast team | The HKU Medical Oncology "Breast cancer" page lists them as principal investigators. Their listed trials are adjuvant and metastatic, so a neoadjuvant HER2+ fit is **not** confirmed. | Individual emails are not on that page. Open their profile pages from it (`/dr-leung`, `/dr-chiu`) or use the HKU staff directory. The only email on the page, medicaloncology@hku.hk, is labelled for referral letters, so do not use it. |
| 3 | **Dr. Janice Tsang**, founding convenor of the Hong Kong Breast Oncology Group (HKBOG), which belongs to the Breast International Group | From a SIOG member profile. I did **not** verify her current institution or email. | Find her current institutional page first. Worth it for a multi-centre route if centre 1 is too small. |
| 4 | **Hong Kong Breast Cancer Registry / Hong Kong Breast Cancer Foundation** | A 2023 Hong Kong Medical Journal paper from this registry covers 13,435 patients, with authors at Kwong Wah and Princess Margaret Hospitals. A registry has clinical and pCR data but **no gene expression**, so it will not supply the cohort. It can tell you which hospitals treat the most neoadjuvant HER2+ patients. | I found no verified email; use the contact form on the foundation's website. |
| 5 | **A laboratory** that can extract RNA from FFPE blocks and run a targeted panel or RNA-seq | I could not confirm an nCounter service at HKU's core facilities. | Ask Prof. Kwong's team (email 1) which lab they use; otherwise write email C to the core facility you find. |
| 6 | A **computational biologist** for advice | I could not verify any names. | Ask Prof. Kwong or your supervisor for an introduction, or find one on the HKU Scholars Hub by searching "breast cancer transcriptome prediction". Then use email D. |

Not now: controlled-access data (EGA, dbGaP). Those applications must be signed by your
institution's research office, and they take months. Raise it with your supervisor only if the
clinical route fails.

## A. To a breast clinician (send first to Prof. Kwong)

**Subject:** 20-minute chat? Validating a gene-expression score in HER2-positive breast cancer (retrospective, no cost)

Dear Professor [surname],

I am [your name], [year and programme] at [institution]. I have built a gene-expression model that estimates, from a single pre-treatment breast biopsy, the chance of residual disease after neoadjuvant chemotherapy. [Tailoring line, see below.]

In short: trained on 4,305 patients from 24 public cohorts and tested once on independent cohorts, it ranks HER2-positive patients treated with anti-HER2 therapy with an AUROC of 0.67 (141 patients, 95% CI 0.57 to 0.76). One thing it did not do: show clearly that the top fifth of scores has more residual disease (64% vs 52%; the interval included zero, with only 28 patients in that group). Public data cannot settle that. A single-assay cohort could.

Would your team be open to discussing a retrospective study on archived pre-treatment HER2+ biopsies with known pCR? We would need about 400 patients (250 at the very least, possibly pooled across centres), the clinical data, and access to a lab that can extract RNA from the blocks. We would do the analysis at no cost, with the model frozen, a written analysis plan fixed in advance, outcomes released only after scoring, and clinical co-authorship.

Two PDFs are attached: a two-page summary and a two-page proposal. The summary states the limits plainly, including the criterion that was not met. Even a short reply saying whether this is feasible, or whom I should ask, would help me a great deal.

Best regards,
[your name]
[programme, institution, phone]

**Tailoring line.** Pick one:
- To Prof. Kwong: "I am writing to you first because your division provides neoadjuvant chemotherapy and runs clinical trials in breast cancer."
- To an oncologist (Dr. Leung, Dr. Chiu, Dr. Tsang): "I would value your view, as an oncologist, on whether flagging the top fifth of scores in HER2+ disease would be useful to you at all, and, if so, on a retrospective check with your patients."

## B. Follow-up (once, after 10 days of silence)

**Subject:** Re: 20-minute chat? Validating a gene-expression score in HER2-positive breast cancer

Dear Professor [surname],

I am following up in case my earlier message was missed. The two-page proposal attached to it is the quickest way to see what I am asking. If this is not something your group can take on, a one-line pointer to a colleague who might would be just as useful.

Thank you for your time.
[your name]

## C. To a laboratory or core facility

**Subject:** Enquiry: FFPE RNA extraction and targeted expression profiling for an academic breast cancer study

Dear [Dr./Prof. name or "Core Facility team"],

I am [your name], [programme, institution]. We are planning a retrospective validation study of a gene-expression score on about 400 archived FFPE core biopsies from HER2-positive breast cancer (clinical partner: [name or "to be confirmed"]).

Could you tell me: (1) whether you offer RNA extraction from FFPE blocks and either an nCounter-type targeted panel (about 760 genes) or RNA-seq; (2) minimum RNA input and quality you require; (3) indicative price and turnaround for about 400 samples; and (4) whether you could also run a small repeatability study (the same samples across several runs and operators)?

A two-page summary and a proposal are attached. I am happy to arrange a call.

Best regards,
[your name]

## D. To a computational biologist (advice, not a collaboration request)

**Subject:** Pre-registered breast cancer response model with locked external tests: advice on the next step?

Dear Professor [surname],

I am [your name], [programme, institution]. I have built single-sample gene-expression models for breast cancer: Model A (residual disease after neoadjuvant chemotherapy) and Model B (relapse after surgery). The design is conservative: scores come from within-sample gene ranks so one patient is scored alone, with no batch correction; every analysis was declared in a protocol first; and independent test sets were opened once with the model frozen.

The honest results are mixed. Model A ranks well in new cohorts (AUROC 0.67 in HER2+ patients, 141 patients), but one pre-declared claim, the top-fifth enrichment, was not confirmed. Model B failed its development rule (pooled C-index gain +0.013, 95% CI -0.004 to +0.030) but was then confirmed once on METABRIC (+0.023, 95% CI +0.014 to +0.031). Network modules and more complex features added nothing.

I would be very grateful for 20 minutes, or a few written comments, on whether the design holds up, what I may have missed, and what you would do next. A summary is attached; code and every report are public.

Best regards,
[your name]

## Before you press send

- Read both PDFs once yourself, and be ready to explain every number in them.
- The repository link in the PDFs is public. If you do not want your GitHub username visible to recipients, tell me and I will rebuild the PDFs with a different link before you send.
- Do not send patient data to anyone. Nothing in this pack needs it.
