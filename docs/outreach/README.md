# Outreach

- `Project_summary.pdf`: one-page summary to attach (source `summary.html`; rendered with
  Chromium print to A4).
- Email drafts are below. Fill in the bracketed parts. Send each one separately, adapted to the
  person, not as one email to several people.

## To a clinician (breast surgery or oncology)

Subject: Pre-treatment gene expression test for residual disease after NAC: request for feedback

Dear Professor [surname],

My name is [name], [one line: who you are, e.g. year and programme at HKU]. I have built and validated a model that predicts residual disease after neoadjuvant
chemotherapy from the gene expression of a single pre-treatment breast biopsy. I am writing
because your work on [neoadjuvant trials / biomarker research] is close to where I would like to
take it next.

In short: I trained it on 2,117 patients from 14 public cohorts, with the analysis plan fixed in
advance, and then tested it once on two cohorts I had kept locked (732 patients). The AUROC
within subtypes was 0.64 (0.59 to 0.69), and gene expression added to T stage, nodal status,
grade and age. That is not enough for decisions about one patient, and I have written the
limitations down plainly. The next step I am considering is a single clinical decision,
probably in HER2+ disease, tested on archived pre-treatment biopsies with known pCR.

I would be very grateful for 20 minutes of your time, or a reply, on two questions: is HER2+
the right decision to target, and would a retrospective study on local biopsies be feasible
and worth doing?

A one-page summary is attached. The app runs in the browser with a demo sample:
https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/
Code, protocols and reports: https://github.com/chingkheinganba231005/Gene-Co-expression-test-for-BreastCancer

Thank you for reading.

Best regards,
[name]
[programme / affiliation, phone]

## To a computational biologist

Subject: Breast cancer NAC response model, pre-registered with a locked external test: seeking advice

Dear Professor [surname],

My name is [name], [one line about you]. I have built a single-sample gene expression model
that predicts residual disease after neoadjuvant chemotherapy in breast cancer, and I would
value your view on the methods and on where to take it.

The approach: 2,849 patients from 16 public GEO cohorts on 5 platforms; features from
within-sample ranks, so a patient is scored on their own sample without batch correction;
leave-one-cohort-out development with the hypotheses and model-choice rules committed before
results; and two cohorts kept locked until one final test. Locked AUROC within subtypes was
0.64 (0.59 to 0.69, permutation p = 0.0005). My main hypothesis, that consensus co-expression
modules add to proliferation and immune signatures, was not supported in three tests, and I
have reported that as a negative result.

Next I want to rebuild the module network for stability, fix one assay, and look for a
clinical partner for validation on local biopsies. I would be grateful for a short meeting,
or for your comments on whether the design holds up and what you would do next.

One-page summary attached. App (scores in the browser, demo built in):
https://chingkheinganba231005.github.io/Gene-Co-expression-test-for-BreastCancer/
Code and reports: https://github.com/chingkheinganba231005/Gene-Co-expression-test-for-BreastCancer

Best regards,
[name]
[programme / affiliation]
