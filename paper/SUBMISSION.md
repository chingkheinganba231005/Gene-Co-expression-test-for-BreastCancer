# How to submit

Two steps: post the preprint on **medRxiv** first, then submit to **Breast Cancer Research and
Treatment** (Springer). Rebuild the PDFs with `sh paper/build.sh` after any change.

| File | Where it goes |
|---|---|
| `preprint.pdf` | medRxiv: the manuscript, with the supplementary tables at the end |
| `tripod_checklist.pdf` | medRxiv and the journal: reporting checklist (TRIPOD+AI) |
| `main.pdf` | Journal: the manuscript (double spaced, line numbers) |
| `supplement.pdf` | Journal: Online Resource 1 (electronic supplementary material) |
| `figures/fig1_design.pdf`, `fig2_development.pdf` … `fig5_calibration.pdf` | Journal: figure files, if the system asks for them separately |
| `cover_letter.md` | Journal: paste into the cover-letter box after adding the medRxiv DOI |
| `main.tex`, `supp_tables.tex`, `references.tex`, `figures/` | Journal: source files, only if asked at revision |

## Before either submission

1. Read the whole paper once more. You must be able to explain every number and every method.
2. The affiliation line reads "School of Computing and Data Science, The University of Hong Kong". Keep
   "University of Hong Kong" in it (see the fee note below). Your degree programme, BEng (AI and Data
   Science), is in the cover-letter signature; journals do not normally print it on the title page.
3. Ethics. The paper says no approval was needed because all data are public and de-identified. Most
   universities agree, but ask the HKU Human Research Ethics Committee office if you are unsure, and
   change the sentence if they say otherwise.
4. Code archive: done. Release v1.0.0 is archived on Zenodo and the paper cites its version DOI,
   10.5281/zenodo.24815213, which always points to that exact snapshot. The "all versions" DOI,
   10.5281/zenodo.24815212, always points to the newest release. If you change the code later, make a new
   GitHub release (v1.0.1) and cite its DOI in the revised paper.
5. If a teacher or supervisor reads the paper and helps, add them to the Acknowledgements, or as a
   co-author if they contribute substantially and agree.

## 1. medRxiv (free)

1. Go to <https://www.medrxiv.org/submit-a-manuscript> and create an account (you can sign in with
   ORCID).
2. Upload `preprint.pdf` as the manuscript. Subject area: **Oncology**.
3. Upload `tripod_checklist.pdf` when the form asks for a reporting checklist.
4. Fill in the declarations in the form so they match the paper:
   - competing interests: none (the form asks about the past 36 months);
   - funding: none;
   - ethics: publicly available, de-identified data, no approval required;
   - clinical trial: not a trial;
   - data availability: GEO accessions in Table 1, curated data in the repository.
5. Choose a licence. CC BY 4.0 is the most open. Check that the licence you pick fits Springer's preprint
   policy (Springer journals generally allow preprints posted before submission).
6. medRxiv screens every submission, usually within a few days, and may decline without giving reasons.
   Once posted, the preprint gets a DOI (10.1101/…). Put that DOI in the cover letter.

## 2. Breast Cancer Research and Treatment (no fee on the standard route)

1. Read the official guidelines in your own browser:
   <https://link.springer.com/journal/10549/submission-guidelines>. I could not open that page from
   here (it needs a login), so the format follows the parts I could confirm: structured abstract of
   150–250 words (Purpose, Methods, Results, Conclusions), keywords, no more than three heading levels,
   and declarations on funding, competing interests, ethics and consent. Check two things there
   yourself: the word limit for original articles (the main text is about 4,700 words) and the reference
   style.
2. **Fees.** Publishing on the standard subscription route costs nothing. Do **not** tick paid open
   access ("Open Choice") unless it is covered. HKU corresponding authors can publish open access in
   Springer hybrid journals with the fee paid under the JULAC agreement, but HKU Libraries lists it as
   running to 31 December 2026. Before you accept any open-access option, ask HKU Libraries whether it
   has been renewed for 2027 and whether this journal is on the eligible list.
3. Submit through the link on the journal page. Upload `main.pdf`, `supplement.pdf` as Online
   Resource 1, the figure files if requested, and `tripod_checklist.pdf`. Paste the cover letter.
4. Say in the form that a preprint is on medRxiv and give its DOI.
5. If the journal asks for LaTeX source at revision, send `main.tex`, `supp_tables.tex`,
   `references.tex` and the `figures/` folder, or ask me to move the text into Springer Nature's LaTeX
   template.

## Language check

`python paper/tools/style_check.py paper/main.tex` lists any wording or punctuation that Wikipedia's
"Signs of AI writing" page names as typical of machine-generated text: its word lists for 2023–2026,
"not only … but", "rather than" contrasts, em dashes, curly quotes, section summaries and similar. It also
prints sentence-length statistics. The current manuscript has no flagged patterns. The Wikipedia page
itself warns that no single sign proves anything; what matters is that the content is accurate and that
you can stand behind every sentence.
