# Outreach pack (updated 2026-12-04)

| File | What it is |
|---|---|
| `emails.md` | Who to contact (verified from their own pages), and four email drafts with a follow-up |
| `Genesis_Project_Summary.pdf` | Two-page summary of results and limits; attach to every email |
| `Collaboration_Proposal.pdf` | Two-page proposal for a HER2+ validation study (population, sample size, assay, data, blinding, ethics, timeline); attach to every email |
| `*.tex`, `common.tex` | LaTeX sources. Rebuild with `pdflatex Genesis_Project_Summary.tex` (run twice); no other tools needed |

The numbers in the PDFs are taken from the reports in `docs/reports/` and the model card
(`docs/model_card_A_v2.md`). The sample-size table comes from a simulation of the declared
primary criterion (residual disease 54%, 500 simulated trials per cell, 300 bootstrap resamples
per trial); it is reproducible with `python -m coexpr.phase3.power_top_fifth` (results in
`data/curation/p3_power_top_fifth.tsv`).
