# Manuscript: Model A (residual disease after neoadjuvant chemotherapy)

*Single-sample transcriptomic prediction of residual disease after neoadjuvant chemotherapy in breast
cancer: a pre-registered evaluation across 27 cohorts.*

**Format:** npj Breast Cancer (Nature Portfolio Article): unstructured abstract (149 words), Introduction /
Results / Discussion / Methods, numbered Nature-style references, 5 figures + 3 tables, supplementary tables
at the end.

| File | What it is |
|---|---|
| `main.pdf` | The compiled manuscript |
| `main.tex` | Source |
| `references.tex` | Generated bibliography; do not edit by hand |
| `refs.json` | Reference metadata, fetched from PubMed by DOI (`tools/fetch_refs.py`) |
| `figures/` | Figures 2–5 (vector PDF) and `numbers.txt`, the values they show |
| `literature_check.md` | What prior work exists, and which claims the paper may and may not make |
| `outline.md` | Journal choice, structure and the evidence behind each section |

## Rebuild

```bash
PYTHONPATH=src python paper/tools/figures.py   # figures, from data/curation result tables
cd paper
python tools/make_refs.py                       # bibliography, in order of first citation
pdflatex main && pdflatex main
```

Every number in the text comes from `docs/reports/` or `figures/numbers.txt`. No model is refitted.

## Before you submit (your part)

1. **Read every sentence and rewrite it in your own words where you want to.** You must be able to
   defend each number and each method.
2. **Affiliation.** Add your department or faculty to the affiliation line.
3. **AI statement** (Methods, "Software and use of AI tools"). Check that it describes truthfully how the
   work was done. The journal requires this.
4. **Supervisor.** If a faculty member reads it or contributes, add them as a co-author or in the
   Acknowledgements.
5. **TRIPOD+AI checklist.** Download the official checklist and fill in the page or section for each item;
   journals ask for it with prediction-model papers.
6. **Journal page.** Read the official npj Breast Cancer author guidelines and the article processing charge
   in your own browser (the pages required a login I could not use), and ask HKU Libraries whether an
   open-access agreement or a waiver covers the charge. The no-fee alternative is *Breast Cancer Research
   and Treatment* (structured abstract, Methods before Results).
7. **Code archive.** Make a GitHub release and archive it on Zenodo to get a DOI, then replace the sentence
   in "Code availability".
8. **Preprint.** Post the PDF on medRxiv (or bioRxiv) before or at submission.
