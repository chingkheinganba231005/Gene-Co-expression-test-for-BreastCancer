# Manuscript: Model A (residual disease after neoadjuvant chemotherapy)

*Single-sample gene-expression scores for predicting residual disease after neoadjuvant chemotherapy in
breast cancer: a pre-specified multi-cohort evaluation.*

**Target:** *Breast Cancer Research and Treatment* (Springer), original article, standard (no-fee) route,
with a preprint on medRxiv. See [`SUBMISSION.md`](SUBMISSION.md) for the steps.

**Format:**
- Structured abstract (Purpose, Methods, Results, Conclusions; 242 words) and six keywords.
- Introduction, Methods, Results and Discussion, with at most three heading levels.
- Declarations: funding, competing interests, ethics, consent, data, code and author contributions.
- Numbered references in square brackets in Springer style, with DOIs.
- 5 figures and 3 tables. The supplementary tables are Online Resource 1.

| File | What it is |
|---|---|
| `main.pdf` | Journal manuscript (double spaced, line numbers) |
| `supplement.pdf` | Online Resource 1: supplementary tables S1–S4 |
| `preprint.pdf` | medRxiv version: the same text, 1.3 spacing, supplement appended |
| `tripod_checklist.pdf` | TRIPOD+AI reporting checklist, item by item |
| `cover_letter.md` | Cover letter for the journal |
| `SUBMISSION.md` | What to upload where, and what to check first |
| `main.tex`, `supp_tables.tex`, `supplement.tex`, `preprint.tex`, `tripod_checklist.tex` | Sources |
| `references.tex` | Generated bibliography; do not edit by hand |
| `refs.json` | Reference metadata, fetched from PubMed by DOI (`tools/fetch_refs.py`) |
| `figures/` | Fig. 1 (TikZ source and PDF), Figs. 2–5 (vector PDF) and `numbers.txt`, the values they show |
| `tools/style_check.py` | Flags wording that Wikipedia's "Signs of AI writing" lists |
| `literature_check.md`, `outline.md` | Prior work, permitted claims, and the plan behind each section |

## Rebuild

```bash
PYTHONPATH=src python paper/tools/figures.py   # Figs. 2-5, from data/curation result tables
sh paper/build.sh                               # references, Fig. 1, all PDFs, language check
```

Every number in the text comes from `docs/reports/`, `data/curation/` or `figures/numbers.txt`. No model
is refitted.

## Correction made while preparing this version

The locked-test report (`docs/reports/P3_locked_test.md`) puts the skew of the app percentiles down to the
two-colour Agilent platform of GSE130786. The saved predictions (`data/curation/p3_locked_predictions.tsv`)
show the same skew in GSE230881, which is on a development platform: 38 of 110 and 11 of 31 patients at
or below the 20th percentile. The manuscript now reports the numbers for both cohorts and gives the
treatment mix as a possible reason, without blaming the platform. The report itself is left unchanged,
since reports are not edited after the fact.
