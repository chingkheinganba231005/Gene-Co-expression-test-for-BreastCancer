# Gene Co-expression Test for Cancer

An AI pipeline that builds **gene co-expression networks** from public cancer
transcriptomes (TCGA via the GDC API), finds **gene modules linked to cancer**,
and uses those modules as biomarker features in machine-learning models. A web
app will let users upload an expression profile and see module scores and model
predictions with explanations.

> ⚠️ **Research use only.** This project is not a medical device and must not be
> used to diagnose, screen for or treat any person.

See [ROADMAP.md](ROADMAP.md) for the plan.

## Layout
```
src/coexpr/      Python package (download, preprocess, network, modules, models)
notebooks/       Exploratory analysis and reports
app/             Web app (FastAPI backend + UI)
data/raw/        Downloaded data (git-ignored)
data/processed/  Processed matrices (git-ignored)
tests/           Unit tests
```

## Setup
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```
