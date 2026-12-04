#!/bin/sh
# Rebuild every PDF of the paper. Run from anywhere: sh paper/build.sh
set -e
cd "$(dirname "$0")"
python3 tools/make_refs.py
(cd figures && pdflatex -interaction=nonstopmode -halt-on-error fig1_design.tex > /dev/null)
for job in main main supplement supplement preprint preprint tripod_checklist tripod_checklist; do
  pdflatex -interaction=nonstopmode -halt-on-error "$job.tex" > /dev/null
done
python3 tools/style_check.py main.tex
grep -h -E "Warning|Overfull|Underfull" main.log supplement.log preprint.log tripod_checklist.log || echo "LaTeX: no warnings"
