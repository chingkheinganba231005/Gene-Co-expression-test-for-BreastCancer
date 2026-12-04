"""Model B Amendment 3: freeze B0 and B1 refitted on all eight development cohorts (A3.1).

Usage:
    python -m coexpr.modelb.freeze
"""
from __future__ import annotations

import hashlib
import json
import subprocess
from datetime import date

import pandas as pd

from coexpr.modelb.develop import ROOT, Cox
from coexpr.modelb.develop2 import CANDS, load, tune

OUT = ROOT / "frozen" / "model_B_v1"


def main() -> None:
    S, X = load()
    OUT.mkdir(parents=True, exist_ok=True)
    commit = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    uni = (ROOT / "data/curation/gene_universe_A.tsv").read_bytes()
    spec = {"created": str(date.today()), "code_commit": commit,
            "universe_sha256": hashlib.sha256(uni).hexdigest(),
            "note": "B1 did not pass the Amendment 2 development rule; frozen for the METABRIC test by Amendment 3.",
            "centring": "features and clinical values centred within cohort x subtype; missing -> 0",
            "gene_sets": "prolif, immune, er, her2amp from coexpr.phase3.features.gene_sets() (frozen Model A v2 sets)",
            "development": S.groupby("loco").agg(patients=("event", "size"), events=("event", "sum")).astype(int)
                             .to_dict(orient="index"),
            "models": {}}
    for name, cols in CANDS.items():
        lam = tune(X[cols], S)
        m = Cox().fit(X[cols], S.time, S.event, S.stratum, lam)
        spec["models"][name] = {"features": cols, "lambda": lam, "coef": m.beta.to_dict()}
        print(name, lam, m.beta.round(4).to_dict(), flush=True)
    (OUT / "B.json").write_text(json.dumps(spec, indent=1))


if __name__ == "__main__":
    main()
