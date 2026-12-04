"""Power of the declared primary criterion for a HER2+ validation cohort (docs/outreach/Collaboration_Proposal.pdf).

Criterion: residual-disease rate in the top fifth of scores minus the cohort rate has a bootstrap 95% CI above 0.
Simulation: binormal scores with a given AUROC, residual disease rate 54% (development average in
anti-HER2-treated HER2+ patients), 500 simulated trials per cell, 300 bootstrap resamples per trial.

Usage:
    python -m coexpr.phase3.power_top_fifth
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import norm

from coexpr.phase3.cohorts import CUR


def power(n: int, auc: float, rng, rd: float = 0.54, n_sim: int = 500, n_boot: int = 300) -> tuple[float, float]:
    d = np.sqrt(2) * norm.ppf(auc)
    hit, gain = 0, []
    for _ in range(n_sim):
        y = rng.random(n) < rd
        s = rng.normal(0, 1, n) + d * y
        top = s >= np.quantile(s, 0.8)
        gain.append(y[top].mean() - y.mean())
        idx = rng.integers(0, n, (n_boot, n))
        yb, sb = y[idx], s[idx]
        tb = sb >= np.quantile(sb, 0.8, axis=1)[:, None]
        hit += np.quantile((yb * tb).sum(1) / tb.sum(1) - yb.mean(1), 0.025) > 0
    return hit / n_sim, float(np.mean(gain))


def main() -> None:
    rng = np.random.default_rng(2026)
    rows = [{"auroc": a, "n": n, **dict(zip(["power", "mean_top_fifth_gain"], power(n, a, rng)))}
            for a in (0.60, 0.62, 0.64, 0.667) for n in (150, 250, 400, 600)]
    T = pd.DataFrame(rows)
    T.to_csv(CUR / "p3_power_top_fifth.tsv", sep="\t", index=False)
    print(T.pivot(index="n", columns="auroc", values="power").round(2).to_string())


if __name__ == "__main__":
    main()
