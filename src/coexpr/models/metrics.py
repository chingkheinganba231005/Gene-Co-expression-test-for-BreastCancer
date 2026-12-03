"""Shared evaluation helpers (used by the O8 leak check and by O10)."""
from __future__ import annotations

import numpy as np
from sklearn.metrics import roc_auc_score


def stratified_auroc(y, p, strata) -> float:
    """Patient-weighted mean of the AUROC within each stratum that contains both classes."""
    y, p, strata = np.asarray(y), np.asarray(p), np.asarray(strata)
    num = den = 0.0
    for s in np.unique(strata):
        m = strata == s
        if len(np.unique(y[m])) == 2:
            num += m.sum() * roc_auc_score(y[m], p[m])
            den += m.sum()
    return num / den if den else float("nan")
