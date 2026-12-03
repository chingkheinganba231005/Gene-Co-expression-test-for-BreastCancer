"""Frozen preprocessing + model for one training set (importable, so saved fits load anywhere)."""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from xgboost import XGBClassifier

SUBTYPE_DUMMIES = {"sub_HER2+": "HER2+", "sub_HR+/HER2-": "HR+/HER2-"}
SUBTYPE_SCALE = 10.0
XGB_FIXED = dict(objective="binary:logistic", tree_method="hist", learning_rate=0.05, subsample=0.8,
                 colsample_bytree=0.8, min_child_weight=5, reg_lambda=5, random_state=2026, n_jobs=1,  # single thread: tiny data; threads only add overhead
                 verbosity=0)


class Fitted:
    """Frozen preprocessing + model for one training set."""

    def __init__(self, model: str, hp: dict, pairs: list):
        self.model, self.hp, self.pairs = model, hp, pairs

    def fit(self, X: pd.DataFrame, y: np.ndarray) -> "Fitted":
        self.cols = list(X.columns)
        self.mu = X.mean()
        self.sd = X.std(ddof=0).replace(0, 1.0)
        Z = self._z(X)
        if self.model == "enet":
            self.est = LogisticRegression(C=self.hp["C"], l1_ratio=self.hp["l1_ratio"], solver="saga",
                                          max_iter=50000, tol=1e-6)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always", ConvergenceWarning)
                self.est.fit(Z, y)
            self.converged = not any(issubclass(x.category, ConvergenceWarning) for x in w)
        else:
            self.est = XGBClassifier(**XGB_FIXED, **self.hp).fit(Z, y)
            self.converged = True
        return self

    def _z(self, X: pd.DataFrame) -> np.ndarray:
        Z = (X[self.cols] - self.mu) / self.sd
        for c in SUBTYPE_DUMMIES:
            Z[c] = Z[c] * SUBTYPE_SCALE
        return Z.to_numpy()

    def predict(self, X: pd.DataFrame) -> np.ndarray:
        return self.est.predict_proba(self._z(X))[:, 1]

    def contributions(self, X: pd.DataFrame) -> pd.DataFrame:
        Z = self._z(X)
        if self.model == "enet":
            C = Z * self.est.coef_[0]
            base = np.full(len(Z), self.est.intercept_[0])
        else:
            from xgboost import DMatrix
            raw = self.est.get_booster().predict(DMatrix(Z), pred_contribs=True)
            C, base = raw[:, :-1], raw[:, -1]
        out = pd.DataFrame(C, index=X.index, columns=self.cols)
        out["baseline_logit"] = base
        return out
