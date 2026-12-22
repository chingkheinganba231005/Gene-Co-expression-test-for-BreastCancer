"""Reference single-patient pipeline for the app (the TypeScript engine must reproduce this).

One patient in, everything the app shows out: gate decision, Model A v2 score, module view, markers.
The quality gate is the frozen v1 gate (docs/A_v1_gate_protocol.md, unchanged); the score is the frozen
Model A v2 (docs/model_card_A_v2.md); the module view shows the three stable network-v2 programmes
(docs/reports/P3_network.md), background only.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.app.gate import coherence, expressed, ranks
from coexpr.app import relapse as mb
from coexpr.drugs.o11 import MarkerLayer
from coexpr.features.extract import representation, singscore
from coexpr.phase2.scorer import PLATFORM_ALIAS, log2_to_counts_like, microarray_features
from coexpr.phase3.scorer import FrozenModelV2, covariates

ROOT = Path(__file__).resolve().parents[3]
FROZEN_V1 = ROOT / "frozen" / "model_A_v1"
FROZEN = ROOT / "frozen" / "model_A_v2"
MODULE_NAMES = {"M1": "Immune cells", "M3": "Cell cycle", "M8": "Interferon response"}
ANTI_HER2 = ("none", "single", "dual", "tdm1")


def regimen(taxane: bool = True, platinum: bool = False, immunotherapy: bool = False,
            anti_her2: str = "single") -> dict:
    return {"taxane": bool(taxane), "platinum": bool(platinum), "immunotherapy": bool(immunotherapy),
            "anti_her2": anti_her2}


class Reference:
    def __init__(self):
        self.v2 = FrozenModelV2.load(FROZEN / "A_v2.json")
        self.gate = json.loads((FROZEN_V1 / "gate.json").read_text())
        self.gate_sets = json.loads((FROZEN_V1 / "C2.json").read_text())["gene_sets"]
        coh_path = ROOT / self.gate["coherence_definition"]
        if coh_path.exists():
            self.cohdef = json.loads(coh_path.read_text())["coherence"]
        else:
            self.cohdef = json.loads((ROOT / "app/public/bundle/coherence.json").read_text())
        self.markers = MarkerLayer.load()
        self.universe = self.v2.universe
        mv = FROZEN / "module_view.json"
        self.modules = json.loads(mv.read_text()) if mv.exists() else None
        bspec = ROOT / "app" / "public" / "bundle" / "model_b.json"
        self.model_b = json.loads(bspec.read_text()) if bspec.exists() else None
        self.sets = {**{k: self.gate_sets[k] for k in self.gate["features"]}, **self.v2.sets,
                     **(self.modules["gene_sets"] if self.modules else {})}

    def features(self, X: pd.DataFrame, input_type: str) -> pd.Series:
        """Single-sample scores of every gene set the app uses (raises if an array covers too few genes)."""
        if input_type == "microarray_log2":
            return microarray_features(X, self.universe, self.sets).iloc[0]
        x = log2_to_counts_like(X) if input_type == "rnaseq_log2" else X
        R, _ = representation(x, self.universe, "counts")
        return pd.Series({k: float(singscore(R, g).iloc[0]) for k, g in self.sets.items()})

    def run(self, expr: pd.Series, input_type: str, subtype: str, platform: str, reg: dict | None = None,
            clin: dict | None = None) -> dict:
        reg = reg or regimen()
        X = expr.to_frame("patient")
        plat = PLATFORM_ALIAS.get(platform, platform)
        out: dict = {"input_type": input_type, "subtype": subtype, "platform": plat}
        try:
            F = self.features(X, input_type)
        except ValueError as e:
            out["withheld"] = "too few genes measured"
            out["detail"] = str(e)
            return out
        # gate (frozen v1)
        R = ranks(X, input_type, self.universe)
        coh = coherence(R, self.cohdef).loc["patient"]
        n_expr = float(expressed(X, input_type, self.universe).iloc[0])
        g = self.gate
        f = F[g["features"]].to_numpy(float)
        c = np.array(g["centres"].get(plat, {}).get(subtype, g["subtype_centres"][subtype]))
        z = f - c
        d2 = float(z @ np.array(g["precision"]) @ z)
        coh_med = float(coh.median())
        coh_thr = g["coherence_threshold"].get(plat, min(g["coherence_threshold"].values()))
        reason = ""
        if input_type != "microarray_log2" and n_expr < g["min_expressed_genes"]:
            reason = "too few genes detected"
        elif d2 > g["ood_threshold"]:
            reason = "unlike the training samples"
        elif coh_med < coh_thr:
            reason = "module structure lost"
        out.update({"features": {k: float(v) for k, v in F.items()}, "coherence": coh.to_dict(),
                    "coherence_median": coh_med, "expressed_genes": n_expr, "ood_d2": d2, "withheld": reason or None})
        # score (computed even when withheld, for transparency in tests; the app hides it)
        cov = covariates(subtype, **reg)
        sc = self.v2.score(F, subtype, plat, cov)
        spec = self.v2.spec
        has = subtype in spec["centres"].get(plat, {})
        out["score"] = {"lp": sc["lp"], "p_resistance": sc["p_resistance"], "p_site_low": sc["p_site_low"],
                        "p_site_high": sc["p_site_high"], "percentile_in_subtype": sc["percentile_in_subtype"],
                        "platform_centre": "platform" if has else "subtype (platform not in training)"}
        cent = spec["centres"][plat][subtype] if has else spec["subtype_centres"][subtype]
        drivers = {}
        for name, w in spec["coef"].items():
            b, _, only = name.partition("|")
            if not only or subtype == only:
                drivers[b] = float(w * (F[b] - cent[b]))
        out["drivers"] = drivers
        out["covariates"] = {k: float(spec["cov_coef"][k] * v) for k, v in cov.items() if v}
        if self.modules:
            mc = self.modules["centres"].get(plat, {}).get(subtype) or self.modules["subtype_centres"][subtype]
            out["modules"] = {k: float((F[k] - mc[k]) / self.modules["sd"][k]) for k in self.modules["gene_sets"]}
        if self.model_b is not None and clin is not None:
            out["relapse"] = mb.score(self.model_b, F.to_dict(), subtype, plat, clin)
        lv = self.markers.levels(X, input_type).loc["patient"]
        mk = self.markers.report(lv, subtype, platform)["markers"]
        out["markers"] = {m: {k: v for k, v in r.items() if k != "drugs"} for m, r in mk.items()}
        return out
