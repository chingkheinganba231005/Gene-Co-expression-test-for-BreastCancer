"""Reference single-patient pipeline for the app (the TypeScript engine must reproduce this).

One patient in, everything the app shows out: gate decision, score, module view, markers.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.app.gate import coherence, expressed, ranks
from coexpr.drugs.o11 import MarkerLayer
from coexpr.phase2.scorer import PLATFORM_ALIAS, FrozenModel

ROOT = Path(__file__).resolve().parents[3]
FROZEN = ROOT / "frozen" / "model_A_v1"
MODULE_NAMES = {"M1": "Immune", "M2": "Proliferation", "M3": "KRAS signalling", "M4": "Estrogen response",
                "M5": "Telomere maintenance", "M6": "Stroma / EMT", "M7": "Developmental", "M8": "TGF-β",
                "M9": "Adipogenesis", "M10": "IL6 / JAK–STAT3"}


class Reference:
    def __init__(self):
        self.c1 = FrozenModel.load(FROZEN / "C1.json")
        self.c2 = FrozenModel.load(FROZEN / "C2.json")
        self.gate = json.loads((FROZEN / "gate.json").read_text())
        self.cohdef = json.loads((ROOT / self.gate["coherence_definition"]).read_text())["coherence"]
        self.markers = MarkerLayer.load()
        self.universe = self.c1.universe
        self.module_sd = json.loads((FROZEN / "module_view.json").read_text())["sd"] \
            if (FROZEN / "module_view.json").exists() else None

    def run(self, expr: pd.Series, input_type: str, subtype: str, platform: str,
            no_taxane: bool = False, her2_no_antiher2: bool = False) -> dict:
        X = expr.to_frame("patient")
        plat = PLATFORM_ALIAS.get(platform, platform)
        out: dict = {"input_type": input_type, "subtype": subtype, "platform": plat}
        # G1a: coverage (raises in the scorer)
        try:
            F2 = self.c2.compute_features(X, input_type).loc["patient"]
        except ValueError as e:
            out["withheld"] = "too few genes measured"
            out["detail"] = str(e)
            return out
        R = ranks(X, input_type, self.universe)
        coh = coherence(R, self.cohdef).loc["patient"]
        n_expr = float(expressed(X, input_type, self.universe).iloc[0])
        g = self.gate
        f = F2[g["features"]].to_numpy(float)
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
        out.update({"features": F2.to_dict(), "coherence": coh.to_dict(), "coherence_median": coh_med,
                    "expressed_genes": n_expr, "ood_d2": d2, "withheld": reason or None})
        # score (computed even when withheld, for transparency in tests; the app hides it)
        F1 = F2[self.c1.features].to_frame().T
        sc = self.c1.score(F1, pd.Series([subtype], index=F1.index), platform,
                           no_taxane=pd.Series([float(no_taxane)], index=F1.index),
                           her2_no_antiher2=pd.Series([float(her2_no_antiher2)], index=F1.index)).iloc[0]
        out["score"] = {k: (float(v) if not isinstance(v, str) else v) for k, v in sc.items()}
        cent1 = self.c1.spec["centres"].get(plat, {}).get(subtype, self.c1.spec["subtype_centres"][subtype])
        out["drivers"] = {k: float(self.c1.w[k] * (F2[k] - cent1[k])) for k in self.c1.features}
        if self.module_sd:
            cent2 = self.c2.spec["centres"].get(plat, {}).get(subtype, self.c2.spec["subtype_centres"][subtype])
            out["modules"] = {k: float((F2[k] - cent2[k]) / self.module_sd[k]) for k in self.c2.features}
        lv = self.markers.levels(X, input_type).loc["patient"]
        mk = self.markers.report(lv, subtype, platform)["markers"]
        out["markers"] = {m: {k: v for k, v in r.items() if k != "drugs"} for m, r in mk.items()}
        return out
