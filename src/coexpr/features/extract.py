"""O7 single-sample feature extractor (docs/O7_feature_protocol.md).

`fit_definition` freezes everything learned from a fold's training samples (hub sets, coherence
references); `transform` maps ONE OR MORE samples to features, each sample independently.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.preprocess.representation import (length_bins, length_normalize, load_lengths,
                                              remove_length_trend, within_sample_ranks)

MIN_HUBS = 10

PROLIFERATION = ["BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1", "RRM2",
                 "TYMS", "UBE2C"]  # PAM50 proliferation index, Nielsen et al. 2010
IMMUNE = ["CCL5", "CD27", "CD274", "CD276", "CD8A", "CMKLR1", "CXCL9", "CXCR6", "HLA-DQA1",
          "HLA-DRB1", "HLA-E", "IDO1", "LAG3", "NKG7", "PDCD1LG2", "PSMB10", "STAT1",
          "TIGIT"]  # T cell-inflamed GEP, Ayers et al. 2017


# ------------------------------------------------------------------ representation
def representation(x: pd.DataFrame, universe: list[str], counts_type: str = "counts") -> tuple[pd.DataFrame, list[str]]:
    """Genes x samples expression -> within-sample ranks (0, 1] on the universe (O4 decision).

    Universe genes absent from `x` are treated as unexpressed (0) and returned as `missing`.
    Each column is processed on its own; nothing is pooled across samples.
    """
    if counts_type == "log2_processed":
        # log2-processed input (BrighTNess) is handled at the freeze (O12), with its own checks
        raise NotImplementedError(f"counts_type {counts_type!r} is not supported before O12")
    missing = [g for g in universe if g not in x.index]
    x = x.reindex(universe).fillna(0.0)
    lengths = load_lengths().reindex(universe)
    z = remove_length_trend(length_normalize(x, lengths), lengths, length_bins(lengths))
    return within_sample_ranks(z), missing


# ------------------------------------------------------------------ definition
@dataclass
class FeatureDefinition:
    fold: str
    universe: list[str]
    hub_sets: dict[str, list[str]]                 # module -> hub genes
    hub_fallback: dict[str, bool]
    coherence: dict[str, dict] = field(default_factory=dict)  # module -> genes, mu, sigma, w
    baselines: dict[str, list[str]] = field(default_factory=dict)

    def save(self, path: Path) -> None:
        path.write_text(json.dumps(asdict(self)))

    @classmethod
    def load(cls, path: Path) -> "FeatureDefinition":
        return cls(**json.loads(path.read_text()))

    @property
    def hub_genes(self) -> list[str]:
        return sorted({g for v in self.hub_sets.values() for g in v})

    def hub_pairs(self) -> list[tuple[str, str]]:
        """Candidate k-TSP pairs: hub genes from different modules."""
        mod_of = {g: m for m, v in self.hub_sets.items() for g in v}
        hg = self.hub_genes
        return [(a, b) for i, a in enumerate(hg) for b in hg[i + 1:] if mod_of[a] != mod_of[b]]


def fit_definition(fold: str, net_result: Path, reps: dict[str, pd.DataFrame], subtype: pd.Series,
                   universe: list[str], baselines: dict[str, list[str]]) -> FeatureDefinition:
    """reps: study -> genes x samples ranks of the fold's included TRAINING samples only."""
    modules = pd.read_csv(net_result / "modules.tsv", sep="\t")
    kme = pd.read_csv(net_result / "kme.tsv", sep="\t")
    hubs = pd.read_csv(net_result / "hubs.tsv", sep="\t")
    mods = sorted(set(modules.module) - {0})
    hub_sets, fallback, coh = {}, {}, {}
    for m in mods:
        h = hubs[hubs.module == m].ensembl_gene_id.tolist()
        fallback[f"M{m}"] = len(h) < MIN_HUBS
        if fallback[f"M{m}"]:
            k = kme[kme.module == m].sort_values("kME_consensus", ascending=False)
            h = k.ensembl_gene_id.head(MIN_HUBS).tolist()
        hub_sets[f"M{m}"] = h

        genes = modules.ensembl_gene_id[modules.module == m].tolist()
        means = pd.concat([reps[s].loc[genes].mean(axis=1) for s in reps], axis=1)
        vars_ = pd.concat([reps[s].loc[genes].var(axis=1) for s in reps], axis=1)
        mu = means.mean(axis=1)
        sigma = np.sqrt(vars_.mean(axis=1))
        blocks = []
        for s, r in reps.items():
            v = r.loc[genes].T
            v = v - v.groupby(subtype.reindex(v.index).to_numpy()).transform("mean")
            blocks.append(v / sigma)
        X = pd.concat(blocks).to_numpy()
        w = np.linalg.svd(X - X.mean(axis=0), full_matrices=False)[2][0]
        hub_mean = X[:, [genes.index(g) for g in h if g in genes]].mean(axis=1)
        if np.corrcoef(X @ w, hub_mean)[0, 1] < 0:
            w = -w
        coh[f"M{m}"] = {"genes": genes, "mu": mu.tolist(), "sigma": sigma.tolist(), "w": w.tolist()}
    return FeatureDefinition(fold=fold, universe=universe, hub_sets=hub_sets, hub_fallback=fallback,
                             coherence=coh, baselines=baselines)


# ------------------------------------------------------------------ transform
def singscore(R: pd.DataFrame, genes: list[str]) -> pd.Series:
    """Unidirectional singscore on within-sample ranks scaled to (0, 1] over N genes."""
    N, n = R.shape[0], len(genes)
    mean_rank = (R.loc[genes] * N).mean(axis=0)
    lo, hi = (n + 1) / 2, (2 * N - n + 1) / 2
    return (mean_rank - lo) / (hi - lo) - 0.5


def transform(defn: FeatureDefinition, R: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """R: genes x samples within-sample ranks on defn.universe. Returns (features, hub ranks)."""
    assert list(R.index) == list(defn.universe), "ranks must be on the frozen universe, same order"
    feats = {}
    for name, genes in defn.baselines.items():
        feats[name] = singscore(R, genes)
    for m, genes in defn.hub_sets.items():
        feats[f"hub_{m}"] = singscore(R, genes)
    for m, c in defn.coherence.items():
        z = (R.loc[c["genes"]].to_numpy() - np.array(c["mu"])[:, None]) / np.array(c["sigma"])[:, None]
        a = np.array(c["w"]) @ z
        feats[f"coh_{m}"] = pd.Series(a ** 2 / (z ** 2).sum(axis=0), index=R.columns)
    F = pd.DataFrame(feats)
    F.index.name = "gsm"
    H = R.loc[defn.hub_genes].T
    H.index.name = "gsm"
    return F, H
