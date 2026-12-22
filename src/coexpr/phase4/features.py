"""Phase 4 single-sample second-order gene co-expression & unified clinical panel extractor.

Computes:
  1. Legacy whole-transcriptome v2 features (`prolif, immune, her2amp, er`) for exact baseline parity.
  2. Platform-invariant within-panel relative ranks over the locked 124-gene Clinical Assay Panel
     (`CoExpr-Panel`), anchored to 11 endogenous housekeeping genes.
  3. Nine 1st-order biological circuit scores (`m_*`).
  4. Second-order single-sample co-expression features:
       - Antagonistic pathway differences & synergistic co-activation products (`cx_*`)
       - Intra-circuit transcriptional coherence, TF->target coupling & amplicon tightness (`coh_*`)
  5. Panel gene-rank matrix (`panel_ranks.parquet`) for strictly in-fold meta-analytic differential
     co-expression gene-pair selection (`DiffCoExpr`).

Every feature for patient j depends ONLY on patient j's own biopsy and frozen gene definitions.

Usage:
    python -m coexpr.phase4.features
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from coexpr.phase3.cohorts import CUR, EXPR, OUT as P3_OUT, ROOT, universe
from coexpr.phase3.features import compute as compute_v2, gene_sets as gene_sets_v2
from coexpr.preprocess.representation import load_lengths

OUT = ROOT / "data" / "processed" / "phase4"

PANEL_MODULES_SYM: dict[str, list[str]] = {
    "prolif": [
        "BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1",
        "RRM2", "TYMS", "UBE2C", "TOP2A", "AURKA", "CDK1", "TTK", "CCNA2",
        "MELK", "EXO1", "ANLN", "KIF2C", "CENPF", "MYBL2",
    ],
    "immune_eff": [
        "CD8A", "CXCL9", "CXCL10", "CXCL13", "CCL5", "GZMB", "GZMA", "PRF1",
        "STAT1", "IDO1", "CD27", "LAG3", "PDCD1LG2", "CD274", "CD276", "PTPRC",
        "LCK", "ICOS",
    ],
    "ifn": [
        "IFI27", "IFI35", "IFI44", "IFIT1", "IFITM3", "IRF9", "ISG15", "TAP1",
        "HLA-A", "HLA-B", "HLA-C",
    ],
    "er_lum": [
        "ESR1", "PGR", "GATA3", "FOXA1", "XBP1", "NAT1", "SLC39A6", "MAPT",
        "SCUBE2", "BCL2", "MLPH", "CXXC5", "BAG1", "GPR160", "TMEM45B",
    ],
    "her2amp": [
        "ERBB2", "GRB7", "ERBB3",
    ],
    "stroma_emt": [
        "FAP", "FN1", "DCN", "PDGFRB", "PDGFRA", "MMP11", "MMP2", "TGFB1",
        "TGFB2", "TGFBR2", "LOXL2", "SERPINE2", "VIM", "CAV1", "ITGA5",
    ],
    "lar_apocrine": [
        "AR", "PIP", "FASN", "FGFR4", "AREG", "KRT7", "KRT18", "KRT19", "ALDH1A1",
    ],
    "survival_ddr": [
        "BCL2", "MCL1", "IGF1R", "IRS1", "MYC", "BRCA1", "RAD51", "CCND1",
        "MDM2", "PIK3CA", "AKT1", "PTEN",
    ],
    "basal_stem": [
        "KRT5", "KRT14", "KRT17", "EGFR", "FOXC1", "SFRP1", "TACSTD2", "KIT", "CD44",
    ],
}

HOUSEKEEPING_SYM: list[str] = [
    "ACTB", "RPLP0", "PPIA", "GUSB", "TFRC", "CLTC", "UBC", "GAPDH", "TUBB", "VPS33B", "PIP4P1",
]

# Sub-circuits for single-sample intra-module transcriptional coherence & rewiring
SUBCIRCUITS_SYM: dict[str, list[str]] = {
    "er_tf": ["ESR1", "FOXA1", "GATA3", "XBP1"],
    "er_target": ["PGR", "BCL2", "SCUBE2", "NAT1", "SLC39A6", "MAPT"],
    "imm_chem": ["CXCL9", "CXCL10", "CXCL13", "CCL5"],
    "imm_cyto": ["CD8A", "GZMB", "GZMA", "PRF1"],
    "imm_chk": ["CD274", "PDCD1LG2", "IDO1", "LAG3"],
    "her2_17q": ["ERBB2", "GRB7"],
    "her2_partner": ["ERBB3"],
}

FIRST_ORDER_COLS = [
    "m_prolif", "m_immune", "m_ifn", "m_er", "m_her2",
    "m_stroma", "m_lar", "m_surv", "m_basal",
]

SECOND_ORDER_COEXPR_COLS = [
    "cx_imm_stroma_diff",
    "cx_imm_stroma_prod",
    "cx_prolif_surv_diff",
    "cx_prolif_surv_prod",
    "cx_her2_er_diff",
    "cx_her2_er_prod",
    "cx_er_prolif_diff",
    "cx_tnbc_axis",
    "cx_ifn_imm_diff",
    "cx_her2_imm_sum",
    "coh_er_tf_target_gap",
    "coh_er_tf_target_prod",
    "coh_er_tightness",
    "coh_her2_tightness",
    "coh_erbb2_erbb3_prod",
    "coh_imm_coupled",
    "coh_imm_chk_bal",
    "coh_prolif_tightness",
]


def build_panel_spec() -> dict:
    u = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t")
    s2e = dict(zip(u.symbol, u.ensembl_gene_id))
    lengths = load_lengths()

    modules_ens = {m: [s2e[g] for g in gs] for m, gs in PANEL_MODULES_SYM.items()}
    hk_ens = [s2e[g] for g in HOUSEKEEPING_SYM]
    sub_ens = {m: [s2e[g] for g in gs] for m, gs in SUBCIRCUITS_SYM.items()}

    seen = set()
    panel_genes: list[str] = []
    panel_symbols: list[str] = []
    for gs in list(modules_ens.values()) + [hk_ens]:
        for sym_list, ens_list in [([], gs)]:
            for e in ens_list:
                if e not in seen:
                    seen.add(e)
                    panel_genes.append(e)
    e2s = dict(zip(u.ensembl_gene_id, u.symbol))
    panel_symbols = [e2s[e] for e in panel_genes]
    endo_genes = [e for e in panel_genes if e not in set(hk_ens)]
    return {
        "panel_genes": panel_genes,
        "panel_symbols": panel_symbols,
        "endogenous_genes": endo_genes,
        "housekeeping": hk_ens,
        "modules": modules_ens,
        "subcircuits": sub_ens,
        "lengths": {e: float(lengths.loc[e]) for e in panel_genes},
    }


def panel_relative_ranks(expr: pd.DataFrame, input_type: str, spec: dict, min_panel_frac: float = 0.55) -> pd.DataFrame:
    """Single-sample centered uniform ranks in [-0.5, +0.5] across measured panel genes.

    input_type:
      - 'rnaseq_counts': raw linear counts -> divided by union-exon gene length before within-panel ranking
      - 'rnaseq_cpm_log2': log2(CPM + 1) store -> converted via (2^x - 1) / length before within-panel ranking
      - 'rnaseq_log2' | 'microarray_log2' | 'nanostring_log2': ranked directly on log2 / abundance scale
    """
    pgenes = spec["panel_genes"]
    X = expr.reindex(pgenes).astype(float)
    if input_type == "rnaseq_counts":
        L = pd.Series(spec["lengths"]).reindex(pgenes)
        X = X.fillna(0.0).div(L, axis=0)
    elif input_type == "rnaseq_cpm_log2":
        L = pd.Series(spec["lengths"]).reindex(pgenes)
        X = (np.exp2(X.fillna(0.0)) - 1.0).clip(lower=0.0).div(L, axis=0)

    n_meas = X.notna().sum(axis=0)
    min_req = int(np.ceil(min_panel_frac * len(pgenes)))
    if (n_meas < min_req).any():
        bad = n_meas[n_meas < min_req]
        raise ValueError(f"Panel coverage below {min_req}/{len(pgenes)} genes (min={int(bad.min())})")

    raw_rank = X.rank(axis=0, method="average", na_option="keep")
    denom = (n_meas - 1.0).clip(lower=1.0)
    R = (raw_rank.sub((n_meas + 1.0) / 2.0, axis=1)).div(denom, axis=1)
    return R


def extract_panel_features(expr: pd.DataFrame, input_type: str, spec: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Extract 1st-order module scores, 2nd-order co-expression features, and panel gene ranks.

    Returns:
      features_df: samples x (FIRST_ORDER_COLS + SECOND_ORDER_COEXPR_COLS)
      ranks_df:    samples x panel_genes (housekeeping-anchored relative ranks)
    """
    R = panel_relative_ranks(expr, input_type, spec)
    hk = R.reindex(spec["housekeeping"]).mean(axis=0).fillna(0.0)
    # Anchor-centered ranks remove subtle missing-gene offset on older microarrays while keeping
    # all pairwise differences (Ra - Rb) invariant
    Ra = R.sub(hk, axis=1)

    def mod_mean(genes: list[str], min_cov: float = 0.4) -> pd.Series:
        sub = Ra.reindex(genes)
        ok = sub.notna().sum(axis=0)
        if (ok < max(1, int(np.ceil(min_cov * len(genes))))).any():
            raise ValueError(f"Module coverage < {min_cov} for gene set of size {len(genes)}")
        return sub.mean(axis=0)

    def mod_std(genes: list[str]) -> pd.Series:
        return Ra.reindex(genes).std(axis=0, ddof=0).fillna(0.25)

    mods = spec["modules"]
    subs = spec["subcircuits"]

    m_prolif = mod_mean(mods["prolif"])
    m_immune = mod_mean(mods["immune_eff"])
    m_ifn = mod_mean(mods["ifn"])
    m_er = mod_mean(mods["er_lum"])
    m_her2 = mod_mean(mods["her2amp"])
    m_stroma = mod_mean(mods["stroma_emt"])
    m_lar = mod_mean(mods["lar_apocrine"])
    m_surv = mod_mean(mods["survival_ddr"])
    m_basal = mod_mean(mods["basal_stem"])

    er_tf = mod_mean(subs["er_tf"], min_cov=0.25)
    er_tgt = mod_mean(subs["er_target"], min_cov=0.25)
    imm_chem = mod_mean(subs["imm_chem"], min_cov=0.25)
    imm_cyto = mod_mean(subs["imm_cyto"], min_cov=0.25)
    imm_chk = mod_mean(subs["imm_chk"], min_cov=0.25)

    erbb2_id, grb7_id = subs["her2_17q"][0], subs["her2_17q"][1]
    erbb3_id = subs["her2_partner"][0]
    r_erbb2 = Ra.loc[erbb2_id].fillna(m_her2)
    r_grb7 = Ra.loc[grb7_id].fillna(m_her2)
    r_erbb3 = Ra.loc[erbb3_id].fillna(0.0)

    F = pd.DataFrame({
        # 1st-order functional circuits
        "m_prolif": m_prolif,
        "m_immune": m_immune,
        "m_ifn": m_ifn,
        "m_er": m_er,
        "m_her2": m_her2,
        "m_stroma": m_stroma,
        "m_lar": m_lar,
        "m_surv": m_surv,
        "m_basal": m_basal,
        # 2nd-order pathway antagonism & synergistic co-expression coupling
        "cx_imm_stroma_diff": m_immune - m_stroma,
        "cx_imm_stroma_prod": (m_immune * m_stroma) * 4.0,
        "cx_prolif_surv_diff": m_prolif - m_surv,
        "cx_prolif_surv_prod": (m_prolif * m_surv) * 4.0,
        "cx_her2_er_diff": m_her2 - m_er,
        "cx_her2_er_prod": (m_her2 * m_er) * 4.0,
        "cx_er_prolif_diff": m_er - m_prolif,
        "cx_tnbc_axis": 0.5 * (m_prolif + m_immune) - 0.5 * (m_lar + m_stroma),
        "cx_ifn_imm_diff": m_ifn - m_immune,
        "cx_her2_imm_sum": 0.5 * (m_her2 + m_immune),
        # 2nd-order intra-circuit transcriptional coherence & rewiring
        "coh_er_tf_target_gap": er_tgt - er_tf,
        "coh_er_tf_target_prod": (er_tf * er_tgt) * 4.0,
        "coh_er_tightness": -mod_std(mods["er_lum"]),
        "coh_her2_tightness": -(r_erbb2 - r_grb7).abs(),
        "coh_erbb2_erbb3_prod": (r_erbb2 * r_erbb3) * 4.0,
        "coh_imm_coupled": 0.5 * (imm_chem + imm_cyto) - (imm_chem - imm_cyto).abs(),
        "coh_imm_chk_bal": imm_cyto - imm_chk,
        "coh_prolif_tightness": -mod_std(mods["prolif"]),
    }, index=expr.columns.astype(str))
    F.index.name = "sample"
    Rt = Ra.T.copy()
    Rt.index = Rt.index.astype(str)
    Rt.index.name = "sample"
    return F, Rt


def store_input_type(cohort: str, platform: str) -> str:
    if platform == "RNA-seq":
        # Note: GSE123845 was saved as log2(TPM + 1) in newdata.py; other RNA-seq cohorts as log2(CPM + 1)
        return "rnaseq_log2" if cohort == "GSE123845" else "rnaseq_cpm_log2"
    if platform == "RNA-seq log2":
        return "rnaseq_log2"
    return "microarray_log2"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    P3_OUT.mkdir(parents=True, exist_ok=True)
    S = pd.read_csv(CUR / "p3_samples.tsv", sep="\t", dtype={"sample": str}).set_index("sample")
    uni = universe()
    v2_sets = gene_sets_v2()
    spec = build_panel_spec()
    (OUT / "panel_spec.json").write_text(json.dumps(spec, indent=1))

    v2_list, p4_list, rank_list, cov_rows = [], [], [], []
    for coh in sorted(S.cohort.unique()):
        X = pd.read_parquet(EXPR / f"{coh}.parquet").astype(float)
        plat = S.loc[S.cohort == coh, "platform"].iloc[0]
        # 1. Exact v2 features (if not already present)
        plat_v2 = "RNA-seq" if plat == "RNA-seq log2" else plat
        Fv2, _ = compute_v2(X, plat_v2, v2_sets, uni)
        Fv2.index = Fv2.index.astype(str)
        v2_list.append(Fv2)

        # 2. Phase 4 single-sample co-expression & panel features
        itype = store_input_type(coh, plat)
        Fp4, Rp4 = extract_panel_features(X, itype, spec)
        p4_list.append(Fp4)
        rank_list.append(Rp4)

        n_pres = int(X.reindex(spec["panel_genes"]).notna().any(axis=1).sum())
        cov_rows.append({"cohort": coh, "platform": plat, "input_type": itype,
                         "samples": X.shape[1], "panel_genes_present": f"{n_pres}/{len(spec['panel_genes'])}"})
        print(f"  {coh:10s} ({plat:12s}): {X.shape[1]:4d} samples | panel genes {n_pres}/{len(spec['panel_genes'])}", flush=True)

    Fv2_all = pd.concat(v2_list)
    Fv2_all.index.name = "sample"
    Fv2_all.to_parquet(P3_OUT / "features_v2.parquet")

    Fp4_all = pd.concat(p4_list)
    Fp4_all.to_parquet(OUT / "features_p4.parquet")

    Rp4_all = pd.concat(rank_list)
    Rp4_all.to_parquet(OUT / "panel_ranks_p4.parquet")

    pd.DataFrame(cov_rows).to_csv(CUR / "p4_panel_coverage.tsv", sep="\t", index=False)

    inc = S.index[S.include]
    na_counts = Fp4_all.loc[inc].isna().sum().sum()
    inf_counts = np.isinf(Fp4_all.loc[inc].to_numpy()).sum()
    assert na_counts == 0 and inf_counts == 0, f"NaN={na_counts}, Inf={inf_counts}"
    print(f"SUCCESS: Extracted {Fp4_all.shape[1]} Phase-4 co-expression features + {Rp4_all.shape[1]} panel ranks "
          f"for {len(inc)} included patients (0 NaNs, 0 Infs).", flush=True)


if __name__ == "__main__":
    main()
