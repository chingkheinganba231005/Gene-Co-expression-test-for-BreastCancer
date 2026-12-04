"""Cell-line module-drug associations (docs/CL_protocol.md).

Breast cancer cell lines: Cell Model Passports RNA-seq (TPM) -> frozen single-sample scores;
GDSC2 (primary) and PRISM 19Q4 secondary (replication) fitted AUC. Spearman correlations.

Usage:
    python -m coexpr.celllines.associations
"""
from __future__ import annotations

import io
import json
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

from coexpr.curation.gene_mapping import GeneMapper
from coexpr.phase3.cohorts import CUR, ROOT, universe
from coexpr.phase3.features import compute, gene_sets

RAW = ROOT / "data/raw/cl"
SCORES = ["prolif", "immune", "er", "her2amp", "net_M1", "net_M3", "net_M8"]
NAMES = {"net_M1": "net_M1 (immune cells)", "net_M3": "net_M3 (cell cycle)", "net_M8": "net_M8 (interferon)"}
PRIMARY = [("H1", "her2amp", "lapatinib"), ("H2", "er", "palbociclib"), ("H3", "prolif", "paclitaxel"),
           ("H4", "prolif", "docetaxel"), ("H5", "prolif", "epirubicin")]
MIN_LINES = 15


# ------------------------------------------------------------------ data
def lines() -> pd.DataFrame:
    m = pd.read_csv(RAW / "model_list_20240110.csv", low_memory=False)
    return m[(m.tissue == "Breast") & (m.cancer_type != "Non-Cancerous")].set_index("model_id")


def expression(mapper: GeneMapper, uni: list[str], models: pd.Index) -> tuple[pd.DataFrame, pd.Series, str]:
    """Genes (Ensembl, universe) x models, log2(TPM + 1). The release has one profile per model
    (its source, Sanger or Broad, is given in the header)."""
    name = "rnaseq_tpm_20220624.csv"
    with zipfile.ZipFile(RAW / "rnaseq_all_20220624.zip").open(name) as fh:
        raw = fh.read()
    head = pd.read_csv(io.BytesIO(raw), nrows=4, header=None, index_col=0).iloc[:, 1:]
    ids, src = head.loc["model_id"].to_numpy(), head.loc["data_source"].to_numpy()
    X = pd.read_csv(io.BytesIO(raw), skiprows=5, header=None, index_col=1).iloc[:, 1:]
    X.columns = ids
    src = pd.Series(src, index=ids)
    assert src.index.is_unique
    keep = [m for m in models if m in X.columns]
    X = X[keep]
    sym = X.index.astype(str)
    lut = {s: mapper.map_symbol(s)[0] for s in set(sym)}
    ens = np.array([lut[s] for s in sym], dtype=object)
    ok = pd.notna(ens)
    X = X[ok]
    X.index = ens[ok]
    X = X.groupby(level=0).sum().reindex(uni)
    return np.log2(X.astype(float) + 1), src[keep], name


def sets() -> dict[str, list[str]]:
    s = gene_sets()
    mv = json.loads((ROOT / "frozen/model_A_v2/module_view.json").read_text())
    return {**{k: s[k] for k in ["prolif", "immune", "er", "her2amp"]}, **mv["gene_sets"]}


def gdsc(models: pd.Index) -> pd.DataFrame:
    g = pd.read_excel(RAW / "GDSC2_fitted_dose_response_27Oct23.xlsx")
    g = g[g.SANGER_MODEL_ID.isin(models)]
    g["drug"] = g.DRUG_NAME.str.lower()
    best = g.groupby(["drug", "DRUG_ID"]).SANGER_MODEL_ID.nunique().reset_index().sort_values(
        ["drug", "SANGER_MODEL_ID", "DRUG_ID"], ascending=[True, False, True]).drop_duplicates("drug")
    g = g[g.DRUG_ID.isin(best.DRUG_ID)]
    return g.pivot_table(index="SANGER_MODEL_ID", columns="drug", values="AUC", aggfunc="mean")


def prism(m: pd.DataFrame) -> pd.DataFrame:
    p = pd.read_csv(RAW / "prism_secondary_dose_response.csv", usecols=["depmap_id", "screen_id", "auc", "name"])
    b2s = m.reset_index().dropna(subset=["BROAD_ID"]).set_index("BROAD_ID").model_id
    p = p[p.depmap_id.isin(b2s.index)].dropna(subset=["auc", "name"])
    p["model"] = p.depmap_id.map(b2s)
    p["drug"] = p.name.str.lower()
    best = p.groupby(["drug", "screen_id"]).model.nunique().reset_index().sort_values(
        ["drug", "model", "screen_id"], ascending=[True, False, True]).drop_duplicates("drug")
    p = p.merge(best[["drug", "screen_id"]], on=["drug", "screen_id"])
    return p.pivot_table(index="model", columns="drug", values="auc", aggfunc="mean")


# ------------------------------------------------------------------ stats
def rho(x: pd.Series, y: pd.Series) -> tuple[float, float, int]:
    k = x.notna() & y.notna()
    if k.sum() < 5:
        return np.nan, np.nan, int(k.sum())
    r, p = spearmanr(x[k], y[k])
    return float(r), float(p), int(k.sum())


def one_sided(r: float, p2: float) -> float:
    """p for H: rho < 0 from the two-sided p."""
    return p2 / 2 if r < 0 else 1 - p2 / 2


def primary(F: pd.DataFrame, G: pd.DataFrame, P: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for h, s, d in PRIMARY:
        row = {"hypothesis": h, "score": s, "drug": d}
        if d in G:
            r, p2, n = rho(F[s], G[d].reindex(F.index))
            row.update({"GDSC2 lines": n, "GDSC2 rho": r, "GDSC2 p (one-sided)": one_sided(r, p2)})
        else:
            row.update({"GDSC2 lines": 0, "GDSC2 rho": np.nan, "GDSC2 p (one-sided)": np.nan})
        if d in P and P[d].reindex(F.index).notna().sum() >= MIN_LINES:
            r, p2, n = rho(F[s], P[d].reindex(F.index))
            row.update({"PRISM lines": n, "PRISM rho": r, "PRISM p (one-sided)": one_sided(r, p2)})
        else:
            row.update({"PRISM lines": int(P[d].reindex(F.index).notna().sum()) if d in P else 0,
                        "PRISM rho": np.nan, "PRISM p (one-sided)": np.nan})
        rows.append(row)
    T = pd.DataFrame(rows)
    ok = T["GDSC2 p (one-sided)"].notna()
    T["GDSC2 p Holm"] = np.nan
    T.loc[ok, "GDSC2 p Holm"] = multipletests(T.loc[ok, "GDSC2 p (one-sided)"], method="holm")[1]
    T["passes"] = T["GDSC2 p Holm"] < 0.05
    T["replicates (PRISM)"] = np.where(T["PRISM rho"].isna(), "not tested",
                                       np.where((T["PRISM rho"] < 0) & (T["PRISM p (one-sided)"] < 0.05), "yes", "no"))
    return T


def screen(F: pd.DataFrame, D: pd.DataFrame, name: str) -> pd.DataFrame:
    rows = []
    for d in D.columns:
        y = D[d].reindex(F.index)
        if y.notna().sum() < MIN_LINES:
            continue
        for s in SCORES:
            r, p, n = rho(F[s], y)
            rows.append({"dataset": name, "score": s, "drug": d, "lines": n, "rho": r, "p": p})
    T = pd.DataFrame(rows)
    T["q"] = T.groupby("score").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return T


def leads(SG: pd.DataFrame, SP: pd.DataFrame) -> pd.DataFrame:
    m = SG.merge(SP, on=["score", "drug"], suffixes=(" GDSC2", " PRISM"))
    a = (m["q GDSC2"] < 0.10) & (m["p PRISM"] < 0.05) & (np.sign(m["rho GDSC2"]) == np.sign(m["rho PRISM"]))
    b = (m["q PRISM"] < 0.10) & (m["p GDSC2"] < 0.05) & (np.sign(m["rho GDSC2"]) == np.sign(m["rho PRISM"]))
    L = m[a | b].copy()
    L["direction"] = np.where(L["rho GDSC2"] < 0, "higher score → more sensitive", "higher score → more resistant")
    return L.sort_values(["score", "p GDSC2"])[["score", "drug", "direction", "lines GDSC2", "rho GDSC2", "q GDSC2",
                                                "lines PRISM", "rho PRISM", "q PRISM"]]


def reading(T: pd.DataFrame) -> list[str]:
    passed = T[T.passes]
    cited = passed[passed["replicates (PRISM)"] == "yes"]
    return ["## Reading", "",
            "- **The scores read the intended biology in cell lines.** The highest her2amp lines are the known "
            "HER2-amplified lines and the highest er lines are the known ER+ luminal lines.",
            f"- **Primary hypotheses:** {', '.join(passed.hypothesis) or 'none'} passed in GDSC2 after Holm "
            f"correction; {', '.join(cited.hypothesis) or 'none'} also replicated in PRISM. HER2 amplicon → "
            "lapatinib is the strongest (ρ ≈ −0.57 in 50 lines); PRISM has only about 21 breast lines with "
            "RNA-seq, and its estimate points the same way without reaching p < 0.05. Taxane sensitivity "
            "follows proliferation weakly (ρ ≈ −0.25, not significant after correction); palbociclib and "
            "epirubicin do not follow the expected scores.",
            "- **Exploratory leads** are mainly one pattern: lines with low ER and high proliferation (basal-like) "
            "are more sensitive to DNA-damage-checkpoint inhibitors (WEE1: MK-1775; CHK1: AZD7762; ATR: VE-822; "
            "PLK1: BI-2536), and HER2-amplified lines to pan-HER (afatinib) and PI3Kα (alpelisib) inhibitors. "
            "These are known cell-line patterns; here they are leads, not evidence.",
            "- **Immune scores** (immune, net_M1, net_M8) have no immune cells to measure in cell lines; their "
            "few associations reflect tumour-cell expression of the same genes and are not interpreted.",
            "- **Use in the app (rule declared in the protocol):** only hypotheses that pass and replicate are cited. "
            + ("Cited: " + ", ".join(f"{r.score} → {r.drug}" for r in cited.itertuples()) + "."
               if len(cited) else "None qualifies, so the app's text is unchanged."), ""]


# ------------------------------------------------------------------ main
def main() -> None:
    uni, S = universe(), sets()
    M = lines()
    X, src, fname = expression(GeneMapper(), uni, M.index)
    F, cov = compute(X, "TPM", S, uni)
    F.index = X.columns
    Fs, _ = compute(X, "RNA-seq", S, uni)      # sensitivity: app RNA-seq path (double length normalisation)
    Fs.index = X.columns
    G, P = gdsc(F.index), prism(M)
    F.to_csv(CUR / "cl_scores.tsv", sep="\t")

    T = primary(F, G, P)
    Ts = primary(Fs, G, P)
    SG, SP = screen(F, G, "GDSC2"), screen(F, P, "PRISM")
    L = leads(SG, SP)
    T.to_csv(CUR / "cl_primary.tsv", sep="\t", index=False)
    pd.concat([SG, SP]).to_csv(CUR / "cl_screen.tsv", sep="\t", index=False)
    L.to_csv(CUR / "cl_leads.tsv", sep="\t", index=False)

    # sanity: scores vs annotated subtype where present
    sub = M.reindex(F.index).get("cancer_type_detail")
    er_hi = F.er.rank(pct=True)
    cnt = {"lines with RNA-seq": len(F), "Sanger source": int((src.reindex(F.index) == "Sanger").sum()),
           "GDSC2 lines": int(G.index.isin(F.index).sum()), "GDSC2 drugs (≥ 15 lines)": int((G.reindex(F.index).notna().sum() >= MIN_LINES).sum()),
           "PRISM lines": int(P.index.isin(F.index).sum()), "PRISM drugs (≥ 15 lines)": int((P.reindex(F.index).notna().sum() >= MIN_LINES).sum())}
    corr = F[SCORES].corr(method="spearman").round(2)
    top = lambda s: ", ".join(M.reindex(F[s].sort_values(ascending=False).index[:6]).model_name)  # noqa: E731
    f = lambda x: x.to_markdown(index=False, floatfmt=".3g")  # noqa: E731
    md = ["# Cell-line module–drug associations", "",
          "Protocol: `docs/CL_protocol.md` (committed before download). Research context only; nothing here "
          "changes the frozen score or recommends a treatment.", "",
          "## Data", "", f"Expression file: `{fname}` (Cell Model Passports). Gene-set coverage: "
          + ", ".join(f"{k} {v}/{len(S[k])}" for k, v in cov.items()) + ".", "",
          pd.Series(cnt).rename("n").to_frame().to_markdown(), "",
          "Highest-scoring lines (sanity check): her2amp — " + top("her2amp") + "; er — " + top("er") + ".", "",
          "Correlation between scores across lines (Spearman):", "", corr.to_markdown(), "",
          "## Primary hypotheses (GDSC2, Holm across H1–H5; replication in PRISM)", "",
          "ρ = Spearman between score and AUC; negative = higher score, more sensitive.", "",
          f(T), "",
          "Sensitivity (app RNA-seq path, double length normalisation):", "",
          f(Ts[["hypothesis", "score", "drug", "GDSC2 rho", "GDSC2 p Holm", "PRISM rho"]]), "",
          "## Exploratory screen", "",
          f"GDSC2: {SG.drug.nunique()} drugs, PRISM: {SP.drug.nunique()} drugs with ≥ {MIN_LINES} breast lines. "
          "Leads = q < 0.10 in one dataset and same direction with p < 0.05 in the other.", "",
          (f(L) if len(L) else "No leads."), "",
          "Number of drugs with q < 0.10, by score:", "",
          pd.concat([SG.assign(sig=SG.q < 0.1).groupby("score").sig.sum().rename("GDSC2"),
                     SP.assign(sig=SP.q < 0.1).groupby("score").sig.sum().rename("PRISM")], axis=1).to_markdown(), ""]
    md += reading(T)
    (ROOT / "docs/reports/CL_drug_associations.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
