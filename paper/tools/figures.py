"""Figures 2-5 of the Model A paper, drawn only from saved result tables (no model is refitted).

Usage (from the repository root):  PYTHONPATH=src python paper/tools/figures.py
Writes paper/figures/fig2..fig5.pdf and paper/figures/numbers.txt (values quoted in the text).
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from coexpr.phase3.decision import fifths
from coexpr.phase3.develop import load, ws

ROOT = Path(__file__).resolve().parents[2]
CUR = ROOT / "data" / "curation"
OUT = ROOT / "paper" / "figures"
OUT.mkdir(exist_ok=True)

# Validated categorical slots (dataviz reference palette, light mode, all-pairs check passed for 3 slots).
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, MUTED, GRID = "#191919", "#666666", "#d9d9d9"
MM = 1 / 25.4
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    "font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6, "pdf.fonttype": 42, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False,
})
NUM: list[str] = []


def panel_label(ax, s):
    ax.text(-0.02, 1.02, s, transform=ax.transAxes, fontsize=9, fontweight="bold", ha="right", va="bottom")


# ------------------------------------------------------------------ Figure 2: development, per cohort
def fig2():
    C, _ = load()
    P = pd.read_csv(CUR / "p3_loco_predictions.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[C.index]
    rows = []
    for k, g in C.groupby("cohort"):
        rows.append({"cohort": k, "n": len(g), "platform": g.platform.iloc[0],
                     "V0": ws(g.label, P.loc[g.index, "V0"], g.stratum), "V2": ws(g.label, P.loc[g.index, "V2"], g.stratum)})
    T = pd.DataFrame(rows).sort_values("V2").reset_index(drop=True)
    subs = []
    for s in ["TNBC", "HER2+", "HR+/HER2-"]:
        g = C[C.subtype == s]
        subs.append({"cohort": f"All {s.replace('-', '−')}", "n": len(g),
                     "V0": ws(g.label, P.loc[g.index, "V0"], g.stratum), "V2": ws(g.label, P.loc[g.index, "V2"], g.stratum)})
    subs.append({"cohort": "All patients", "n": len(C), "V0": ws(C.label, P.V0, C.stratum), "V2": ws(C.label, P.V2, C.stratum)})
    S = pd.DataFrame(subs)
    NUM.append("Fig2 per-cohort AUROC V2: " + ", ".join(f"{r.cohort} {r.V2:.3f}" for r in T.itertuples()))
    NUM.append("Fig2 summary: " + ", ".join(f"{r.cohort} V0 {r.V0:.3f} V2 {r.V2:.3f}" for r in S.itertuples()))

    fig, ax = plt.subplots(figsize=(89 * MM, 118 * MM))
    labels = [f"{r.cohort} ({r.n})" for r in T.itertuples()] + [""] + [f"{r.cohort} ({r.n:,})" for r in S.itertuples()]
    yv = list(range(len(T))) + [len(T)] + list(range(len(T) + 1, len(T) + 1 + len(S)))
    y = np.array(yv[:len(T)] + yv[len(T) + 1:], dtype=float)
    v0 = np.r_[T.V0, S.V0]; v2 = np.r_[T.V2, S.V2]
    ax.axvline(0.5, color=GRID, lw=0.8, zorder=0)
    for yi, a, b in zip(y, v0, v2):
        ax.plot([a, b], [yi, yi], color=GRID, lw=1.0, zorder=1)
    ax.scatter(v0, y, s=14, marker="s", facecolor="white", edgecolor=MUTED, lw=0.8, zorder=2, label="V0 (v1 form, refitted)")
    ax.scatter(v2, y, s=18, marker="o", color=BLUE, edgecolor="white", lw=0.6, zorder=3, label="V2 (frozen Model A v2)")
    ax.set_yticks(yv[:len(T)] + yv[len(T) + 1:])
    ax.set_yticklabels([l for l in labels if l])
    for t in ax.get_yticklabels()[len(T):]:
        t.set_fontweight("bold")
    ax.axhline(len(T), color=GRID, lw=0.6)
    ax.set_xlim(0.4, 0.9)
    ax.set_ylim(-0.8, len(T) + len(S) + 0.6)
    ax.set_xlabel("AUROC within cohort × subtype (held-out cohort)")
    ax.grid(axis="x", color=GRID, lw=0.4, alpha=0.6)
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.03), handletextpad=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_development.pdf")
    plt.close(fig)


# ------------------------------------------------------------------ Figure 3: locked test
def fig3():
    R = pd.read_csv(CUR / "p3_locked_results.tsv", sep="\t")
    pick = [("Primary: HER2+ anti-HER2 (GSE230881 + GSE130786)", "Primary set, HER2+ anti-HER2 (141)"),
            ("GSE130786 (HER2+, all arms)", "GSE130786, HER2+ (110)"),
            ("GSE230881 HER2+", "GSE230881, HER2+ (49)"),
            ("GSE230881 all subtypes", "GSE230881, all subtypes (146)")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(183 * MM, 74 * MM), gridspec_kw={"width_ratios": [1.15, 1]})
    yl = []
    for i, (key, lab) in enumerate(pick):
        r = R[R.set == key].iloc[0]
        yy = len(pick) - i
        a.errorbar(r["AUROC v2"], yy + 0.13, xerr=[[r["AUROC v2"] - r["v2 lo"]], [r["v2 hi"] - r["AUROC v2"]]], fmt="o",
                   color=BLUE, ms=4, lw=1.0, capsize=0, label="Model A v2" if i == 0 else None)
        a.errorbar(r["AUROC v1"], yy - 0.13, xerr=[[r["AUROC v1"] - r["v1 lo"]], [r["v1 hi"] - r["AUROC v1"]]], fmt="s",
                   color=MUTED, mfc="white", ms=3.5, lw=1.0, capsize=0, label="Model A v1" if i == 0 else None)
        yl.append((yy, lab))
        NUM.append(f"Fig3a {lab}: v2 {r['AUROC v2']:.3f} [{r['v2 lo']:.3f}, {r['v2 hi']:.3f}] v1 {r['AUROC v1']:.3f}")
    # TRYPHAENA panel model (from the report: AUROC 0.650 [0.563, 0.732])
    L = pd.read_csv(CUR / "p3_locked_predictions.tsv", sep="\t")
    T = L[L.cohort == "GSE109710"]
    tr = ws(T.label, T.v2_panel, T.stratum)
    a.errorbar(tr, 0, xerr=[[tr - 0.563], [0.732 - tr]], fmt="D", color=AQUA, ms=3.8, lw=1.0, capsize=0,
               label="Panel model (NanoString)")
    yl.append((0, "TRYPHAENA, HER2+ (173)"))
    NUM.append(f"Fig3a TRYPHAENA panel recomputed AUROC {tr:.3f}")
    a.axvline(0.5, color=GRID, lw=0.8, zorder=0)
    a.set_yticks([p for p, _ in yl]); a.set_yticklabels([l for _, l in yl])
    a.set_xlim(0.35, 1.0); a.set_xlabel("AUROC within strata (95% bootstrap CI)")
    a.legend(loc="upper center", bbox_to_anchor=(0.42, -0.2), ncol=3, handletextpad=0.3, columnspacing=1.0)
    a.grid(axis="x", color=GRID, lw=0.4, alpha=0.6)
    panel_label(a, "a")

    # b: residual-disease rate by fifth of the score (fifths within stratum)
    C, _ = load()
    P = pd.read_csv(CUR / "p3_loco_predictions.tsv", sep="\t", dtype={"sample": str}).set_index("sample").loc[C.index]
    dev = C[(C.subtype == "HER2+") & C.anti_her2.isin(["single", "dual", "tdm1"])].join(P[["V2"]]).reset_index()
    prim = L[(L.subtype == "HER2+") & L.anti_her2.isin(["single", "dual", "tdm1"]) &
             L.cohort.isin(["GSE230881", "GSE130786"])].reset_index(drop=True)
    sets = [("Development, LOCO", dev, "V2", BLUE, "o"), ("Locked test, primary set", prim, "v2", ORANGE, "s"),
            ("TRYPHAENA, panel model", T.reset_index(drop=True), "v2_panel", AQUA, "D")]
    for name, d, col, c, m in sets:
        q = fifths(d, col).to_numpy()
        rate = [d.label.to_numpy()[q == k].mean() * 100 for k in range(5)]
        avg = d.label.mean() * 100
        b.plot(range(1, 6), rate, marker=m, color=c, lw=1.6, ms=4, mec="white", mew=0.6,
               label=f"{name} (n = {len(d)}; average {avg:.0f}%)")
        NUM.append(f"Fig3b {name}: n {len(d)}, by fifth " + ", ".join(f"{x:.0f}%" for x in rate) + f"; average {avg:.1f}%; top n {(q == 4).sum()}")
    b.set_xticks(range(1, 6)); b.set_xticklabels(["1\n(lowest)", "2", "3", "4", "5\n(highest)"])
    b.set_xlabel("Fifth of the score within stratum"); b.set_ylabel("Residual disease (%)")
    b.set_ylim(0, 100); b.grid(axis="y", color=GRID, lw=0.4, alpha=0.6)
    b.legend(loc="upper center", bbox_to_anchor=(0.45, -0.3), ncol=1, handletextpad=0.3)
    panel_label(b, "b")
    fig.tight_layout(w_pad=2.5)
    fig.subplots_adjust(bottom=0.42)
    fig.savefig(OUT / "fig3_locked.pdf")
    plt.close(fig)


# ------------------------------------------------------------------ Figure 4: panel agreement
def fig4():
    A = pd.read_csv(CUR / "p3_panel_agreement.tsv", sep="\t").set_index("cohort")
    B = pd.read_csv(CUR / "p3_panel_agreement_rank.tsv", sep="\t").set_index("cohort").loc[A.index]
    order = B.r_score.sort_values().index
    fig, ax = plt.subplots(figsize=(89 * MM, 118 * MM))
    y = np.arange(len(order))
    for yi, k in zip(y, order):
        ax.plot([A.r_score[k], B.r_score[k]], [yi, yi], color=GRID, lw=1.0, zorder=1)
    ax.scatter(A.r_score[order], y, marker="s", s=14, facecolor="white", edgecolor=ORANGE, lw=0.9, zorder=2,
               label=f"Attempt 1: reference-gene normalisation (median r = {A.r_score.median():.3f})")
    ax.scatter(B.r_score[order], y, marker="o", s=18, color=BLUE, edgecolor="white", lw=0.6, zorder=3,
               label=f"Attempt 2: ranks over the codeset (median r = {B.r_score.median():.3f})")
    ax.axvline(0.95, color=MUTED, lw=0.7, ls=(0, (3, 2)), zorder=0)
    ax.text(0.95, len(order) - 0.2, "declared threshold for the median, 0.95 ", ha="right", va="bottom", fontsize=6, color=MUTED)
    ax.set_yticks(y); ax.set_yticklabels([f"{k} ({int(B.n[k])})" for k in order])
    ax.set_xlim(-0.05, 1.02); ax.set_ylim(-0.8, len(order) + 0.9)
    ax.set_xlabel("Pearson r, panel score vs transcriptome score")
    ax.grid(axis="x", color=GRID, lw=0.4, alpha=0.6)
    ax.legend(loc="upper center", bbox_to_anchor=(0.3, -0.09), handletextpad=0.3)
    NUM.append(f"Fig4 medians: attempt1 {A.r_score.median():.3f}, attempt2 {B.r_score.median():.3f}")
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.17)
    fig.savefig(OUT / "fig4_panel.pdf")
    plt.close(fig)


# ------------------------------------------------------------------ Figure 5: calibration across cohorts
def fig5(tau: float = 0.67):
    K = pd.read_csv(CUR / "p3_calibration.tsv", sep="\t").sort_values("calib_intercept").reset_index(drop=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(183 * MM, 88 * MM), sharey=True, gridspec_kw={"width_ratios": [1.3, 1]})
    y = np.arange(len(K))
    a.axvspan(-1.96 * tau, 1.96 * tau, color="#e9f1fb", zorder=0, lw=0)
    a.axvline(0, color=MUTED, lw=0.7, zorder=1)
    a.errorbar(K.calib_intercept, y, xerr=1.96 * K.intercept_se, fmt="o", color=BLUE, ms=3.5, lw=0.9, capsize=0, zorder=3)
    a.set_yticks(y); a.set_yticklabels([f"{r.cohort} ({r.n})" for r in K.itertuples()])
    a.set_xlabel("Calibration intercept (logit scale; 95% CI)")
    a.text(1.96 * tau, len(K) - 0.3, "±1.96 τ (τ = 0.67)", ha="right", va="bottom", fontsize=6, color=BLUE)
    a.set_ylim(-0.8, len(K) + 0.6)
    a.grid(axis="x", color=GRID, lw=0.4, alpha=0.6)
    panel_label(a, "a")
    b.axvline(1, color=MUTED, lw=0.7, zorder=1)
    b.scatter(K.calib_slope, y, s=14, color=BLUE, edgecolor="white", lw=0.6, zorder=3)
    b.set_xlabel("Calibration slope")
    b.grid(axis="x", color=GRID, lw=0.4, alpha=0.6)
    panel_label(b, "b")
    NUM.append(f"Fig5 slope median {K.calib_slope.median():.3f}; intercept range {K.calib_intercept.min():.2f} to {K.calib_intercept.max():.2f}")
    fig.tight_layout(w_pad=1.5)
    fig.savefig(OUT / "fig5_calibration.pdf")
    plt.close(fig)


if __name__ == "__main__":
    fig2(); fig3(); fig4(); fig5()
    (OUT / "numbers.txt").write_text("\n".join(NUM) + "\n")
    print("\n".join(NUM))
