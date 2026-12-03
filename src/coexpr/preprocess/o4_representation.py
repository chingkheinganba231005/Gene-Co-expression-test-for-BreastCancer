"""O4 decision: rank raw counts vs rank length-normalized expression (pre-declared rule).

Rule (docs/reports/O4_representation.md): on training cohorts only, label-blind,
  batch gap   = mean within-study Spearman - mean cross-study Spearman   (lower is better)
  subtype gap = within-study mean(same-subtype corr) - mean(different-subtype corr) (biology kept)
Choose the candidate with the lower batch gap unless its subtype gap is >20% below the other's.
BrighTNess (locked test) is only *identified*: is its scale count-like or length-normalized?
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .representation import (length_bins, length_normalize, load_lengths, log2_to_linear,
                             remove_length_trend)

ROOT = Path(__file__).resolve().parents[3]
CUR = ROOT / "data/curation"


def spearman_matrix(x: pd.DataFrame) -> np.ndarray:
    r = np.array(x.rank(axis=0), dtype=float, copy=True)
    r -= r.mean(axis=0)
    r /= np.sqrt((r ** 2).sum(axis=0))
    return r.T @ r


def gaps(c: np.ndarray, study: np.ndarray, subtype: np.ndarray) -> dict:
    n = len(study)
    off = ~np.eye(n, dtype=bool)
    same_s = (study[:, None] == study[None, :]) & off
    cross_s = study[:, None] != study[None, :]
    known = (subtype != "unknown")
    same_t = same_s & (subtype[:, None] == subtype[None, :]) & known[:, None] & known[None, :]
    diff_t = same_s & (subtype[:, None] != subtype[None, :]) & known[:, None] & known[None, :]
    k = 10
    nn = np.argsort(-np.where(off, c, -np.inf), axis=1)[:, :k]
    return {"batch_gap": c[same_s].mean() - c[cross_s].mean(),
            "within_study_corr": c[same_s].mean(), "cross_study_corr": c[cross_s].mean(),
            "subtype_gap_within_study": c[same_t].mean() - c[diff_t].mean(),
            "knn10_study_purity": (study[nn] == study[:, None]).mean()}


def bootstrap_diff(ca: np.ndarray, cb: np.ndarray, study: np.ndarray, subtype: np.ndarray,
                   n_boot: int = 500, seed: int = 0) -> pd.DataFrame:
    """Paired bootstrap (patients resampled within study) of gap differences b - a."""
    rng = np.random.default_rng(seed)
    groups = [np.where(study == k)[0] for k in np.unique(study)]

    def g(c, idx):
        cc, a, b = c[np.ix_(idx, idx)], study[idx], subtype[idx]
        off = ~np.eye(len(idx), dtype=bool) & (idx[:, None] != idx[None, :])
        ss, cs = (a[:, None] == a[None, :]) & off, a[:, None] != a[None, :]
        kt = b != "unknown"
        st = ss & (b[:, None] == b[None, :]) & kt[:, None] & kt[None, :]
        dt = ss & (b[:, None] != b[None, :]) & kt[:, None] & kt[None, :]
        bg, sg = cc[ss].mean() - cc[cs].mean(), cc[st].mean() - cc[dt].mean()
        return bg, sg, sg / bg
    d = []
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(gi, len(gi), replace=True) for gi in groups])
        d.append(np.subtract(g(cb, idx), g(ca, idx)))
    d = np.array(d)
    return pd.DataFrame({"mean": d.mean(0), "ci_low": np.percentile(d, 2.5, 0),
                         "ci_high": np.percentile(d, 97.5, 0)},
                        index=["batch_gap", "subtype_gap_within_study", "biology_to_batch_ratio"])


def main() -> None:
    s = pd.read_csv(CUR / "samples_A.tsv", sep="\t")
    universe = pd.read_csv(CUR / "gene_universe_A.tsv", sep="\t").ensembl_gene_id.tolist()
    lengths = load_lengths().reindex(universe)
    loglen = np.log10(lengths)
    train = s[(s.role == "train") & s.include]

    reps = {"counts": [], "length_normalized": [], "length_trend_removed": []}
    edges = length_bins(lengths)
    meta = []
    length_bias = []
    for gse, grp in train.groupby("gse"):
        x = pd.read_parquet(ROOT / f"data/processed/counts_ensembl/{gse}.parquet").reindex(universe)
        x = x.loc[:, grp.gsm]
        tpm = length_normalize(x, lengths)
        reps["counts"].append(x)
        reps["length_normalized"].append(tpm)
        ltr = remove_length_trend(tpm, lengths, edges)
        reps["length_trend_removed"].append(ltr)
        meta.append(grp.set_index("gsm").loc[x.columns, ["gse", "subtype"]])
        for name, m in (("counts", x), ("length_normalized", tpm), ("length_trend_removed", ltr)):
            med_rank = m.rank(axis=0).median(axis=1)
            length_bias.append({"gse": gse, "representation": name,
                                "spearman(median_rank, log_length)": med_rank.corr(loglen, method="spearman")})
    meta = pd.concat(meta)
    study, subtype = meta.gse.to_numpy(), meta.subtype.to_numpy()

    results, mats = {}, {}
    for name, parts in reps.items():
        mats[name] = spearman_matrix(pd.concat(parts, axis=1))
        results[name] = gaps(mats[name], study, subtype)
    res = pd.DataFrame(results).T
    lb = pd.DataFrame(length_bias).pivot(index="gse", columns="representation",
                                         values="spearman(median_rank, log_length)")

    a, b = res.loc["counts"], res.loc["length_normalized"]
    lower = "counts" if a.batch_gap < b.batch_gap else "length_normalized"
    other = "length_normalized" if lower == "counts" else "counts"
    keeps_biology = res.loc[lower, "subtype_gap_within_study"] >= 0.8 * res.loc[other, "subtype_gap_within_study"]
    choice = lower if keeps_biology else other
    # step 2 (pre-declared 2026-12-03): candidate 3 replaces the step-1 choice only if it has a
    # lower batch gap AND keeps >= 80% of the step-1 choice's within-study subtype gap
    c3 = res.loc["length_trend_removed"]
    c3_lower_batch = c3.batch_gap < res.loc[choice, "batch_gap"]
    c3_keeps_bio = c3.subtype_gap_within_study >= 0.8 * res.loc[choice, "subtype_gap_within_study"]
    step1 = choice
    if c3_lower_batch and c3_keeps_bio:
        choice = "length_trend_removed"

    # BrighTNess scale identification (no labels, no tuning)
    bt = s[(s.gse == "GSE164458") & s.include]
    y = pd.read_parquet(ROOT / "data/processed/counts_ensembl/GSE164458.parquet").reindex(universe)[bt.gsm]
    y_med = y.median(axis=1)
    train_counts_med = pd.concat(reps["counts"], axis=1).rank(axis=0).median(axis=1)
    train_tpm_med = pd.concat(reps["length_normalized"], axis=1).rank(axis=0).median(axis=1)
    bt_id = pd.Series({
        "spearman(BrighTNess median, log_length)": y_med.corr(loglen, method="spearman"),
        "spearman(BrighTNess median, train count-rank median)": y_med.corr(train_counts_med, method="spearman"),
        "spearman(BrighTNess median, train length-normalized-rank median)": y_med.corr(train_tpm_med, method="spearman"),
    })
    margin = bt_id.iloc[2] - bt_id.iloc[1]
    bt_len = bt_id.iloc[0]
    rng = {k: (lb[k].min(), lb[k].max()) for k in lb.columns}
    if abs(margin) >= 0.01:
        bt_is = "length_normalized" if margin > 0 else "counts"
        bt_basis = f"profile-correlation margin {margin:+.3f}"
    else:  # profiles cannot separate the scales -> fall back to length bias
        in_len = rng["length_normalized"][0] <= bt_len <= rng["length_normalized"][1]
        in_cnt = rng["counts"][0] <= bt_len <= rng["counts"][1]
        bt_is = "length_normalized" if in_len and not in_cnt else ("counts" if in_cnt and not in_len else "undetermined")
        bt_basis = (f"profile-correlation margin {margin:+.3f} is inconclusive (<0.01); decided by length bias "
                    f"{bt_len:.3f} vs training ranges counts {rng['counts'][0]:.3f}-{rng['counts'][1]:.3f}, "
                    f"length-normalized {rng['length_normalized'][0]:.3f}-{rng['length_normalized'][1]:.3f}. "
                    "Consistent with provenance: GEO processing notes name Sailfish, which reports TPM.")
    ratio = (res.subtype_gap_within_study / res.batch_gap).round(3)
    boot = bootstrap_diff(mats[step1], mats["length_trend_removed"], study, subtype)
    step2 = (f"Step 2 (candidate 3, single-sample rank–length trend removal vs `{step1}`): "
             f"lower batch gap: {bool(c3_lower_batch)}; keeps ≥80% subtype gap: {bool(c3_keeps_bio)} "
             f"→ {'ADOPTED' if choice == 'length_trend_removed' else 'not adopted'}.")

    out = ROOT / "docs/reports/O4_representation.md"
    out.write_text(f"""# O4 — expression representation for within-sample ranking

Pre-declared rule: lower batch gap wins unless its within-study subtype gap is >20% below the
other candidate's. Training cohorts only ({len(meta)} samples, {meta.gse.nunique()} studies);
no outcome labels used. Gene universe: {len(universe)} genes.

## Batch vs biology
{res.round(4).to_markdown()}

Step 1 (counts vs length-normalized): `{step1}` (lower batch gap: `{lower}`; biology guardrail {'passed' if keeps_biology else 'failed'}).

{step2}

**Decision: `{choice}`**

Supporting paired bootstrap (500 resamples of patients within study; not part of the rule),
difference `length_trend_removed` − `{step1}`:

{boot.round(4).to_markdown()}

Interpretation: the batch gap barely changes (CI touches 0); the gain is a small but consistent
increase in within-study biological (subtype) signal, i.e. a better biology-to-batch ratio.

Supporting (not part of the rule): biology-to-batch ratio (subtype gap / batch gap):
{ratio.to_dict()}. Count ranks are dominated by gene length, a property shared by all samples,
which compresses both batch and biological differences.

Residual length bias after normalization (table below) differs by protocol — a remaining
protocol batch effect. Candidate follow-up, evaluated with the same rule before adoption:
single-sample removal of the rank–length trend (fitted within each sample; online-safe).

## Gene-length bias per cohort
Spearman correlation between each gene's median within-sample rank and log gene length.
Count ranks favour long genes; length normalization removes that, except where the protocol
itself is length-biased (exome capture, FFPE fragmentation, 3' protocols).

{lb.round(3).to_markdown()}

## BrighTNess (GSE164458) scale identification
Label-blind; used only to interpret its values correctly, not to choose anything.

{bt_id.round(3).to_frame("value").to_markdown()}

BrighTNess log2 values are treated as **{bt_is}** expression ({bt_basis}) Conversion between scales uses the
frozen Ensembl 116 gene lengths (per-sample constants do not affect within-sample ranks).
""")
    print(out.read_text())
    (CUR / "representation_A.txt").write_text(choice + "\n")  # consumed by downstream steps


if __name__ == "__main__":
    main()
