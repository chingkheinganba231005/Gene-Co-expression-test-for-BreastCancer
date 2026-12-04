"""Model B, Amendment 2: leave-one-cohort-out development (docs/MB_protocol.md, A2.3). Second attempt.

Development cohorts: SCAN-B, TCGA-BRCA and the array cohorts curated by `coexpr.modelb.arrays`
(GSE6532 is held out as one cohort, both platforms). Each held-out cohort is predicted by B0
(clinical factors + treatment) and B1 (B0 + prolif, immune, er, her2amp) fitted on all the others:
stratified Breslow Cox (baseline by cohort x subtype), L2 tuned by 5-fold CV inside the training
data (folds within stratum x event; C within stratum, which with one training cohort is the
"C within subtype" of the first development).

Rule: B1 accepted if the pooled Delta C (B1 - B0; Harrell's C within held-out cohort x subtype,
patient-weighted) has a bootstrap 95% CI above 0 (2,000 resamples within cohort x subtype x event)
AND Delta C > 0 in at least half of the held-out cohorts. B2 is not re-tested. METABRIC is not read.

Usage:
    python -m coexpr.modelb.develop2 [--n-boot 2000]
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from coexpr.modelb.develop import CLIN, LAMS, OUT, REP, SEED, SIG, CUR, Cox, boot_delta, cindex

CANDS = {"B0": CLIN, "B1": CLIN + SIG}


def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    a = pd.read_csv(CUR / "mb_samples.tsv", sep="\t", index_col=0)
    a["loco"], a["platform"] = a.cohort, "RNA-seq"
    b = pd.read_csv(CUR / "mb_samples_arrays.tsv", sep="\t", index_col=0)
    S = pd.concat([a, b])
    S = S[S.include].copy()
    S["stratum"] = S.cohort + "|" + S.subtype
    F = pd.concat([pd.read_parquet(OUT / "features.parquet"), pd.read_parquet(OUT / "features_arrays.parquet")])
    X = S[CLIN].astype(float).join(F[SIG])
    Xc = (X - X.groupby(S.stratum.to_numpy()).transform("mean")).fillna(0.0)
    return S, Xc


def tune(X: pd.DataFrame, S: pd.DataFrame) -> float:
    rng = np.random.default_rng(SEED)
    fold = np.zeros(len(S), int)
    for _, idx in S.groupby(["stratum", "event"]).indices.items():
        fold[idx] = rng.permutation(np.arange(len(idx)) % 5)
    t, e, st = S.time.to_numpy(), S.event.to_numpy(), S.stratum.to_numpy()
    best = (-1.0, LAMS[0])
    for lam in LAMS:
        risk = np.zeros(len(S))
        for k in range(5):
            tr, te = fold != k, fold == k
            risk[te] = Cox().fit(X[tr], t[tr], e[tr], st[tr], lam).risk(X[te])
        c = cindex(t, e, risk, st)
        if c > best[0]:
            best = (c, lam)
    return best[1]


def auc5(time, event, risk, strata) -> float:
    """5-year AUC (cases: event <= 5 y; controls: event-free beyond 5 y; censored before 5 y dropped),
    within stratum, patient-weighted. Descriptive only."""
    num, w = 0.0, 0
    for s in np.unique(strata):
        m = strata == s
        t, e, r = time[m], event[m], risk[m]
        case, ctrl = (e == 1) & (t <= 5), t > 5
        if case.sum() == 0 or ctrl.sum() == 0:
            continue
        rc, rn = r[case][:, None], r[ctrl][None, :]
        num += m.sum() * ((rc > rn) + 0.5 * (rc == rn)).mean()
        w += m.sum()
    return num / w if w else np.nan


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-boot", type=int, default=2000)
    ap.add_argument("--posthoc", action="store_true", help="only append the post-hoc section to the report")
    a = ap.parse_args()
    n_boot = a.n_boot
    if a.posthoc:
        return posthoc(n_boot)
    S, X = load()
    held = list(dict.fromkeys(S.loco))
    risk = {m: pd.Series(np.nan, index=S.index) for m in CANDS}
    fits = []
    for g in held:
        tr, te = S.loco.ne(g), S.loco.eq(g)
        for name, cols in CANDS.items():
            lam = tune(X.loc[tr, cols], S[tr])
            mdl = Cox().fit(X.loc[tr, cols], S.time[tr], S.event[tr], S.stratum[tr], lam)
            risk[name][te] = mdl.risk(X.loc[te, cols])
            fits.append({"held_out": g, "model": name, "lambda": lam, **mdl.beta.round(4).to_dict()})
            print(g, name, f"lambda={lam:.0e}", flush=True)
    t, e, st = S.time.to_numpy(), S.event.to_numpy(), S.stratum.to_numpy()
    r0, r1 = risk["B0"].to_numpy(), risk["B1"].to_numpy()

    rows = []
    for g in held + ["pooled"]:
        m = np.ones(len(S), bool) if g == "pooled" else S.loco.eq(g).to_numpy()
        d = S[m]
        ef = d[d.event == 0]
        ok5 = (ef.time >= 5).mean() > 0.5
        rows.append({"held_out": g, "patients": int(m.sum()), "events": int(d.event.sum()),
                     "median follow-up event-free (y)": round(float(ef.time.median()), 1),
                     "C B0": cindex(t[m], e[m], r0[m], st[m]), "C B1": cindex(t[m], e[m], r1[m], st[m]),
                     "AUC5 B0": auc5(t[m], e[m], r0[m], st[m]) if (ok5 or g == "pooled") else np.nan,
                     "AUC5 B1": auc5(t[m], e[m], r1[m], st[m]) if (ok5 or g == "pooled") else np.nan})
    R = pd.DataFrame(rows)
    R["dC"] = R["C B1"] - R["C B0"]
    rng = np.random.default_rng(SEED)
    bs = boot_delta(t, e, st, r0, r1, n_boot, rng)
    lo, hi = np.quantile(bs, [0.025, 0.975])
    sub = []
    for s in ["HR+/HER2-", "HER2+", "TNBC"]:
        m = S.subtype.eq(s).to_numpy()
        b = boot_delta(t[m], e[m], st[m], r0[m], r1[m], n_boot, np.random.default_rng(SEED))
        sub.append({"subtype": s, "patients": int(m.sum()), "events": int(e[m].sum()),
                    "C B0": cindex(t[m], e[m], r0[m], st[m]), "C B1": cindex(t[m], e[m], r1[m], st[m]),
                    "dC": cindex(t[m], e[m], r1[m], st[m]) - cindex(t[m], e[m], r0[m], st[m]),
                    "lo": np.quantile(b, 0.025), "hi": np.quantile(b, 0.975)})
    U = pd.DataFrame(sub)
    pos = int((R[R.held_out != "pooled"].dC > 0).sum())
    ok = bool(lo > 0 and pos >= len(held) / 2)
    pd.DataFrame(fits).to_csv(CUR / "mb_dev2_fits.tsv", sep="\t", index=False)
    R.to_csv(CUR / "mb_dev2_cindex.tsv", sep="\t", index=False)
    U.to_csv(CUR / "mb_dev2_subtype.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": S.index, "loco": S.loco, "B0": r0, "B1": r1}).to_csv(
        CUR / "mb_dev2_predictions.tsv", sep="\t", index=False)
    dC = R.set_index("held_out").loc["pooled", "dC"]
    report(S, R, U, pd.DataFrame(fits), dC, lo, hi, pos, len(held), ok)
    posthoc(n_boot)


def posthoc(n_boot: int) -> None:
    """Descriptive, added after the decision: where the weight sits, and Delta C in the long-follow-up
    array cohorts alone. Not a test and not part of the A2.3 rule."""
    S, _ = load()
    P = pd.read_csv(CUR / "mb_dev2_predictions.tsv", sep="\t", index_col=0).loc[S.index]
    F = pd.read_csv(CUR / "mb_dev2_fits.tsv", sep="\t")
    m = ~S.loco.isin(["SCANB", "TCGA"]).to_numpy()
    t, e, st = S.time.to_numpy()[m], S.event.to_numpy()[m], S.stratum.to_numpy()[m]
    r0, r1 = P.B0.to_numpy()[m], P.B1.to_numpy()[m]
    b = boot_delta(t, e, st, r0, r1, n_boot, np.random.default_rng(SEED))
    d = cindex(t, e, r1, st) - cindex(t, e, r0, st)
    w = S.groupby("loco").size() / len(S)
    ev = S.groupby("loco").event.sum() / S.event.sum()
    top = int((F["lambda"] == LAMS.max()).sum())
    md = ["## Post hoc (descriptive; added after the decision, not a test)", "",
          f"- **Where the weight sits.** The pooled C is patient-weighted. SCAN-B carries {w['SCANB']:.0%} of the "
          f"weight but {ev['SCANB']:.0%} of the events (median follow-up of event-free patients 2.1 years), "
          f"TCGA {w['TCGA']:.0%} / {ev['TCGA']:.0%}. In both, ΔC is close to 0.",
          f"- **Long-follow-up cohorts only** (the six array cohorts, {int(m.sum())} patients, {int(e.sum())} "
          f"events; same held-out predictions): ΔC = {d:+.3f} [{np.quantile(b, 0.025):+.3f}, "
          f"{np.quantile(b, 0.975):+.3f}]. Positive in every one of them.",
          f"- **Penalty at the grid edge.** The tuned L2 penalty was the largest in the grid (λ = 1) in {top} of "
          f"{len(F)} fits. The grid was fixed by the first development and was not changed.", "",
          "Reading. The signatures seem to add to clinical factors when follow-up is long enough to see "
          "relapses (most relapses of ER+ disease come after year 2), and not in the two short-follow-up "
          "RNA-seq cohorts that dominate the patient weights. This is an explanation, not evidence: the rule "
          "was declared in advance and B1 did not pass it. METABRIC (median follow-up > 10 years) is the "
          "natural test of this explanation; opening it now would need a new, explicit decision recorded "
          "before it is downloaded (see the README / ROADMAP).", ""]
    rep = REP / "MB_development_2.md"
    txt = rep.read_text()
    txt = txt.split("## Post hoc")[0].rstrip() + "\n\n" + "\n".join(md)
    rep.write_text(txt)
    print("\n".join(md))


def report(S, R, U, Fi, dC, lo, hi, pos, n_held, ok) -> None:
    tab = S.groupby(["loco", "subtype"]).agg(patients=("event", "size"), events=("event", "sum")).astype(int)
    tab = tab.unstack("subtype")
    Rt = R.copy()
    for c in ["C B0", "C B1", "AUC5 B0", "AUC5 B1", "dC"]:
        Rt[c] = Rt[c].map(lambda v: "n/e" if pd.isna(v) else f"{v:.3f}" if c != "dC" else f"{v:+.3f}")
    B = Fi[Fi.model == "B1"].set_index("held_out").drop(columns=["model"])
    md = ["# Model B — development, second attempt (Amendment 2, leave-one-cohort-out)", "",
          "**This is a second development attempt.** The first (SCAN-B ↔ TCGA, `MB_development.md`) did not "
          "accept B1. Amendment 2 (`docs/MB_protocol.md`, committed before any new relapse data was downloaded) "
          "added long-follow-up Affymetrix cohorts and declared the rule below. METABRIC stays locked unless B1 "
          "is accepted.", "",
          "## Data", "",
          "SCAN-B and TCGA as in the first development, plus GSE7390 (TRANSBIG, node-negative, untreated), "
          "GSE11121 (Mainz, node-negative, untreated; ER not annotated, so only RNA-called HER2+ patients have "
          "a subtype), GSE21653 (Marseille), GSE42568 (Dublin), GSE45255 (Bordet/Oxford/Singapore; treatment "
          "per patient) and GSE6532 (tamoxifen-treated and untreated parts, two platforms, held out together). "
          "Endpoint DMFS where given, else RFS/DFS; censored at 10 years. Curation and exclusions: "
          "`data/curation/mb_arrays_notes.md`. No duplicate patients between series (rank r > 0.99; a "
          "sensitivity check on the 1,000 most variable probes found no pair above 0.9 either).", "",
          "Patients (events) by held-out cohort and subtype:", "", tab.to_markdown(), "",
          "## Results (each cohort predicted by models fitted on all the others)", "",
          "Harrell's C within cohort × subtype, patient-weighted. AUC5 = 5-year AUC (cases: event ≤ 5 y; "
          "controls: event-free beyond 5 y), shown only where more than half of event-free patients were "
          "followed 5 years (Amendment 1); n/e = not estimable.", "",
          Rt.to_markdown(index=False), "",
          "By subtype (pooled held-out predictions; bootstrap 95% CI of ΔC):", "",
          U.to_markdown(index=False, floatfmt="+.3f"), "",
          "B1 coefficients by held-out cohort (per unit of the centred feature; log hazard ratio):", "",
          B[SIG + ["lambda"]].to_markdown(floatfmt=".3g"), "",
          "## Decision (A2.3)", "",
          f"- Pooled ΔC (B1 − B0) = {dC:+.4f}, bootstrap 95% CI [{lo:+.4f}, {hi:+.4f}] "
          f"→ {'above 0' if lo > 0 else 'not above 0'}.",
          f"- ΔC > 0 in {pos} of {n_held} held-out cohorts (needs ≥ {int(np.ceil(n_held / 2))}).",
          f"- **B1 {'accepted' if ok else 'not accepted'}.**", "",
          "A 20-resample smoke test of the same code was run once before the declared run (its lower bound was "
          "+0.0001); the decision above is from the declared 2,000-resample run, and nothing was changed between "
          "the two.", ""]
    if ok:
        md += ["By the protocol B1 is now refitted on all development cohorts and frozen with B0; only then is "
               "METABRIC opened once, with the B4 primary hypothesis unchanged.", ""]
    else:
        md += ["By the protocol no expression model is frozen and **METABRIC stays locked**.", ""]
    (REP / "MB_development_2.md").write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
