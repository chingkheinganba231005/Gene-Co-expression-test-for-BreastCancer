"""Apply the pre-declared O5 Amendment 1 rule: original vs subtype-centered networks.

Adopt centered iff BOTH (a) median over final modules of median cross-fold containment is
higher AND (b) SD of module counts across the 4 LODO folds is lower.
Writes data/curation/network_protocol_A.txt and docs/reports/O5_amendment1.md.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]


def metrics(d: Path) -> dict:
    fin = pd.read_csv(d / "all/result/modules.tsv", sep="\t").set_index("ensembl_gene_id").module
    folds = sorted(p for p in d.glob("lodo_*") if (p / "result/modules.tsv").exists())
    counts, cont = [], {}
    for f in folds:
        m = pd.read_csv(f / "result/modules.tsv", sep="\t").set_index("ensembl_gene_id").module
        counts.append(len(set(m) - {0}))
        sh = fin.index.intersection(m.index)
        ct = pd.crosstab(fin[sh], m[sh])
        cont[f.name] = (ct.drop(columns=0, errors="ignore").max(axis=1) / ct.sum(axis=1)).drop(index=0, errors="ignore")
    c = pd.DataFrame(cont)
    return {"final_modules": len(set(fin) - {0}), "final_grey": int((fin == 0).sum()),
            "fold_module_counts": counts, "sd_module_counts": float(np.std(counts, ddof=1)),
            "median_containment": float(c.median(axis=1).median()),
            "min_fold_median_containment": float(c.median(axis=0).min())}


def main() -> None:
    a = metrics(ROOT / "data/processed/o5")
    b = metrics(ROOT / "data/processed/o5_centered")
    crit_a = b["median_containment"] > a["median_containment"]
    crit_b = b["sd_module_counts"] < a["sd_module_counts"]
    choice = "subtype_centered" if (crit_a and crit_b) else "original"
    (ROOT / "data/curation/network_protocol_A.txt").write_text(choice + "\n")
    tab = pd.DataFrame({"original": a, "subtype_centered": b}).T
    out = ROOT / "docs/reports/O5_amendment1.md"
    out.write_text(f"""# O5 Amendment 1 — original vs subtype-centered networks

Rule (pre-declared in docs/O5_network_protocol.md): adopt subtype-centered iff
(a) higher median cross-fold containment AND (b) lower SD of module counts across LODO folds.

{tab.to_markdown()}

(a) containment higher: **{crit_a}**; (b) module-count SD lower: **{crit_b}**
→ **Decision: `{choice}`**
""")
    print(out.read_text())


if __name__ == "__main__":
    main()
