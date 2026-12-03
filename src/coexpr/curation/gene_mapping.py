"""O3: map every study's gene identifiers to Ensembl gene IDs (unversioned, pinned release).

Symbols:  current HGNC symbol -> Ensembl gene_name -> HGNC previous symbol -> HGNC alias,
          with case-insensitive and Excel-date-mangling ('1-Mar' -> MARCH1) repair.
          plus repairs for R name mangling (MT.CO3 -> MT-CO3), NCBI LOC<id> placeholders and
          R make.unique duplicates (GENE.1).
Ensembl:  strip version -> present in pinned release? -> else Ensembl stable-ID history
          (REST archive; responses cached in data/reference for reproducibility).

A mapping is accepted only when it resolves to exactly one Ensembl gene. Many-to-one:
a direct mapping wins over rescued features ('redundant', not summed); rescued-only
collisions are summed on the linear scale ('collapsed'). Ambiguous inputs are dropped.
Every input feature appears in the audit table with its status; nothing is dropped silently.

Usage:
    python -m coexpr.curation.gene_mapping --registry config/model_a_studies.yaml
"""
from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import yaml

ROOT = Path(__file__).resolve().parents[3]
REF = ROOT / "data" / "reference"
ENSEMBL_RELEASE = 116
PRIMARY = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
MONTHS = {"mar": "MARCH", "sep": "SEPT", "dec": "DEC", "oct": "OCT", "apr": "APR", "nov": "NOV"}


class GeneMapper:
    def __init__(self) -> None:
        hg = pd.read_csv(REF / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
        hg = hg[hg.status == "Approved"]
        ens = pd.read_csv(REF / f"ensembl{ENSEMBL_RELEASE}_genes.tsv", sep="\t", dtype=str).fillna("")
        self.ens_ids = set(ens.gene_id)
        self.ens_primary = set(ens.gene_id[ens.seqname.isin(PRIMARY)])

        def add(index: dict, key: str, gid: str) -> None:
            if key and gid:
                index.setdefault(key, set()).add(gid)

        self.current, self.ens_name, self.prev, self.alias = {}, {}, {}, {}
        for r in hg.itertuples():
            gid = r.ensembl_gene_id if isinstance(r.ensembl_gene_id, str) else ""
            add(self.current, r.symbol, gid)
            for col, idx in (("prev_symbol", self.prev), ("alias_symbol", self.alias)):
                v = getattr(r, col)
                if isinstance(v, str):
                    for s in v.split("|"):
                        add(idx, s.strip(), gid)
        # Ensembl gene names; prefer primary-assembly genes when a name has several IDs
        for r in ens.itertuples():
            add(self.ens_name, r.gene_name, r.gene_id)
        for k, v in self.ens_name.items():
            prim = v & self.ens_primary
            if prim:
                self.ens_name[k] = prim
        self.entrez: dict[str, set] = {}
        e = pd.read_csv(REF / "ncbi_gene2ensembl_human.tsv", sep="\t", dtype=str)
        for a, b in zip(e.entrez_id, e.ensembl_gene_id):
            self.entrez.setdefault(a, set()).add(b)
        self.archive_cache_path = REF / f"ensembl{ENSEMBL_RELEASE}_archive_cache.json"
        self.archive_cache: dict[str, dict | None] = (
            json.loads(self.archive_cache_path.read_text()) if self.archive_cache_path.exists() else {})
        self._upper = {}
        for name, idx in (("current", self.current), ("ens_name", self.ens_name),
                          ("prev", self.prev), ("alias", self.alias)):
            up: dict[str, set] = {}
            for k, v in idx.items():
                up.setdefault(k.upper(), set()).update(v)
            self._upper[name] = up

    # ------------------------------------------------------------------ symbols
    def _lookup(self, sym: str) -> tuple[str | None, str, str]:
        tiers = (("current", self.current), ("ens_name", self.ens_name),
                 ("prev", self.prev), ("alias", self.alias))
        for case_label, transform in (("", lambda s: s), ("_ci", str.upper)):
            for name, idx in tiers:
                hits = (idx if not case_label else self._upper[name]).get(transform(sym))
                if hits:
                    hits = hits & self.ens_ids if hits & self.ens_ids else hits
                    if len(hits) == 1:
                        gid = next(iter(hits))
                        if gid not in self.ens_ids:
                            return None, f"{name}{case_label}", f"HGNC Ensembl ID {gid} not in release"
                        return gid, f"{name}{case_label}", ""
                    return None, f"{name}{case_label}", "ambiguous: " + ",".join(sorted(hits))
        return None, "", "not found"

    def map_symbol(self, raw: str) -> tuple[str | None, str, str]:
        sym = str(raw).strip()
        gid, method, note = self._lookup(sym)
        if gid or note.startswith("ambiguous"):
            return gid, method, note
        m = re.fullmatch(r"(\d{1,2})-([A-Za-z]{3})|([A-Za-z]{3})-(\d{1,2})", sym)
        if m:  # Excel date mangling, e.g. 1-Mar -> MARCH1, Sep-2 -> SEPT2
            day, mon = (m.group(1), m.group(2)) if m.group(1) else (m.group(4), m.group(3))
            if mon.lower() in MONTHS:
                g2, m2, n2 = self._lookup(f"{MONTHS[mon.lower()]}{int(day)}")
                return g2, f"excel_date>{m2}", n2
        if "." in sym:  # R make.names turns '-' into '.', e.g. MT.CO3 -> MT-CO3, RNU4.2 -> RNU4-2
            g2, m2, n2 = self._lookup(sym.replace(".", "-"))
            if g2 or n2.startswith("ambiguous"):
                return g2, f"dot_to_dash>{m2}", n2
        m = re.fullmatch(r"LOC(\d+)", sym)
        if m and m.group(1) in self.entrez:  # NCBI placeholder symbol -> Entrez -> Ensembl
            hits = self.entrez[m.group(1)] & self.ens_ids
            if len(hits) == 1:
                return next(iter(hits)), "entrez_loc", ""
            if hits:
                return None, "entrez_loc", "ambiguous: " + ",".join(sorted(hits))
        base = re.sub(r"\.\d+$", "", sym)  # R make.unique duplicate, e.g. GENE.1
        if base != sym:
            g2, m2, n2 = self._lookup(base)
            if g2:
                return g2, f"strip_suffix>{m2}", n2
        return None, "", note

    # ------------------------------------------------------------------ Ensembl IDs
    def map_entrez_ids(self, ids: list[str]) -> dict[str, tuple[str | None, str, str]]:
        """NCBI GeneID -> Ensembl via NCBI gene2ensembl; unique current Ensembl gene only."""
        out = {}
        for raw in ids:
            hits = self.entrez.get(str(raw).strip(), set())
            cur = hits & self.ens_ids
            if len(cur) == 1:
                out[raw] = (next(iter(cur)), "entrez_current", "")
            elif len(cur) > 1:
                out[raw] = (None, "entrez", "ambiguous: " + ",".join(sorted(cur)))
            elif hits:
                out[raw] = (None, "entrez", "Ensembl IDs not in release: " + ",".join(sorted(hits))[:80])
            else:
                out[raw] = (None, "entrez", "no Ensembl link in gene2ensembl")
        return out

    def map_ensembl_ids(self, ids: list[str]) -> dict[str, tuple[str | None, str, str]]:
        out, retired = {}, []
        for raw in ids:
            gid = re.sub(r"\.\d+(_PAR_Y)?$", "", str(raw).strip())
            if raw.endswith("_PAR_Y"):
                out[raw] = (None, "par_y", "PAR_Y duplicate of X-linked gene")
            elif gid in self.ens_ids:
                note = "" if gid in self.ens_primary else "non-primary assembly"
                out[raw] = (gid, "ensembl_current", note)
            else:
                retired.append((raw, gid))
        todo = [g for _, g in retired if g not in self.archive_cache]
        for i in range(0, len(todo), 500):  # Ensembl stable-ID history (cached)
            chunk = todo[i:i + 500]
            for attempt in range(5):
                try:
                    r = requests.post("https://rest.ensembl.org/archive/id", json={"id": chunk},
                                      headers={"Content-Type": "application/json",
                                               "Accept": "application/json"}, timeout=120)
                    r.raise_for_status()
                    break
                except requests.RequestException:
                    if attempt == 4:
                        raise
                    time.sleep(2 ** attempt + 1)
            got = {h["id"]: h for h in r.json()}
            for g in chunk:
                self.archive_cache[g] = got.get(g)
            time.sleep(0.5)
        if todo:
            self.archive_cache_path.write_text(json.dumps(self.archive_cache))
        for raw, gid in retired:
            h = self.archive_cache.get(gid)
            if h is None:
                out[raw] = (None, "ensembl_history", "unknown ID")
                continue
            repl = {p["stable_id"] for p in (h.get("possible_replacement") or [])
                    if p.get("stable_id", "").startswith("ENSG")} & self.ens_ids
            if len(repl) == 1:
                out[raw] = (next(iter(repl)), "ensembl_history", f"retired in {h.get('release')}")
            elif repl:
                out[raw] = (None, "ensembl_history", "ambiguous: " + ",".join(sorted(repl)))
            else:
                out[raw] = (None, "ensembl_history", f"retired in {h.get('release')}, no replacement")
        return out


def harmonize(counts: pd.DataFrame, mapper: GeneMapper) -> tuple[pd.DataFrame, pd.DataFrame]:
    ids = list(counts.index)
    is_ens = sum(str(i).startswith("ENSG") for i in ids) > 0.5 * len(ids)
    is_entrez = sum(str(i).isdigit() for i in ids) > 0.9 * len(ids)
    if is_entrez:
        res = mapper.map_entrez_ids(ids)
    elif is_ens:
        res = mapper.map_ensembl_ids(ids)
        if any(not str(i).startswith("ENSG") for i in ids):  # e.g. spike-ins, __no_feature rows
            for i in ids:
                if not str(i).startswith("ENSG"):
                    res[i] = (None, "non_gene_row", "not an Ensembl gene ID")
    else:
        res = {i: mapper.map_symbol(i) for i in ids}
    audit = pd.DataFrame(
        [(i, *res[i]) for i in ids], columns=["input_id", "ensembl_gene_id", "method", "note"])
    # Precedence rule for many-to-one collisions:
    #   a DIRECT mapping (current Ensembl ID / current HGNC symbol) always wins; a rescued
    #   feature (retired ID, previous symbol, alias, LOC, repaired name) that lands on a gene
    #   already measured directly is a distinct locus in the source annotation and is logged
    #   as 'redundant' instead of being summed in. Collisions among rescued features only
    #   (e.g. several retired IDs merged into one current gene) are summed ('collapsed').
    direct = audit.method.isin(["ensembl_current", "entrez_current", "current", "current_ci"])
    direct_targets = set(audit.loc[direct & audit.ensembl_gene_id.notna(), "ensembl_gene_id"])
    redundant = ~direct & audit.ensembl_gene_id.isin(direct_targets)
    audit["redundant_with"] = None
    audit.loc[redundant, "redundant_with"] = audit.loc[redundant, "ensembl_gene_id"]
    audit.loc[redundant, "ensembl_gene_id"] = None
    audit["input_type"] = "entrez" if is_entrez else ("ensembl" if is_ens else "symbol")
    audit["total_counts"] = counts.sum(axis=1).to_numpy()
    dup = audit.ensembl_gene_id.notna() & audit.ensembl_gene_id.duplicated(keep=False)
    audit["status"] = "mapped"
    audit.loc[dup, "status"] = "collapsed"
    audit.loc[audit.ensembl_gene_id.isna() & audit.note.str.startswith("ambiguous"), "status"] = "ambiguous"
    audit.loc[audit.redundant_with.notna(), "status"] = "redundant"
    audit.loc[audit.ensembl_gene_id.isna() & (audit.status == "mapped"), "status"] = "unmapped"
    ok = audit.ensembl_gene_id.notna().to_numpy()
    mapped = counts.loc[ok].groupby(audit.ensembl_gene_id[ok].to_numpy()).sum()
    mapped.index.name = "ensembl_gene_id"
    return mapped, audit


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", default="config/model_a_studies.yaml")
    args = ap.parse_args()
    reg = yaml.safe_load(open(ROOT / args.registry))
    mapper = GeneMapper()
    src = ROOT / "data" / "processed" / "counts_original"
    dst = ROOT / "data" / "processed" / "counts_ensembl"
    aud_dir = ROOT / "data" / "curation" / "gene_mapping"
    dst.mkdir(parents=True, exist_ok=True)
    aud_dir.mkdir(parents=True, exist_ok=True)
    summary = []
    for gse in reg["studies"]:
        f = src / f"{gse}.parquet"
        if not f.exists():
            continue
        counts = pd.read_parquet(f)
        if reg["studies"][gse]["counts_type"] == "log2_processed":
            counts = 2 ** counts  # sums of collapsed features must happen on the linear scale
        mapped, audit = harmonize(counts, mapper)
        if reg["studies"][gse]["counts_type"] == "log2_processed":
            mapped = np.log2(mapped)
        mapped.to_parquet(dst / f"{gse}.parquet")
        audit.to_csv(aud_dir / f"{gse}_audit.tsv", sep="\t", index=False)
        tot = audit.total_counts.sum()
        lin = 2 ** mapped if reg["studies"][gse]["counts_type"] == "log2_processed" else mapped
        mapped_rows_total = audit.loc[audit.ensembl_gene_id.notna(), "total_counts"].sum()
        row = {"gse": gse, "input_type": audit.input_type.iloc[0], "input_features": len(audit),
               **audit.status.value_counts().to_dict(),
               "output_genes": len(mapped),
               "pct_counts_unassigned": round(100 * audit.loc[audit.ensembl_gene_id.isna(),
                                                              "total_counts"].sum() / tot, 3),
               # harmonized matrix must carry exactly the signal of the rows that were mapped
               "counts_conserved": bool(abs(lin.to_numpy().sum() - mapped_rows_total)
                                        < 1e-6 * tot)}
        summary.append(row)
        print(row, flush=True)
    s = pd.DataFrame(summary).fillna(0)
    s.to_csv(aud_dir / "summary.tsv", sep="\t", index=False)
    print(s.to_string())


if __name__ == "__main__":
    main()
