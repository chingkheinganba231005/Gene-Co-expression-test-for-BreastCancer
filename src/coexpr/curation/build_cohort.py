"""O2: download, integrity-check and curate the studies listed in a registry YAML.

Outputs (under data/):
  raw/<GSE>/...                       downloaded files (git-ignored)
  curation/manifest_<model>.tsv       one row per file: url, bytes, sha256, checks
  curation/samples_<model>.tsv        one row per GEO sample: metadata, label, include, reason
  processed/counts_original/<GSE>.parquet   genes x included samples, original gene IDs

Usage:
    python -m coexpr.curation.build_cohort --registry config/model_a_studies.yaml
"""
from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import yaml

from .geo_search import _get, fetch_matrix_header, series_dir

ROOT = Path(__file__).resolve().parents[3]
DATA = ROOT / "data"


# ---------------------------------------------------------------- download + checksum
def download(gse: str, fname: str, url: str | None = None) -> tuple[Path, dict]:
    url = url or f"{series_dir(gse)}/suppl/{fname}"
    dest = DATA / "raw" / gse / fname
    dest.parent.mkdir(parents=True, exist_ok=True)
    head = requests.head(url, timeout=60)
    expected = int(head.headers.get("Content-Length", -1))
    if not (dest.exists() and dest.stat().st_size == expected):
        with _get(url, stream=True) as r, open(dest, "wb") as fh:
            r.raise_for_status()
            for chunk in r.iter_content(1 << 20):
                fh.write(chunk)
    size = dest.stat().st_size
    sha = hashlib.sha256(dest.read_bytes()).hexdigest()
    return dest, {"gse": gse, "file": fname, "url": url, "bytes": size,
                  "expected_bytes": expected, "size_ok": size == expected, "sha256": sha}


# ---------------------------------------------------------------- sample metadata
def sample_table(gse: str) -> pd.DataFrame:
    lines, err = fetch_matrix_header(gse)
    if err:
        raise RuntimeError(f"{gse}: {err}")
    cols: dict[str, list[str]] = {}
    for line in lines:
        key, *cells = line.split("\t")
        cells = [c.strip('"') for c in cells]
        if key == "!Sample_geo_accession":
            cols["gsm"] = cells
        elif key == "!Sample_title":
            cols["sample_title"] = cells
        elif key == "!Sample_description" and "description" not in cols:
            cols["description"] = [re.sub(r"^library name:\s*", "", c, flags=re.I) for c in cells]
        elif key.startswith("!Sample_characteristics"):
            for i, c in enumerate(cells):
                if ":" in c:
                    k, v = c.split(":", 1)
                    cols.setdefault(k.strip().lower(), [""] * len(cells))[i] = v.strip()
    return pd.DataFrame(cols)


# ---------------------------------------------------------------- counts parsing
def read_counts(path: Path, gene_id_field: str | None = None) -> pd.DataFrame:
    df = pd.read_csv(path, sep=None, engine="python", index_col=0)  # sniff separator
    if gene_id_field:  # e.g. an 'Identifier' column holding Ensembl URLs
        df.index = df[gene_id_field].astype(str).str.extract(r"(ENSG\d+)", expand=False)
    df.index = df.index.astype(str)
    # drop annotation columns (non-numeric), e.g. gene symbol / length columns
    numeric = df.apply(pd.to_numeric, errors="coerce")
    keep = numeric.notna().mean() > 0.99
    return numeric.loc[:, keep]


def _norm(s: str) -> str:
    s = str(s).strip().strip('"')
    s = re.sub(r"^X(?=\d)", "", s)            # R prefixes 'X' to names starting with a digit
    return re.sub(r"[^A-Za-z0-9]", "", s).lower()


def match_columns(counts: pd.DataFrame, meta: pd.DataFrame,
                  id_regex: str | None = None) -> dict[str, str]:
    """Map count-matrix column -> GSM using any metadata field that matches uniquely.

    Only exact (normalized) matches are accepted; near-misses are never guessed.
    `id_regex` (registry option) derives an extra ID from sample titles, e.g. '^(\\d+)_RNAseq$'.
    """
    meta = meta.copy()
    if id_regex:
        meta["_derived_id"] = meta["sample_title"].str.extract(id_regex, expand=False)
    best: dict[str, str] = {}
    for field in meta.columns:
        lookup: dict[str, list[str]] = {}
        for gsm, v in zip(meta["gsm"], meta[field]):
            if pd.notna(v) and str(v):
                lookup.setdefault(_norm(v), []).append(gsm)
        m = {c: lookup[_norm(c)][0] for c in counts.columns
             if _norm(c) in lookup and len(lookup[_norm(c)]) == 1}
        if len(m) > len(best):
            best = m
    return best


def integrity(counts: pd.DataFrame) -> dict:
    vals = counts.to_numpy(dtype=float)
    finite = np.isfinite(vals)
    return {
        "n_genes": counts.shape[0], "n_columns": counts.shape[1],
        "all_finite": bool(finite.all()),
        "non_negative": bool((vals[finite] >= 0).all()),
        "integer_fraction": float(np.mean(np.isclose(vals[finite], np.round(vals[finite])))),
        "duplicate_genes": int(counts.index.duplicated().sum()),
        "duplicate_columns": int(pd.Index(counts.columns).duplicated().sum()),
        "zero_columns": int((counts.sum(axis=0) == 0).sum()),
        "min_library_size": float(counts.sum(axis=0).min()),
        "median_library_size": float(counts.sum(axis=0).median()),
    }


# ---------------------------------------------------------------- clinical harmonization
CLINICAL_FIELDS = ["subtype", "hr", "her2", "regimen", "anti_her2", "preservation", "library_prep"]


def apply_clinical(s: pd.DataFrame, cfg: dict, gse: str, log: list[dict]) -> pd.DataFrame:
    """Each clinical field is {fixed: value} or {field: <GEO characteristic>, map: {...}}.

    Values without a mapping become 'unknown' and are logged; nothing is imputed.
    """
    spec = cfg.get("clinical", {})
    original = s.copy()  # map from untouched GEO fields (a derived column may share a raw field's name)
    for name, fields in (cfg.get("derived") or {}).items():  # e.g. _receptors = "ER/PR/HER2"
        original[name] = original[fields].astype(str).agg("/".join, axis=1) \
            if all(f in original for f in fields) else ""
    for name in CLINICAL_FIELDS:
        rule = spec.get(name)
        if rule is None:
            s[name] = "unknown"
        elif "fixed" in rule:
            s[name] = str(rule["fixed"])
        else:
            raw = original[rule["field"]] if rule["field"] in original else pd.Series("", index=s.index)
            mapped = raw.map({str(k): str(v) for k, v in rule["map"].items()})
            for val in sorted(set(raw[mapped.isna()])):
                log.append({"gse": gse, "field": name, "source_field": rule["field"],
                            "unmapped_value": val, "n": int((raw == val).sum())})
            s[name] = mapped.fillna("unknown")
    return s


# ---------------------------------------------------------------- curation
def curate(gse: str, cfg: dict, meta: pd.DataFrame, col2gsm: dict[str, str],
           clinical_log: list[dict]) -> pd.DataFrame:
    s = meta.copy()
    s.insert(0, "gse", gse)
    gsm2col = {v: k for k, v in col2gsm.items()}
    s["count_column"] = s["gsm"].map(gsm2col)
    s["label"] = s[cfg["label_field"]].map(cfg["label_map"]) if cfg["label_field"] in s else np.nan
    s["patient"] = s[cfg.get("patient_field", "sample_title")] if cfg.get(
        "patient_field", "sample_title") in s else s["sample_title"]
    s["batch_within_study"] = s[cfg["batch_field"]] if cfg.get("batch_field") in s else ""
    s = apply_clinical(s, cfg, gse, clinical_log)
    s["include"], s["reason"] = True, ""

    def drop(mask, reason):
        m = mask & s["include"]
        s.loc[m, "include"], s.loc[m, "reason"] = False, reason

    for field, value in (cfg.get("sample_filter") or {}).items():
        reason = "QC_FAIL_AUTHOR" if field == "qc status" else "WRONG_TIMEPOINT"
        drop(s[field] != value, reason)
    drop(s["regimen"].isin(cfg.get("regimen_exclude", [])), "WRONG_TREATMENT")
    drop(s["count_column"].isna(), "NO_RAW (no matching count column)")
    drop(s["label"].isna(), "NO_OUTCOME")
    # provisional replicate flag among still-included samples only (excluded timepoints must not
    # shadow a valid sample); the final choice (largest library) is made in qc.py
    inc = s["include"]
    drop(inc & s[inc].duplicated("patient", keep="first").reindex(s.index, fill_value=False),
         "REPLICATE")
    return s


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", default="config/model_a_studies.yaml")
    args = ap.parse_args()
    reg = yaml.safe_load(open(ROOT / args.registry))
    model = reg["model"]
    manifest, samples, clinical_log = [], [], []
    meta_dir = DATA / "curation" / "metadata_raw"
    meta_dir.mkdir(parents=True, exist_ok=True)
    out_counts = DATA / "processed" / "counts_original"
    out_counts.mkdir(parents=True, exist_ok=True)

    for gse, cfg in reg["studies"].items():
        if cfg.get("counts_type") not in ("raw_counts", "expected_counts", "log2_processed"):
            print(f"{gse}: skipped ({cfg.get('counts_type')})")
            continue
        path, rec = download(gse, cfg["counts_file"], cfg.get("counts_url"))
        counts = read_counts(path, cfg.get("gene_id_field"))
        meta = sample_table(gse)
        meta.to_csv(meta_dir / f"{gse}.tsv", sep="\t", index=False)  # full GEO annotations, for audit
        col2gsm = match_columns(counts, meta, cfg.get("id_regex"))
        rec.update(integrity(counts[list(col2gsm)] if col2gsm else counts))
        rec["columns_matched"] = len(col2gsm)
        rec["unmatched_columns"] = ";".join(c for c in counts.columns if c not in col2gsm)[:300]
        rec["counts_type"] = cfg["counts_type"]
        rec["missing_gene_ids"] = int((counts.index == "nan").sum())
        if cfg["counts_type"] in ("raw_counts", "expected_counts"):
            # expected counts (RSEM/salmon) are fractional by design and are rounded before DESeq2
            need_int = cfg["counts_type"] == "raw_counts"
            rec["integrity_ok"] = bool(rec["size_ok"] and rec["all_finite"] and rec["non_negative"]
                                       and (rec["integer_fraction"] > 0.999 or not need_int)
                                       and rec["duplicate_columns"] == 0 and len(col2gsm) > 0)
        else:
            rec["integrity_ok"] = bool(rec["size_ok"] and rec["all_finite"])
        manifest.append(rec)

        s = curate(gse, cfg, meta, col2gsm, clinical_log)
        s["role"] = cfg["role"]
        if not rec["integrity_ok"]:
            s.loc[s.include, ["include", "reason"]] = [False, "INTEGRITY"]
        samples.append(s)
        inc = s[s.include]
        # save every matched sample (inclusion is decided by the sample table, not by the file):
        # replicate choice and the quarantine stress-test set need excluded samples too
        matched = s[s.count_column.notna()]
        counts.loc[:, matched["count_column"]].set_axis(matched["gsm"], axis=1).to_parquet(
            out_counts / f"{gse}.parquet")
        print(f"{gse}: integrity_ok={rec['integrity_ok']} genes={rec['n_genes']} "
              f"cols={rec['n_columns']} matched={rec['columns_matched']} "
              f"included={len(inc)} (resistant={int(inc.label.sum())}, sensitive={int((inc.label == 0).sum())})")

    pd.DataFrame(manifest).to_csv(DATA / "curation" / f"manifest_{model}.tsv", sep="\t", index=False)
    core = ["gse", "gsm", "sample_title", "patient", "role", "label", *CLINICAL_FIELDS,
            "batch_within_study", "count_column", "include", "reason"]
    pd.DataFrame(clinical_log, columns=["gse", "field", "source_field", "unmapped_value", "n"]).to_csv(
        DATA / "curation" / f"clinical_unmapped_{model}.tsv", sep="\t", index=False)
    allm = pd.concat(samples, ignore_index=True)
    allm[core].to_csv(DATA / "curation" / f"samples_{model}.tsv", sep="\t", index=False)
    print(allm.groupby(["gse", "include", "reason"]).size().to_string())


if __name__ == "__main__":
    main()
