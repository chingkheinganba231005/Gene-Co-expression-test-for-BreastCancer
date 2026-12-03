// Turns the engine's numbers into things a person can read: percentiles among similar patients and
// how many percentage points each part of the calculation moved the chance.
import type { Analysis } from "./App";
import type { Engine } from "./engine/engine";
import { expit } from "./engine/stats";
import type { Subtype } from "./engine/types";
import { SIGNATURES, SUBTYPE_ONE, SUBTYPE_PLURAL } from "./text";

export interface ReferenceSpec {
  quantiles: Record<string, Record<string, number[]>>;
  patients: Record<string, number>;
}

/** Share (0..1) of development patients of this subtype with a lower centred value. */
export function percentile(ref: ReferenceSpec | undefined, subtype: Subtype, feature: string, centred: number): number | null {
  const q = ref?.quantiles[subtype]?.[feature];
  if (!q || !Number.isFinite(centred)) return null;
  if (centred <= q[0]) return 0;
  if (centred >= q[q.length - 1]) return 1;
  let i = 1;
  while (q[i] < centred) i++;
  const f = q[i] === q[i - 1] ? 0.5 : (centred - q[i - 1]) / (q[i] - q[i - 1]);
  return (i - 1 + f) / (q.length - 1);
}

/** "Higher than 84% of triple-negative tumours" */
export function comparePhrase(p: number, subtype: Subtype): string {
  const pct = Math.round(p * 100);
  if (pct >= 50) return `Higher than ${Math.min(pct, 99)}% of ${SUBTYPE_PLURAL[subtype]}`;
  return `Lower than ${Math.min(100 - pct, 99)}% of ${SUBTYPE_PLURAL[subtype]}`;
}

export function levelWord(p: number): string {
  if (p >= 0.9) return "Very high";
  if (p >= 0.7) return "High";
  if (p > 0.3) return "Typical";
  if (p > 0.1) return "Low";
  return "Very low";
}

export interface Driver {
  key: string;
  title: string;
  points: number; // percentage points this part adds to the chance (negative = lowers it)
  percentile: number | null; // for the gene measurements
  detail: string; // a few plain sentences for when the row is opened
}

const signed = (n: number) => (n > 0 ? `+${n}` : n < 0 ? `−${Math.abs(n)}` : "0");
export const pointsLabel = (n: number) => `${signed(n)} ${Math.abs(n) === 1 ? "point" : "points"}`;

/** The parts of the calculation, each with its effect in percentage points. */
export function drivers(a: Analysis, engine: Engine, ref?: ReferenceSpec): Driver[] {
  const r = a.result;
  if (!r.score || !r.drivers) return [];
  const sub = a.setup.subtype;
  const lp = r.score.lp, p = r.score.p_resistance;
  const effect = (part: number) => Math.round(100 * (p - expit(lp - part)));
  const out: Driver[] = [];
  for (const k of ["prolif", "immune"] as const) {
    const d = r.drivers[k];
    const pts = effect(d);
    const m1 = engine.b.model.c1;
    const cent = m1.centres[r.platform]?.[sub] ?? m1.subtype_centres[sub];
    const pc = percentile(ref, sub, k, (r.features?.[k] ?? NaN) - cent[k]);
    const S = SIGNATURES[k];
    const why = d < 0 ? S.high : S.low;
    const move = Math.abs(pts) < 1
      ? `That's close to ${SUBTYPE_ONE[sub]} on average, so it barely changes the chance.`
      : `Compared with ${SUBTYPE_ONE[sub]} on average, this ${pts < 0 ? "lowers" : "raises"} the chance by about ${Math.abs(pts)} percentage ${Math.abs(pts) === 1 ? "point" : "points"}.`;
    out.push({ key: k, title: S.title, points: pts, percentile: pc, detail: `${why} ${move}\n\nMeasured with ${S.what.charAt(0).toLowerCase()}${S.what.slice(1)}` });
  }
  const cov = engine.b.model.c1.cov_coef;
  if (!a.setup.taxane) {
    const pts = effect(cov.no_taxane);
    out.push({ key: "no_taxane", title: "No taxane planned", points: pts, percentile: null,
      detail: `In the training data, patients whose chemotherapy didn't include a taxane (paclitaxel or docetaxel) more often had cancer left at surgery. This adds about ${pts} percentage points.` });
  }
  if (sub === "HER2+" && !a.setup.antiHer2) {
    const pts = effect(cov.her2_no_antiher2);
    out.push({ key: "no_antiher2", title: "No anti-HER2 drug planned", points: pts, percentile: null,
      detail: `HER2+ patients who didn't get an anti-HER2 drug such as trastuzumab more often had cancer left at surgery in the training data. This adds about ${pts} percentage points.` });
  }
  return out;
}

/** Where every patient of this subtype starts before the genes are looked at (taxane, anti-HER2 given). */
export function baseline(a: Analysis, engine: Engine): { pct: number; detail: string } {
  const sub = a.setup.subtype;
  const pct = Math.round(100 * expit(engine.b.model.c1.subtype_intercepts[sub]));
  const extra = sub === "HER2+" ? " with anti-HER2 drugs" : "";
  return {
    pct,
    detail: `Before looking at this tumour's genes, the chance for an average ${SUBTYPE_ONE[sub].replace(/^an? /, "")} treated with a taxane${extra} is about ${pct}%. That's how often such patients still had cancer at surgery in the training data. The lines below move the number up or down from there.`,
  };
}

/** Module (or signature) position among same-subtype development patients. */
export function modulePercentile(a: Analysis, engine: Engine, ref: ReferenceSpec | undefined, feature: string): number | null {
  const r = a.result;
  const sub = a.setup.subtype;
  const v = r.features?.[feature];
  if (v === undefined) return null;
  const fromC1 = engine.b.model.c1.features.includes(feature);
  const m = fromC1 ? engine.b.model.c1 : engine.b.model.c2;
  const cent = m.centres[r.platform]?.[sub] ?? m.subtype_centres[sub];
  return percentile(ref, sub, feature, v - cent[feature]);
}

export interface Check { name: string; ok: boolean; value: string; limit: string; meaning: string }

/** The three quality checks, as plain rows. */
export function qualityChecks(a: Analysis, engine: Engine): Check[] {
  const r = a.result, g = engine.b.gate;
  const out: Check[] = [];
  if (a.setup.inputType !== "microarray_log2" && Number.isFinite(r.expressed_genes)) {
    out.push({ name: "Genes detected", ok: (r.expressed_genes ?? 0) >= g.min_expressed_genes,
      value: (r.expressed_genes ?? 0).toLocaleString(), limit: `at least ${Math.round(g.min_expressed_genes).toLocaleString()}`,
      meaning: "Genes with a count above zero. Too few usually means a small gene panel or a failed library." });
  } else if (r.withheld === "too few genes measured") {
    out.push({ name: "Genes measured", ok: false, value: "too few", limit: "half of each signature", meaning: r.detail ?? "" });
  }
  if (Number.isFinite(r.ood_d2)) {
    out.push({ name: "Like the training samples", ok: (r.ood_d2 ?? 0) <= g.ood_threshold,
      value: (r.ood_d2 ?? 0).toFixed(1), limit: `up to ${g.ood_threshold.toFixed(1)}`,
      meaning: "How far the sample's programme levels are from training samples of the same subtype and platform. Larger is more unusual." });
  }
  if (Number.isFinite(r.coherence_median)) {
    const thr = g.coherence_threshold[r.platform] ?? Math.min(...Object.values(g.coherence_threshold));
    out.push({ name: "Gene patterns intact", ok: (r.coherence_median ?? 0) >= thr,
      value: (r.coherence_median ?? 0).toFixed(3), limit: `at least ${thr.toFixed(3)}`,
      meaning: "Whether genes that normally move together still do. Degraded RNA breaks these patterns." });
  }
  return out;
}
