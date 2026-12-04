// Turns the engine's numbers into things a person can read: percentiles among similar patients and
// how many percentage points each part of the calculation moved the chance.
import type { Analysis } from "./App";
import type { Engine } from "./engine/engine";
import { expit } from "./engine/stats";
import type { Subtype } from "./engine/types";
import { HER2_ONLY, SIGNATURES, SUBTYPE_ONE, SUBTYPE_PLURAL, TREATMENT, type Signature } from "./text";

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
  const m = engine.b.model.score;
  const cent = m.centres[r.platform]?.[sub] ?? m.subtype_centres[sub];
  const out: Driver[] = [];
  for (const k of Object.keys(r.drivers) as Signature[]) {
    const d = r.drivers[k];
    const pts = effect(d);
    const pc = percentile(ref, sub, k, (r.features?.[k] ?? NaN) - cent[k]);
    const S = SIGNATURES[k];
    const why = d < 0 ? S.high : S.low;
    const move = Math.abs(pts) < 1
      ? `That's close to ${SUBTYPE_ONE[sub]} on average, so it barely changes the chance.`
      : `Compared with ${SUBTYPE_ONE[sub]} on average, this ${pts < 0 ? "lowers" : "raises"} the chance by about ${Math.abs(pts)} percentage ${Math.abs(pts) === 1 ? "point" : "points"}.`;
    out.push({ key: k, title: S.title, points: pts, percentile: pc, detail: `${why} ${move}\n\nMeasured with ${S.what.charAt(0).toLowerCase()}${S.what.slice(1)}` });
  }
  for (const [k, w] of Object.entries(r.covariates ?? {})) {
    const pts = effect(w);
    const T = TREATMENT[k];
    if (!T) continue;
    out.push({ key: k, title: T.title, points: pts, percentile: null,
      detail: `${T.detail} This ${pts < 0 ? "lowers" : "raises"} the chance by about ${Math.abs(pts)} percentage ${Math.abs(pts) === 1 ? "point" : "points"}. It reflects the patients in the training studies and isn't advice on which drugs to use.` });
  }
  return out;
}

/** Where every patient of this subtype starts before the genes are looked at (taxane; trastuzumab if HER2+). */
export function baseline(a: Analysis, engine: Engine): { pct: number; detail: string } {
  const sub = a.setup.subtype;
  const pct = Math.round(100 * expit(engine.b.model.score.subtype_intercepts[sub]));
  const extra = sub === "HER2+" ? " and trastuzumab" : "";
  return {
    pct,
    detail: `Before looking at this tumour's genes, the chance for an average ${SUBTYPE_ONE[sub].replace(/^an? /, "")} treated with a taxane${extra} is about ${pct}%. That's how often such patients still had cancer at surgery in the training data. The lines below move the number up or down from there.`,
  };
}

/** Signature or programme position among same-subtype development patients. */
export function modulePercentile(a: Analysis, engine: Engine, ref: ReferenceSpec | undefined, feature: string): number | null {
  const r = a.result;
  const sub = a.setup.subtype;
  const v = r.features?.[feature];
  if (v === undefined) return null;
  const mv = engine.b.model.modules;
  const isModule = feature in mv.gene_sets;
  const m = isModule ? mv : engine.b.model.score;
  const cent = m.centres[r.platform]?.[sub] ?? m.subtype_centres[sub];
  return percentile(ref, sub, feature, v - cent[feature]);
}

/** Signatures that apply to this subtype (HER2 amplification and estrogen signalling only for HER2+). */
export const signaturesFor = (sub: string): Signature[] =>
  (Object.keys(SIGNATURES) as Signature[]).filter((k) => sub === "HER2+" || !HER2_ONLY.includes(k));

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
