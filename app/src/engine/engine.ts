// Single-patient Model A v2 engine: a faithful port of coexpr.app.reference (Python).
// Quality gate = frozen v1 gate; score = Model A v2; module view = stable network-v2 programmes.
// Everything runs on the user's device; nothing is pooled across patients.
import { expit, interp, median, rankAverage, searchsortedRight } from "./stats";
import type { Bundle, Clinical, MarkerResult, PatientOptions, Regimen, RelapseResult, Result, Subtype } from "./types";

const Z = 1.96;

/** coexpr.phase3.scorer.covariates */
export function covariates(subtype: Subtype, r: Regimen): Record<string, number> {
  const h = subtype === "HER2+";
  return {
    no_taxane: r.taxane ? 0 : 1,
    her2_no_antiher2: h && r.antiHer2 === "none" ? 1 : 0,
    platinum: r.platinum ? 1 : 0,
    immunotherapy: r.immunotherapy ? 1 : 0,
    her2_dual: h && r.antiHer2 === "dual" ? 1 : 0,
    her2_tdm1: h && r.antiHer2 === "tdm1" ? 1 : 0,
  };
}

export class Engine {
  readonly n: number;
  private index = new Map<string, number>();

  constructor(readonly b: Bundle) {
    this.n = b.universe.ensembl.length;
    b.universe.ensembl.forEach((g, i) => this.index.set(g, i));
  }

  idx(g: string): number {
    const i = this.index.get(g);
    if (i === undefined) throw new Error(`gene ${g} not in universe`);
    return i;
  }

  platformKey(p: string): string {
    return this.b.model.platform_alias[p] ?? p;
  }

  /**
   * values: one value per universe index (NaN = not measured).
   * inputMin: for rnaseq_log2, the minimum over ALL input rows (incl. genes outside the universe).
   */
  run(values: Float64Array, opt: PatientOptions, inputMin?: number): Result {
    const plat = this.platformKey(opt.platform);
    const isArray = opt.inputType === "microarray_log2";
    let R: Float64Array; // ranks in (0, 1] on the universe; NaN where absent (microarray)
    let F: Record<string, number>;
    let expressed = NaN;
    if (isArray) {
      R = this.arrayRanks(values);
      try {
        F = this.arrayFeatures(values);
      } catch (e) {
        return { withheld: "too few genes measured", detail: (e as Error).message, platform: plat };
      }
    } else {
      const counts = opt.inputType === "rnaseq_log2" ? this.log2ToCounts(values, inputMin) : values;
      const c = new Float64Array(this.n);
      for (let i = 0; i < this.n; i++) c[i] = Number.isNaN(counts[i]) ? 0 : counts[i];
      expressed = c.reduce((s, v) => s + (v > 0 ? 1 : 0), 0);
      R = this.rnaseqRanks(c);
      F = this.rnaseqFeatures(R);
    }
    const coh = this.coherence(R);
    const cohMed = median(Object.values(coh));
    // gate
    const g = this.b.gate;
    const f = g.features.map((k) => F[k]);
    const c = g.centres[plat]?.[opt.subtype] ?? g.subtype_centres[opt.subtype];
    const z = f.map((v, i) => v - c[i]);
    let d2 = 0;
    for (let i = 0; i < z.length; i++) for (let j = 0; j < z.length; j++) d2 += z[i] * g.precision[i][j] * z[j];
    const cohThr = g.coherence_threshold[plat] ?? Math.min(...Object.values(g.coherence_threshold));
    let withheld: string | null = null;
    if (!isArray && expressed < g.min_expressed_genes) withheld = "too few genes detected";
    else if (d2 > g.ood_threshold) withheld = "unlike the training samples";
    else if (cohMed < cohThr) withheld = "module structure lost";

    // score (Model A v2)
    const m = this.b.model.score;
    const cent = m.centres[plat]?.[opt.subtype] ?? m.subtype_centres[opt.subtype];
    const drivers: Record<string, number> = {};
    let core = 0;
    for (const [name, w] of Object.entries(m.coef)) {
      const [base, only] = name.split("|");
      if (only && opt.subtype !== only) continue;
      drivers[base] = w * (F[base] - cent[base]);
      core += drivers[base];
    }
    const cov = covariates(opt.subtype, opt.regimen);
    const covParts: Record<string, number> = {};
    let covSum = 0;
    for (const [k, w] of Object.entries(m.cov_coef)) {
      covSum += w * (cov[k] ?? 0);
      if (cov[k]) covParts[k] = w * cov[k];
    }
    core += covSum;
    const lp = m.subtype_intercepts[opt.subtype] + core;
    const ref = m.training_core[opt.subtype];
    const score = {
      lp,
      p_resistance: expit(lp),
      p_site_low: expit(lp - Z * m.tau),
      p_site_high: expit(lp + Z * m.tau),
      percentile_in_subtype: searchsortedRight(ref, core) / ref.length,
      platform_centre: m.centres[plat]?.[opt.subtype] ? "platform" : "subtype (platform not in training)",
    };
    // module view (network v2, background)
    const mv = this.b.model.modules;
    const centM = mv.centres[plat]?.[opt.subtype] ?? mv.subtype_centres[opt.subtype];
    const modules: Record<string, number> = {};
    for (const k of Object.keys(mv.gene_sets)) modules[k] = (F[k] - centM[k]) / mv.sd[k];

    return {
      withheld,
      platform: plat,
      features: F,
      coherence: coh,
      coherence_median: cohMed,
      expressed_genes: expressed,
      ood_d2: d2,
      score,
      drivers,
      covariates: covParts,
      modules,
      markers: this.markerReport(R, opt.subtype, plat),
      hubRanks: Float64Array.from(this.b.network.nodes, (nd) => R[this.idx(nd.id)]),
    };
  }

  /** Model B v1 (coexpr.app.relapse.score). F = the features of run(); research only. */
  relapse(F: Record<string, number>, subtype: Subtype, platform: string, clin: Clinical): RelapseResult {
    const b = this.b.modelB;
    const plat = this.platformKey(platform);
    const has = !!b.centres[plat]?.[subtype];
    const fc = has ? b.centres[plat][subtype] : b.subtype_centres[subtype];
    const cc = b.clinical_centres[subtype];
    const sig = new Set(Object.keys(b.subtype_centres[subtype]));
    const parts: Record<"B0" | "B1", Record<string, number>> = { B0: {}, B1: {} };
    for (const m of ["B0", "B1"] as const) {
      for (const [k, w] of Object.entries(b.models[m].coef)) {
        if (sig.has(k)) parts[m][k] = w * (F[k] - fc[k]);
        else {
          const v = clin[k as keyof Clinical];
          parts[m][k] = v == null || Number.isNaN(v) ? 0 : w * (v - cc[k]);
        }
      }
    }
    const sum = (o: Record<string, number>) => Object.values(o).reduce((a, x) => a + x, 0);
    const lp_B0 = sum(parts.B0), lp_B1 = sum(parts.B1);
    const pct = (q: number[], v: number) => interp(v, q, q.map((_, i) => i / (q.length - 1)));
    return {
      lp_B0, lp_B1, parts: parts.B1,
      platform_centre: has ? "platform" : "subtype (platform not in Model B development)",
      percentile_B1: pct(b.reference.B1[subtype], lp_B1),
      percentile_B0: pct(b.reference.B0[subtype], lp_B0),
    };
  }

  // ------------------------------------------------------------ representation
  log2ToCounts(x: Float64Array, inputMin?: number): Float64Array {
    let mn = inputMin ?? Infinity;
    if (inputMin === undefined) for (const v of x) if (!Number.isNaN(v) && v < mn) mn = v;
    return x.map((v) => (Number.isNaN(v) ? NaN : v === mn ? 0 : 2 ** v));
  }

  /** coexpr representation(): length-normalise, remove the length trend, re-rank. */
  rnaseqRanks(counts: Float64Array): Float64Array {
    const u = this.b.universe;
    const n = this.n;
    const v = new Float64Array(n);
    for (let i = 0; i < n; i++) v[i] = counts[i] / u.length[i];
    const r = rankAverage(v);
    const nb = u.centers.length;
    const perBin: number[][] = Array.from({ length: nb }, () => []);
    for (let i = 0; i < n; i++) {
      r[i] /= n;
      if (v[i] > 0) perBin[u.bin[i]].push(r[i]);
    }
    const xp: number[] = [], fp: number[] = [];
    for (let k = 0; k < nb; k++) if (perBin[k].length) { xp.push(u.centers[k]); fp.push(median(perBin[k])); }
    const res = new Float64Array(n);
    let minExp = Infinity, anyExp = false;
    for (let i = 0; i < n; i++) {
      res[i] = r[i] - interp(u.loglen[i], xp, fp);
      if (v[i] > 0) { anyExp = true; if (res[i] < minExp) minExp = res[i]; }
    }
    const fill = (anyExp ? minExp : 0) - 1;
    for (let i = 0; i < n; i++) if (!(v[i] > 0)) res[i] = fill;
    const out = rankAverage(res);
    for (let i = 0; i < n; i++) out[i] /= n;
    return out;
  }

  rnaseqFeatures(R: Float64Array): Record<string, number> {
    const F: Record<string, number> = {};
    const N = this.n;
    for (const [name, genes] of Object.entries(this.b.model.gene_sets)) {
      const k = genes.length;
      let s = 0;
      for (const g of genes) s += R[this.idx(g)] * N;
      const lo = (k + 1) / 2, hi = (2 * N - k + 1) / 2;
      F[name] = (s / k - lo) / (hi - lo) - 0.5;
    }
    return F;
  }

  /** ranks among measured universe genes (1..N, ties averaged); NaN where absent. */
  private arrayRawRanks(values: Float64Array): { raw: Float64Array; N: number } {
    const present: number[] = [];
    for (let i = 0; i < this.n; i++) if (!Number.isNaN(values[i])) present.push(i);
    const rr = rankAverage(present.map((i) => values[i]));
    const raw = new Float64Array(this.n).fill(NaN);
    present.forEach((i, k) => (raw[i] = rr[k]));
    return { raw, N: present.length };
  }

  arrayRanks(values: Float64Array): Float64Array {
    const { raw, N } = this.arrayRawRanks(values);
    return raw.map((v) => v / N);
  }

  arrayFeatures(values: Float64Array): Record<string, number> {
    const { raw, N } = this.arrayRawRanks(values);
    const F: Record<string, number> = {};
    for (const [name, genes] of Object.entries(this.b.model.gene_sets)) {
      const rs = genes.map((g) => raw[this.idx(g)]).filter((v) => !Number.isNaN(v));
      if (rs.length < 0.5 * genes.length) throw new Error(`${name}: only ${rs.length}/${genes.length} genes present`);
      const k = rs.length;
      const lo = (k + 1) / 2, hi = (2 * N - k + 1) / 2;
      F[name] = (rs.reduce((a, b) => a + b, 0) / k - lo) / (hi - lo) - 0.5;
    }
    return F;
  }

  coherence(R: Float64Array): Record<string, number> {
    const out: Record<string, number> = {};
    for (const [m, c] of Object.entries(this.b.coherence)) {
      let a = 0, den = 0;
      c.genes.forEach((g, i) => {
        const z = (R[this.idx(g)] - c.mu[i]) / c.sigma[i];
        if (!Number.isNaN(z)) { a += c.w[i] * z; den += z * z; }
      });
      out[`coh_${m}`] = (a * a) / den;
    }
    return out;
  }

  // ------------------------------------------------------------ markers
  markerReport(R: Float64Array, subtype: string, plat: string): Record<string, MarkerResult> {
    const s = this.b.markers;
    const ref = s.reference_quantiles[plat] ?? {};
    const thr = s.subtype_check_thresholds[plat] ?? {};
    const shown = s.subtype_check_shown[plat] ?? {};
    const out: Record<string, MarkerResult> = {};
    for (const [m, ens] of Object.entries(s.markers)) {
      const v = R[this.idx(ens)];
      const q = ref[m];
      const has = !Number.isNaN(v);
      const r: MarkerResult = {
        level: has ? v : null,
        percentile_on_platform: q && has ? interp(v, q, q.map((_, i) => i / (q.length - 1))) : null,
        check: null,
      };
      const t = thr[m];
      if (t && shown[m] && has) {
        const pos = subtype === (m === "ERBB2" ? "HER2+" : "HR+/HER2-");
        const neg = m === "ERBB2" ? subtype !== "HER2+" : subtype === "TNBC";
        if (neg && v > t.median_pos) r.check = `${m} RNA high for the stated subtype: consider confirming`;
        else if (pos && v < t.median_neg) r.check = `${m} RNA low for the stated subtype: consider confirming`;
      }
      out[m] = r;
    }
    return out;
  }
}
