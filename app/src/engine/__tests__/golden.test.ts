import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { describe, expect, it } from "vitest";
import { Engine } from "../engine";
import type { Bundle } from "../types";

const dir = resolve(__dirname, "../../../public/bundle");
const load = (f: string) => JSON.parse(readFileSync(resolve(dir, f), "utf8"));
const bundle: Bundle = {
  model: load("model.json"), modelB: load("model_b.json"), gate: load("gate.json"), markers: load("markers.json"),
  coherence: load("coherence.json"), universe: load("universe.json"), network: load("network.json"),
};
const golden = JSON.parse(readFileSync(resolve(__dirname, "../../../test-fixtures/golden.json"), "utf8"));
const engine = new Engine(bundle);
const TOL = 1e-9;

function close(a: number | null | undefined, b: number | null | undefined, what: string) {
  if (a == null || b == null || Number.isNaN(b)) return expect(a ?? null, what).toBe(b ?? null);
  expect(Math.abs(a - b), `${what}: ${a} vs ${b}`).toBeLessThan(TOL * Math.max(1, Math.abs(b)));
}

describe("TypeScript engine reproduces the Python reference", () => {
  for (const c of golden) {
    it(c.id, () => {
      const v = new Float64Array(engine.n).fill(NaN);
      c.genes.forEach((gi: number, k: number) => (v[gi] = c.values[k]));
      const g = c.regimen;
      const r = engine.run(v, { inputType: c.input_type, subtype: c.subtype, platform: c.platform,
        regimen: { taxane: g.taxane, platinum: g.platinum, immunotherapy: g.immunotherapy, antiHer2: g.anti_her2 } });
      const e = c.expected;
      expect(r.withheld).toBe(e.withheld);
      for (const k of Object.keys(e.features)) close(r.features![k], e.features[k], `feature ${k}`);
      for (const k of Object.keys(e.coherence)) close(r.coherence![k], e.coherence[k], `coherence ${k}`);
      close(r.ood_d2, e.ood_d2, "ood_d2");
      if (c.input_type !== "microarray_log2") close(r.expressed_genes, e.expressed_genes, "expressed");
      for (const k of ["lp", "p_resistance", "p_site_low", "p_site_high", "percentile_in_subtype"] as const)
        close(r.score![k], e.score[k], k);
      expect(r.score!.platform_centre).toBe(e.score.platform_centre);
      expect(Object.keys(r.drivers!).sort()).toEqual(Object.keys(e.drivers).sort());
      for (const k of Object.keys(e.drivers)) close(r.drivers![k], e.drivers[k], `driver ${k}`);
      expect(Object.keys(r.covariates!).sort()).toEqual(Object.keys(e.covariates).sort());
      for (const k of Object.keys(e.covariates)) close(r.covariates![k], e.covariates[k], `covariate ${k}`);
      for (const k of Object.keys(e.modules)) close(r.modules![k], e.modules[k], `module ${k}`);
      if (e.relapse) {
        const rb = engine.relapse(r.features!, c.subtype, c.platform, c.clinical);
        for (const k of ["lp_B0", "lp_B1", "percentile_B0", "percentile_B1"] as const) close(rb[k], e.relapse[k], `relapse ${k}`);
        for (const k of Object.keys(e.relapse.parts)) close(rb.parts[k], e.relapse.parts[k], `relapse part ${k}`);
        expect(rb.platform_centre).toBe(e.relapse.platform_centre);
      }
      for (const [m, x] of Object.entries<any>(e.markers)) {
        close(r.markers![m].level, x.level, `${m} level`);
        close(r.markers![m].percentile_on_platform, x.percentile_on_platform, `${m} percentile`);
        expect(r.markers![m].check).toBe(x.check);
      }
    });
  }
});
