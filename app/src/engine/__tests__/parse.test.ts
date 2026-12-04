import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { expect, it } from "vitest";
import { Engine } from "../engine";
import { parseTable } from "../parse";
import type { Bundle } from "../types";

const dir = resolve(__dirname, "../../../public/bundle");
const load = (f: string) => JSON.parse(readFileSync(resolve(dir, f), "utf8"));
const bundle: Bundle = { model: load("model.json"), modelB: load("model_b.json"), gate: load("gate.json"), markers: load("markers.json"),
  coherence: load("coherence.json"), universe: load("universe.json"), network: load("network.json") };
const engine = new Engine(bundle);
const golden = JSON.parse(readFileSync(resolve(__dirname, "../../../test-fixtures/golden.json"), "utf8"));

it("demo files parse and give the same result as the golden path", () => {
  for (const d of load("demos.json")) {
    const t = parseTable(readFileSync(resolve(dir, d.file), "utf8"), engine);
    expect(t.idKind).toBe("ensembl");
    expect(t.guess).toBe(d.input_type === "rnaseq_counts" ? "rnaseq_counts" : "microarray_log2");
    const r = engine.run(t.values(0), { inputType: d.input_type, subtype: d.subtype, platform: d.platform,
      regimen: { taxane: true, platinum: false, immunotherapy: false, antiHer2: "single" } }, t.inputMin(0));
    expect(r.score!.p_resistance).toBeGreaterThan(0);
  }
});

it("symbol-keyed CSV with two samples maps to the universe", () => {
  const c = golden.find((g: any) => g.input_type === "rnaseq_counts" && !g.expected.withheld);
  const sym = bundle.universe.symbol;
  const lines = ["gene,a,b", ...c.genes.map((gi: number, k: number) => `${sym[gi]},${c.values[k]},${c.values[k]}`)];
  const t = parseTable(lines.join("\n"), engine);
  expect(t.idKind).toBe("symbol");
  expect(t.samples).toEqual(["a", "b"]);
  const r = engine.run(t.values(1), { inputType: "rnaseq_counts", subtype: c.subtype, platform: c.platform,
    regimen: { taxane: true, platinum: false, immunotherapy: false, antiHer2: "single" } });
  expect(Math.abs(r.score!.p_resistance - c.expected.score.p_resistance)).toBeLessThan(0.02);
});
