// Read a user's expression table (CSV / TSV / TXT): one gene column + one or more sample columns.
import type { Engine } from "./engine";
import type { InputType } from "./types";

export interface ParsedTable {
  samples: string[];
  rows: number;
  idKind: "ensembl" | "symbol";
  matched: number; // universe genes found
  values: (s: number) => Float64Array; // per universe index, NaN = not measured (duplicates averaged)
  inputMin: (s: number) => number; // minimum over all rows (for log2 RNA-seq)
  guess: InputType;
}

const ENS = /^ENSG\d{11}(\.\d+)?$/i;

export function parseTable(text: string, engine: Engine): ParsedTable {
  const lines = text.replace(/\r/g, "").split("\n").filter((l) => l.trim() && !l.startsWith("#") && !l.startsWith("!"));
  if (lines.length < 2) throw new Error("The file looks empty.");
  const sep = (lines[0].match(/\t/g)?.length ?? 0) >= (lines[0].match(/,/g)?.length ?? 0) ? "\t" : ",";
  const split = (l: string) => l.split(sep).map((c) => c.trim().replace(/^"|"$/g, ""));
  let header = split(lines[0]);
  const firstIsData = header.slice(1).some((c) => c !== "" && !Number.isNaN(Number(c))) && header.length > 1
    && split(lines[1]).length === header.length && !Number.isNaN(Number(header[header.length - 1]));
  const body = firstIsData ? lines : lines.slice(1);
  if (firstIsData) header = header.map((_, i) => (i === 0 ? "gene" : `sample ${i}`));

  // identifier columns: prefer an Ensembl column, else a symbol column; numeric columns are samples
  const cols = header.length;
  const sampleRows = body.slice(0, 200).map(split);
  const isNumCol = (j: number) => sampleRows.every((r) => r[j] === undefined || r[j] === "" || r[j] === "NA" || !Number.isNaN(Number(r[j])));
  const idCols = [...Array(cols).keys()].filter((j) => !isNumCol(j));
  if (!idCols.length) throw new Error("No gene identifier column found.");
  const ensCol = idCols.find((j) => sampleRows.filter((r) => ENS.test(r[j] ?? "")).length > sampleRows.length / 2);
  const idCol = ensCol ?? idCols[0];
  const sampleCols = [...Array(cols).keys()].filter((j) => !idCols.includes(j));
  if (!sampleCols.length) throw new Error("No numeric sample column found.");

  const symIndex = new Map<string, number>();
  engine.b.universe.symbol.forEach((s, i) => s && !symIndex.has(s.toUpperCase()) && symIndex.set(s.toUpperCase(), i));
  const ensIndex = new Map<string, number>();
  engine.b.universe.ensembl.forEach((g, i) => ensIndex.set(g, i));

  const S = sampleCols.length;
  const sum = Array.from({ length: S }, () => new Float64Array(engine.n));
  const cnt = Array.from({ length: S }, () => new Uint16Array(engine.n));
  const mins = new Array(S).fill(Infinity);
  let maxV = -Infinity, nonInt = 0, total = 0;
  const seen = new Set<number>();
  for (const l of body) {
    const r = split(l);
    const id = (r[idCol] ?? "").toUpperCase();
    const gi = ensCol !== undefined ? ensIndex.get(id.split(".")[0]) : symIndex.get(id);
    sampleCols.forEach((j, s) => {
      const v = Number(r[j]);
      if (r[j] === "" || r[j] === "NA" || Number.isNaN(v)) return;
      if (v < mins[s]) mins[s] = v;
      if (s === 0) { total++; if (v > maxV) maxV = v; if (!Number.isInteger(v)) nonInt++; }
      if (gi !== undefined) { sum[s][gi] += v; cnt[s][gi]++; }
    });
    if (gi !== undefined) seen.add(gi);
  }
  const guess: InputType = maxV > 100 && nonInt / Math.max(total, 1) < 0.05 ? "rnaseq_counts" : "microarray_log2";
  return {
    samples: sampleCols.map((j) => header[j] || `sample ${j}`),
    rows: body.length,
    idKind: ensCol !== undefined ? "ensembl" : "symbol",
    matched: seen.size,
    values: (s) => sum[s].map((v, i) => (cnt[s][i] ? v / cnt[s][i] : NaN)),
    inputMin: (s) => mins[s],
    guess,
  };
}
