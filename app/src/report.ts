// A plain PDF report of one analysis: black text, thin rules, no colour. Built on the device with jsPDF.
import { jsPDF } from "jspdf";
import type { Analysis } from "./App";
import type { Engine } from "./engine/engine";
import { PLATFORM_LABEL } from "./engine/types";
import { baseline, comparePhrase, drivers, levelWord, modulePercentile, pointsLabel, qualityChecks, signaturesFor, type ReferenceSpec } from "./insight";
import { APP, APP_VERSION, DATA_LABEL, MARKERS, MODULES, RESEARCH_NAME, SIGNATURES, SUBTYPE_PLURAL, SUBTYPE_SHORT, drugStatement, regimenRows } from "./text";
import { markerPhrase } from "./ui/MarkersView";

// The built-in PDF fonts only cover Western European characters.
const clean = (s: string) => s
  .replace(/[−–—]/g, "-").replace(/β/g, "beta").replace(/≥/g, ">=").replace(/≤/g, "<=")
  .replace(/[‘’]/g, "'").replace(/[“”]/g, '"').replace(/…/g, "...").replace(/×/g, "x");

const cap = (s: string) => s.charAt(0).toUpperCase() + s.slice(1);
const lc = (s: string) => s.charAt(0).toLowerCase() + s.slice(1);
export const brand = (b: string) => (b.toUpperCase() === b ? cap(b.toLowerCase()) : b);

export async function downloadReport(a: Analysis, engine: Engine, ref?: ReferenceSpec): Promise<void> {
  const doc = new jsPDF({ unit: "pt", format: "a4" });
  const W = doc.internal.pageSize.getWidth(), H = doc.internal.pageSize.getHeight();
  const M = 56, TW = W - 2 * M;
  let y = M;

  const room = (h: number) => { if (y + h > H - M) { doc.addPage(); y = M; } };
  const font = (size: number, style: "normal" | "bold" = "normal", grey = 0) => {
    doc.setFont("helvetica", style); doc.setFontSize(size); doc.setTextColor(grey);
  };
  const para = (text: string, size = 10, grey = 0, gap = 6) => {
    font(size, "normal", grey);
    const lines = doc.splitTextToSize(clean(text), TW) as string[];
    for (const l of lines) { room(size * 1.4); doc.text(l, M, y); y += size * 1.4; }
    y += gap;
  };
  const heading = (t: string) => {
    room(110); y += 10;
    font(12, "bold"); doc.text(clean(t), M, y); y += 6;
    doc.setDrawColor(0); doc.setLineWidth(0.6); doc.line(M, y, W - M, y); y += 16;
  };
  /** two or three columns; the last column wraps */
  const table = (rows: string[][], widths: number[], bold = false) => {
    for (const r of rows) {
      font(9.5, bold ? "bold" : "normal");
      const cells = r.map((c, i) => doc.splitTextToSize(clean(c), widths[i] - 8) as string[]);
      const h = Math.max(...cells.map((c) => c.length)) * 13 + 5;
      room(h);
      let x = M;
      cells.forEach((c, i) => { doc.text(c, x, y); x += widths[i]; });
      y += h;
      doc.setDrawColor(200); doc.setLineWidth(0.4); doc.line(M, y - 9, W - M, y - 9);
    }
    y += 6;
  };

  const r = a.result, s = a.setup, sub = s.subtype;
  // ---- title
  font(18, "bold"); doc.text("Report", M, y); y += 20;
  para(`Gene expression test for breast cancer. Chance of residual disease after neoadjuvant chemotherapy. Made ${a.at.toLocaleString()}.`, 9.5, 90, 2);
  para("Research use only. Not for diagnosis, screening or treatment decisions.", 9.5, 0, 4);

  // ---- sample
  heading("Sample");
  table([
    ["File", a.file],
    ...(a.sample ? [["Sample", a.samples > 1 ? `${a.sample} (1 of ${a.samples} in the file)` : a.sample]] : []),
    ["Subtype", SUBTYPE_SHORT[sub]],
    ["Data", `${DATA_LABEL[s.inputType]}${s.inputType === "microarray_log2" ? `, ${PLATFORM_LABEL[s.platform] ?? s.platform}` : ""}`],
    ...regimenRows(sub, s.regimen).map(([k, v]) => [`${k} in the plan`, v]),
    ["Genes found", `${a.matched.toLocaleString()} of the 18,030 the model uses (${a.idKind === "ensembl" ? "Ensembl IDs" : "gene symbols"})`],
  ], [150, TW - 150]);

  // ---- result
  heading("Result");
  if (r.withheld || !r.score) {
    para(`No result. ${engine.b.gate.reasons[r.withheld ?? ""] ?? r.detail ?? ""} The app only gives a number for samples like the ones it was tested on.`, 11);
  } else {
    const sc = r.score;
    font(26, "bold"); room(34); doc.text(`${Math.round(sc.p_resistance * 100)}%`, M, y + 8); y += 22;
    para("chance of residual disease (some cancer left at surgery) after neoadjuvant chemotherapy", 10, 90, 8);
    const pct = Math.round(sc.percentile_in_subtype * 100);
    table([
      ["Hospital range", `${Math.round(sc.p_site_low * 100)}% to ${Math.round(sc.p_site_high * 100)}%. Response rates differ between hospitals, so the exact number can shift.`],
      ["Compared with others", `${pct >= 50 ? `Higher than ${Math.min(pct, 99)}%` : `Lower than ${Math.min(100 - pct, 99)}%`} of ${SUBTYPE_PLURAL[sub]} in the training data. This ranking is steadier than the exact number.`],
    ], [150, TW - 150]);

    heading("What moved the number");
    const base = baseline(a, engine);
    room(30);
    font(10.5, "bold"); doc.text(clean(`Starting point: ${base.pct}%`), M, y); y += 15;
    para(base.detail, 9.5, 40, 8);
    for (const d of drivers(a, engine, ref)) {
      room(30);
      font(10.5, "bold"); doc.text(clean(`${d.title}: ${pointsLabel(d.points)}${d.percentile === null ? "" : ` (${lc(comparePhrase(d.percentile, sub))})`}`), M, y); y += 15;
      para(d.detail.replace(/\n\n/g, " "), 9.5, 40, 8);
    }
  }

  // ---- quality
  const checks = qualityChecks(a, engine);
  if (checks.length) {
    heading("Quality checks");
    table([["Check", "This sample", "Needs to be", "Result"], ...checks.map((c) => [c.name, c.value, c.limit, c.ok ? "Passed" : "Not passed"])],
      [TW * 0.4, TW * 0.2, TW * 0.25, TW * 0.15]);
  }

  // ---- programmes
  if (r.features) {
    heading("Gene programmes");
    para(`Where the sample sits compared with ${SUBTYPE_PLURAL[sub]} in the training data. The signatures are used to calculate the chance; the programmes are background.`, 9.5, 90, 6);
    const rows = [["Programme", "Level", "Compared with others"]];
    const add = (name: string, f: string) => {
      const p = modulePercentile(a, engine, ref, f);
      rows.push([name, p === null ? "-" : levelWord(p), p === null ? "-" : comparePhrase(p, sub)]);
    };
    signaturesFor(sub).forEach((k) => add(`${SIGNATURES[k].title} signature (used)`, k));
    engine.b.network.modules.forEach((m) => add(`${MODULES[m.id].title} programme`, `net_${m.id}`));
    table(rows, [TW * 0.42, TW * 0.18, TW * 0.4]);
  }

  // ---- markers
  if (r.markers) {
    heading("Treatment markers");
    para("RNA level of each marker compared with other tumours on the same platform. RNA can't replace the hospital tests (IHC, ISH or DNA sequencing) used to choose drugs.", 9.5, 90, 6);
    table([["Marker", "RNA level", "Note"], ...Object.keys(engine.b.markers.markers).map((m) => {
      const mr = r.markers![m];
      return [`${MARKERS[m].name} (${m})`, markerPhrase(mr?.percentile_on_platform ?? null, r.platform),
        mr?.check ? (mr.check.includes("high") ? "Higher than expected for the subtype chosen. Worth checking the hospital test." : "Lower than expected for the subtype chosen. Worth checking the hospital test.") : ""];
    })], [TW * 0.3, TW * 0.32, TW * 0.38]);

    heading("Related drugs");
    para("Breast cancer drugs whose US label refers to one of these markers, and whether each is registered in Hong Kong. Not a treatment recommendation. Registration doesn't mean approval for this use, or payment.", 9.5, 90, 6);
    table([["Drug", "Marker", "Label", "Hong Kong"], ...engine.b.markers.drugs.map((d) => [
      `${cap(d.drug)} (${brand(d.fda_brand)})`, MARKERS[d.marker]?.name.split(" (")[0] ?? d.marker, drugStatement(d.statement, d.marker), d.hk_registered ? "Registered" : "Not found",
    ])], [TW * 0.26, TW * 0.14, TW * 0.45, TW * 0.15]);
    para(`Sources: US FDA labels and the Hong Kong Drug Office register, checked ${engine.b.markers.drugs[0]?.retrieved ?? ""}.`, 8.5, 90);
  }

  // ---- about
  heading("About this test");
  para(`${APP} ${APP_VERSION} uses ${RESEARCH_NAME}, which was built on 4,305 patients from 24 studies and frozen before testing. In a single test on 141 HER2+ patients treated with anti-HER2 drugs, from studies it had never seen, the AUROC was 0.67: given one patient with residual disease and one without, it gave the higher number to the first 67% of the time. Whether the top fifth of scores marks a group with clearly more residual disease was not confirmed in that test (64% vs 52%; too few patients). That is useful for research but too weak for decisions about one person.`, 9.5, 40);
  para("The calculation ran on the user's device. The expression file was not uploaded anywhere.", 9.5, 40);

  // ---- page numbers
  const n = doc.getNumberOfPages();
  for (let i = 1; i <= n; i++) {
    doc.setPage(i); font(8, "normal", 120);
    doc.text(clean(`Report · ${a.name} · page ${i} of ${n}`), M, H - 30);
  }
  const safe = a.name.replace(/[^\w.-]+/g, "_").slice(0, 60) || "sample";
  doc.save(`report-${safe}.pdf`);
}
