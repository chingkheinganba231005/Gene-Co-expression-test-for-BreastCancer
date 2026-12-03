import { motion, useReducedMotion } from "framer-motion";
import { useMemo, useState } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import { comparePhrase, levelWord, modulePercentile, type ReferenceSpec } from "../insight";
import { MODULES, RELIABILITY, SIGNATURES, SUBTYPE_PLURAL, type Explainer } from "../text";
import { Disclosure, Info, spring } from "./controls";
import Network3D from "./Network3D";

interface Row { id: string; feature: string; color: string; text: Explainer; genes: string[]; focus: string; label?: string; reliable?: keyof typeof RELIABILITY }

export default function ModulesView({ engine, a, reference }: { engine: Engine; a: Analysis | null; reference?: ReferenceSpec }) {
  const [hover, setHover] = useState<string | null>(null);
  const [open, setOpen] = useState<string | null>(null);
  const reduced = !!useReducedMotion();
  const net = engine.b.network;
  const sym = useMemo(() => {
    const m = new Map<string, string>();
    engine.b.universe.ensembl.forEach((g, i) => m.set(g, engine.b.universe.symbol[i] || g));
    return m;
  }, [engine]);
  const hubs = (mod: string) => net.nodes.filter((n) => n.module === mod).sort((x, y) => y.kME - x.kME).slice(0, 6).map((n) => n.symbol);
  const color = (mod: string) => net.modules.find((m) => m.id === mod)?.color ?? "#999";

  const inScore: Row[] = [
    { id: "prolif", feature: "prolif", color: color("M2"), text: SIGNATURES.prolif, focus: "M2", genes: engine.b.model.c1.gene_sets.prolif.map((g) => sym.get(g) ?? g) },
    { id: "immune", feature: "immune", color: color("M1"), text: SIGNATURES.immune, focus: "M1", genes: engine.b.model.c1.gene_sets.immune.map((g) => sym.get(g) ?? g) },
  ];
  const context: Row[] = net.modules.filter((m) => m.id !== "M5").map((m) => ({
    id: m.id, feature: `hub_${m.id}`, color: m.color, text: MODULES[m.id], focus: m.id, genes: hubs(m.id), label: MODULES[m.id].label, reliable: MODULES[m.id].reliable,
  }));
  const focus = hover ?? (open ? [...inScore, ...context].find((r) => r.id === open)?.focus ?? null : null);
  const shortNames = useMemo(() => Object.fromEntries(net.modules.map((m) => [m.id, MODULES[m.id]?.short ?? m.name])), [net]);
  const sub = a?.setup.subtype;

  const row = (r: Row) => {
    const p = a ? modulePercentile(a, engine, reference, r.feature) : null;
    const left = p === null ? 50 : Math.min(p, 0.5) * 100, width = p === null ? 0 : Math.abs(p - 0.5) * 100;
    const meaning = p === null ? null : p >= 0.7 ? r.text.high : p <= 0.3 ? r.text.low : `About average for ${sub ? SUBTYPE_PLURAL[sub] : "this subtype"}.`;
    return (
      <Disclosure key={r.id} open={open === r.id} onToggle={() => setOpen(open === r.id ? null : r.id)}
        onHover={(on) => setHover(on ? r.focus : null)}
        head={<>
          <span className="dot" style={{ background: r.color }} />
          <span className="grow">
            <span className="t">{r.label ? r.text.title : `${r.text.title} signature`}</span>
            {p !== null && sub && <span className="s">{comparePhrase(p, sub)}</span>}
          </span>
          {p !== null && <span className="lvl">{levelWord(p)}</span>}
          {a && (
            <span className="bar" aria-hidden>
              <span className="mid" />
              <motion.span className="fill" style={{ background: r.color }} initial={{ left: "50%", width: 0 }}
                animate={{ left: `${left}%`, width: `${width}%` }} transition={{ type: "spring", stiffness: 120, damping: 18, delay: 0.15 }} />
            </span>
          )}
        </>}>
        <p>{r.text.what}</p>
        {meaning ? <p><b>For this sample: </b>{meaning}</p> : (
          <>
            <p><b>When it's high: </b>{r.text.high}</p>
            <p><b>When it's low: </b>{r.text.low}</p>
          </>
        )}
        <p className="small">{r.label ? `Strongest genes: ${r.genes.join(", ")}. Research label: ${r.label}.` : `Genes: ${r.genes.join(", ")}.`}</p>
        {r.reliable && <p className="small">{RELIABILITY[r.reliable]}</p>}
      </Disclosure>
    );
  };

  return (
    <div className="modules">
      <div className="canvas-wrap">
        <Network3D net={net} ranks={a?.result.hubRanks} focus={focus} reduced={reduced} names={shortNames} />
        <div className="canvas-label">
          {a ? "Each dot is a gene. Bigger and brighter means more active in this sample." : "Reference map. Open a sample to light it up with that tumour's own levels."}
          {" "}Drag to turn, tap a dot for its name.
        </div>
      </div>
      <div className="mod-side">
        <h2 style={{ display: "flex", alignItems: "center", gap: 8 }}>Gene programmes <Info label="What are gene programmes?">
          <p>Genes that go up and down together across many tumours form groups. Each group usually reflects one kind of cell or one activity, such as immune cells or cell division.</p>
          <p>The 3D map shows the 222 genes that represent each group best. Lines join genes that move together.</p>
          <p>Only the two signatures at the top are used to calculate the chance. The other programmes were tested and didn't improve the predictions, so they're here as background.</p>
        </Info></h2>
        <p className="small" style={{ marginTop: -4 }}>
          {a ? `Where this sample sits compared with ${SUBTYPE_PLURAL[a.setup.subtype]} in the training data. Tap a row to read what it means.`
            : "Tap a row to read what each one means. Analyse a sample to see where it sits."}
        </p>
        <motion.div initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={spring}>
          <section className="group">
            <h3>Used to calculate the chance</h3>
            <div className="list">{inScore.map(row)}</div>
          </section>
          <section className="group">
            <h3>Background only</h3>
            <div className="list">{context.map(row)}</div>
            <p className="foot">One more group, telomere maintenance (grey in the map), isn't listed. Fewer than half of its genes are on older arrays, and its level mostly reflected which study a sample came from.</p>
          </section>
        </motion.div>
      </div>
    </div>
  );
}
