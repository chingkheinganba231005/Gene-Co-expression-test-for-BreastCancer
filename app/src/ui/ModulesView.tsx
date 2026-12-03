import { motion, useReducedMotion } from "framer-motion";
import { useState } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import { Info, spring } from "./controls";
import Network3D from "./Network3D";

export default function ModulesView({ engine, a }: { engine: Engine; a: Analysis | null }) {
  const [focus, setFocus] = useState<string | null>(null);
  const reduced = !!useReducedMotion();
  const net = engine.b.network;
  const mods = a?.result.modules;
  const rows = [
    ...net.modules.filter((m) => m.id !== "M5").map((m) => ({ id: m.id, name: m.name, color: m.color, key: `hub_${m.id}`, inScore: false })),
    { id: "prolif", name: "Proliferation signature", color: "#ff453a", key: "prolif", inScore: true },
    { id: "immune", name: "Immune signature", color: "#5ac8fa", key: "immune", inScore: true },
  ];
  return (
    <div className="modules">
      <div className="canvas-wrap">
        <Network3D net={net} ranks={a?.result.hubRanks} focus={focus} reduced={reduced} />
        <div className="canvas-label">{a ? "Glow = this tumour's expression of each hub gene" : "222 hub genes · 10 co-expression modules"} · drag to rotate</div>
      </div>
      <div style={{ overflow: "auto" }}>
        <h2 style={{ display: "flex", alignItems: "center", gap: 8 }}>Gene programmes <Info align="left">
          Groups of genes that rise and fall together across tumours. Bars show this tumour compared with training
          tumours of the same subtype and platform (left = lower, right = higher). Only the two signatures marked
          <b> in score</b> change the result; the modules explain and check quality.
        </Info></h2>
        {!a && <p className="small">Analyse a sample to see where it sits.</p>}
        <motion.div initial="h" animate="s" variants={{ s: { transition: { staggerChildren: 0.04 } } }}>
          {rows.map((r) => {
            const z = mods?.[r.key];
            const w = z === undefined ? 0 : Math.min(Math.abs(z) / 3, 1) * 50;
            return (
              <motion.div key={r.id} className="mod-row" onMouseEnter={() => setFocus(r.inScore ? null : r.id)} onMouseLeave={() => setFocus(null)}
                variants={{ h: { opacity: 0, x: 12 }, s: { opacity: 1, x: 0 } }} transition={spring}>
                <span className="dot" style={{ background: r.color }} />
                <span>{r.name}{r.inScore && <span className="tag">in score</span>}</span>
                <div className="bar" aria-label={z === undefined ? "" : `${z.toFixed(1)} standard deviations`}>
                  <span className="mid" />
                  {z !== undefined && (
                    <motion.span className="fill" style={{ background: r.color, left: z >= 0 ? "50%" : undefined, right: z < 0 ? "50%" : undefined }}
                      initial={{ width: 0 }} animate={{ width: `${w}%` }} transition={{ type: "spring", stiffness: 120, damping: 18, delay: 0.2 }} />
                  )}
                </div>
              </motion.div>
            );
          })}
        </motion.div>
      </div>
    </div>
  );
}
