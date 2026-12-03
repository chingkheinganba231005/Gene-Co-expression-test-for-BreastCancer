import { motion } from "framer-motion";
import { useState } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import { Icon, Sheet, spring } from "./controls";

const NAMES: Record<string, string> = { ERBB2: "HER2", ESR1: "Estrogen receptor", PGR: "Progesterone receptor", AR: "Androgen receptor", CD274: "PD-L1", TACSTD2: "TROP-2" };

const ordinal = (n: number) => (n % 100 >= 11 && n % 100 <= 13 ? "th" : ["th", "st", "nd", "rd"][n % 10] ?? "th");

function Ring({ v }: { v: number | null }) {
  const r = 17, L = 2 * Math.PI * r;
  return (
    <svg width="44" height="44" viewBox="0 0 44 44" style={{ position: "absolute", right: 14, bottom: 14 }} aria-hidden>
      <circle cx="22" cy="22" r={r} stroke="var(--card-2)" strokeWidth="5" fill="none" />
      {v !== null && (
        <motion.circle cx="22" cy="22" r={r} stroke="var(--accent)" strokeWidth="5" fill="none" strokeLinecap="round"
          transform="rotate(-90 22 22)" strokeDasharray={L} initial={{ strokeDashoffset: L }} animate={{ strokeDashoffset: L * (1 - v) }}
          transition={{ type: "spring", stiffness: 70, damping: 16, delay: 0.15 }} />
      )}
    </svg>
  );
}

export default function MarkersView({ engine, a }: { engine: Engine; a: Analysis }) {
  const [open, setOpen] = useState<string | null>(null);
  const spec = engine.b.markers;
  const mk = a.result.markers ?? {};
  const drugs = open ? spec.drugs.filter((d) => d.marker === open) : [];
  return (
    <>
      <h1 style={{ marginBottom: 6 }}>Treatment markers</h1>
      <p className="sub" style={{ marginTop: 0, maxWidth: 560 }}>RNA level compared with other tumours on the same platform. Tap a marker for related drugs.</p>
      <motion.div className="grid" initial="h" animate="s" variants={{ s: { transition: { staggerChildren: 0.05 } } }}>
        {Object.keys(spec.markers).map((m) => {
          const r = mk[m];
          const p = r?.percentile_on_platform ?? null;
          return (
            <motion.button key={m} className="card" variants={{ h: { opacity: 0, y: 14, scale: 0.97 }, s: { opacity: 1, y: 0, scale: 1 } }}
              transition={spring} whileHover={{ y: -3 }} whileTap={{ scale: 0.97 }} onClick={() => setOpen(m)}>
              <div className="k">{NAMES[m]} · <i>{m}</i></div>
              <div className="v">{p === null ? "—" : `${Math.round(p * 100)}`}<span style={{ fontSize: 15, color: "var(--text-2)" }}>{p === null ? "" : ordinal(Math.round(p * 100))}</span></div>
              <div className="small">{p === null ? "not measured on this platform" : "percentile"}</div>
              {r?.check && <div className="flag">{Icon.warn} Unusual for stated subtype</div>}
              <Ring v={p} />
            </motion.button>
          );
        })}
      </motion.div>
      <p className="small" style={{ marginTop: 20, maxWidth: 620 }}>{spec.notice}</p>

      <Sheet open={!!open} onClose={() => setOpen(null)}>
        {open && (
          <>
            <h2 style={{ marginBottom: 4 }}>{NAMES[open]}</h2>
            {mk[open]?.check && <p className="flag" style={{ marginTop: 0 }}>{Icon.warn} {mk[open]?.check}</p>}
            {drugs.length === 0 ? (
              <p className="sub">No approved breast-cancer drug is selected by this marker.</p>
            ) : (
              <div style={{ maxHeight: 360, overflow: "auto" }}>
                {drugs.map((d) => (
                  <div className="drug" key={d.drug}>
                    <div><b>{d.drug[0].toUpperCase() + d.drug.slice(1)}</b> <span className="small">{d.fda_brand}</span>
                      <div className="small">{d.statement.charAt(0).toUpperCase() + d.statement.slice(1)}.</div></div>
                    <span className={`badge ${d.hk_registered ? "ok" : ""}`}>{d.hk_registered ? "Registered in HK" : "Not found in HK"}</span>
                  </div>
                ))}
              </div>
            )}
            <p className="small" style={{ marginTop: 14 }}>US FDA labels and Hong Kong Drug Office register, checked {drugs[0]?.retrieved ?? spec.drugs[0]?.retrieved}. Registration is not an approved indication or reimbursement.</p>
          </>
        )}
      </Sheet>
    </>
  );
}
