import { motion } from "framer-motion";
import { useState } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import { PLATFORM_LABEL } from "../engine/types";
import { MARKERS, SUBTYPE_PLURAL, drugStatement } from "../text";
import { Icon, Sheet, spring } from "./controls";

const cap = (s: string) => s.charAt(0).toUpperCase() + s.slice(1);

export function markerPhrase(p: number | null, platform: string): string {
  if (p === null) return `Not measured on ${PLATFORM_LABEL[platform] ?? platform}`;
  const pct = Math.round(p * 100);
  return pct >= 50 ? `Higher than ${Math.min(pct, 99)}% of tumours` : `Lower than ${Math.min(100 - pct, 99)}% of tumours`;
}

export function validationText(engine: Engine, m: string): string | null {
  const v = engine.b.markers.validation[m] as { auroc: number; patients?: number; cohorts?: number } | undefined;
  if (!v) return null;
  const name = MARKERS[m].name.split(" (")[0];
  const short = m === "ESR1" ? "ER" : m === "PGR" ? "PR" : name;
  return `We checked the RNA level against hospital ${short} results in ${v.patients?.toLocaleString() ?? "many"} patients from ${v.cohorts ?? "several"} studies. Given one ${short}-positive and one ${short}-negative tumour, the RNA level ranked the positive one higher ${Math.round(v.auroc * 100)}% of the time.`;
}

export default function MarkersView({ engine, a }: { engine: Engine; a: Analysis }) {
  const [open, setOpen] = useState<string | null>(null);
  const spec = engine.b.markers;
  const mk = a.result.markers ?? {};
  const plat = a.result.platform;
  const platName = plat === "RNA-seq" ? "RNA-seq" : PLATFORM_LABEL[plat] ?? plat;
  const drugs = open ? spec.drugs.filter((d) => d.marker === open) : [];
  const sel = open ? mk[open] : undefined;
  const p = sel?.percentile_on_platform ?? null;

  return (
    <div className="narrow">
      <h1 style={{ marginBottom: 6 }}>Treatment markers</h1>
      <p className="sub" style={{ marginTop: 0 }}>
        These six proteins are linked to targeted breast cancer drugs. The app can only see each one's RNA, and it
        compares that with other tumours measured on {platName}. For HER2 and ER the RNA usually agrees with the
        hospital tests, but it can't replace them. Tap a marker for more.
      </p>
      <motion.section className="group" initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={spring}>
        <div className="list">
          {Object.keys(spec.markers).map((m) => {
            const r = mk[m];
            const pc = r?.percentile_on_platform ?? null;
            const n = spec.drugs.filter((d) => d.marker === m).length;
            return (
              <button key={m} className="disc-head link" onClick={() => setOpen(m)}>
                <span className="grow">
                  <span className="t">{MARKERS[m].name} <span className="gene">{m}</span></span>
                  <span className="s">{markerPhrase(pc, plat)}{n ? ` · ${n} related ${n === 1 ? "drug" : "drugs"}` : ""}</span>
                  {r?.check && <span className="s warn">{Icon.warn} Unusual for {SUBTYPE_PLURAL[a.setup.subtype]}</span>}
                </span>
                {pc !== null && (
                  <span className="meter" aria-hidden>
                    <motion.span initial={{ width: 0 }} animate={{ width: `${Math.max(2, pc * 100)}%` }} transition={{ type: "spring", stiffness: 110, damping: 18, delay: 0.1 }} />
                  </span>
                )}
                <span className="chev" aria-hidden>{Icon.chevron}</span>
              </button>
            );
          })}
        </div>
        <p className="foot">The bar shows where this sample's RNA level falls among tumours measured on {platName}, from lowest on the left to highest on the right.</p>
      </motion.section>
      <p className="small" style={{ marginTop: 14 }}>
        Nothing here is a treatment recommendation. Drugs are chosen with the hospital tests (IHC, ISH or DNA sequencing), not with RNA.
      </p>

      <Sheet open={!!open} onClose={() => setOpen(null)}>
        {open && (
          <div className="sheet-scroll">
            <h2 style={{ marginBottom: 2 }}>{MARKERS[open].name}</h2>
            <p className="small" style={{ marginTop: 0 }}>Gene {open}</p>
            <p className="body">{MARKERS[open].about}</p>
            <section className="group">
              <h3>This sample</h3>
              <div className="list">
                <div className="kv"><span>RNA level</span><span>{markerPhrase(p, plat)}{p !== null ? ` on ${platName}` : ""}</span></div>
              </div>
              {sel?.check && (
                <p className="foot warn">
                  {Icon.warn} {sel.check.includes("high")
                    ? `The RNA level is higher than in most tumours that test negative for ${MARKERS[open].name}. You chose ${SUBTYPE_PLURAL[a.setup.subtype].replace(" tumours", "")}, so the hospital test may be worth checking.`
                    : `The RNA level is lower than in most tumours that test positive for ${MARKERS[open].name}. You chose ${SUBTYPE_PLURAL[a.setup.subtype].replace(" tumours", "")}, so the hospital test may be worth checking.`}
                </p>
              )}
              {validationText(engine, open) && <p className="foot">{validationText(engine, open)}</p>}
            </section>
            <section className="group">
              <h3>Related drugs</h3>
              {drugs.length === 0 ? (
                <p className="foot" style={{ marginTop: 0 }}>No approved breast cancer drug is chosen with this marker.</p>
              ) : (
                <div className="list">
                  {drugs.map((d) => (
                    <div className="drug" key={d.drug}>
                      <div>
                        <div><b>{cap(d.drug)}</b> <span className="small">{d.fda_brand.toUpperCase() === d.fda_brand ? cap(d.fda_brand.toLowerCase()) : d.fda_brand}</span></div>
                        <div className="small">{drugStatement(d.statement, open)}</div>
                      </div>
                      <span className={`badge ${d.hk_registered ? "ok" : ""}`}>{d.hk_registered ? "Registered in HK" : "Not found in HK"}</span>
                    </div>
                  ))}
                </div>
              )}
              <p className="foot">
                From US FDA drug labels and the Hong Kong Drug Office register, checked {drugs[0]?.retrieved ?? spec.drugs[0]?.retrieved}.
                Being registered in Hong Kong doesn't mean a drug is approved there for this use, or paid for.
              </p>
            </section>
          </div>
        )}
      </Sheet>
    </div>
  );
}
