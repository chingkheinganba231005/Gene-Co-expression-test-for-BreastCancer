import { motion } from "framer-motion";
import { useMemo, useState } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import type { Clinical } from "../engine/types";
import { RELAPSE, SIGNATURES, SUBTYPE_PLURAL, type Signature } from "../text";
import { Disclosure, Info, Segmented, spring } from "./controls";

export const EMPTY_CLINICAL: Clinical = { age: null, T: null, N: null, grade: null, chemo: null, endocrine: null, anti_her2: null };

type Opt = "u" | "0" | "1" | "2" | "3";
const toOpt = (v: number | null): Opt => (v == null ? "u" : (String(v) as Opt));
const fromOpt = (o: Opt): number | null => (o === "u" ? null : Number(o));
const FIFTH = ["lowest fifth", "second fifth", "middle fifth", "fourth fifth", "highest fifth"];

export default function RelapseView({ engine, a, clin, setClin }: {
  engine: Engine; a: Analysis; clin: Clinical; setClin: (c: Clinical) => void;
}) {
  const [open, setOpen] = useState<string | null>(null);
  const sub = a.setup.subtype;
  const F = a.result.features;
  const r = useMemo(() => (F && !a.result.withheld ? engine.relapse(F, sub, a.setup.platform, clin) : null),
    [engine, F, sub, a.setup.platform, clin, a.result.withheld]);
  const ev = engine.b.modelB.evidence;
  const n = engine.b.modelB.reference_patients[sub];
  const set = (k: keyof Clinical, v: number | null) => setClin({ ...clin, [k]: v });
  const seg = (k: keyof Clinical, label: string, options: { value: Opt; label: string }[]) => (
    <div className="field">
      <div className="field-label">{label}</div>
      <Segmented label={label} value={toOpt(clin[k])} onChange={(v) => set(k, fromOpt(v))} options={options} />
    </div>
  );
  const yn = [{ value: "1" as Opt, label: "Yes" }, { value: "0" as Opt, label: "No" }, { value: "u" as Opt, label: "Unknown" }];
  const known = Object.entries(clin).filter(([k, v]) => v != null && (k !== "anti_her2" || sub === "HER2+")).length;
  const total = sub === "HER2+" ? 7 : 6;

  const parts = r ? Object.entries(r.parts).filter(([k]) => k !== "anti_her2" || sub === "HER2+") : [];
  const maxAbs = Math.max(1e-9, ...parts.map(([, v]) => Math.abs(v)));
  const pct = r ? Math.round(r.percentile_B1 * 100) : 0;
  const fifth = r ? Math.min(4, Math.floor(r.percentile_B1 * 5)) : 0;

  return (
    <div className="narrow">
      <h1 style={{ marginBottom: 6 }}>Relapse after surgery <span className="badge">Research · Model B</span></h1>
      <p className="sub" style={{ marginTop: 0 }}>{RELAPSE.intro}</p>

      {!r ? (
        <section className="group"><p>{RELAPSE.withheld}</p></section>
      ) : (
        <>
          <motion.section className="group list relapse-card" initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={spring}>
            <div className="relapse-head">
              <div className="relapse-big">{pct >= 50 ? `Higher risk than ${Math.min(pct, 99)}%` : `Lower risk than ${Math.min(100 - pct, 99)}%`}</div>
              <div className="small">of {n.toLocaleString()} {SUBTYPE_PLURAL[sub]} in the development data · {FIFTH[fifth]}</div>
            </div>
            <div className="relapse-scale" aria-hidden>
              {[0, 1, 2, 3, 4].map((i) => <span key={i} className={i === fifth ? "on" : ""} />)}
              <motion.i initial={{ left: "50%" }} animate={{ left: `${Math.max(1, Math.min(99, r.percentile_B1 * 100))}%` }}
                transition={{ type: "spring", stiffness: 120, damping: 18 }} />
            </div>
            <div className="relapse-ends small"><span>Lower risk</span><span>Higher risk</span></div>
            <p className="small" style={{ marginBottom: 0 }}>
              With the clinical details alone (no genes) it would be in the {Math.round(r.percentile_B0 * 100)}th percentile.
              {known < total && ` ${total - known} of ${total} clinical details are unknown; each counts as average.`}
            </p>
            {r.platform_centre !== "platform" && <p className="small warn">{RELAPSE.platform}</p>}
          </motion.section>

          <section className="group">
            <h3 style={{ display: "flex", alignItems: "center", gap: 8 }}>Clinical details <Info label="About the clinical details">{RELAPSE.inputs}</Info></h3>
            <div className="list relapse-inputs">
            <div className="field">
              <div className="field-label">Age at diagnosis</div>
              <input className="native" type="number" inputMode="numeric" min={18} max={100} placeholder="Unknown" aria-label="Age at diagnosis"
                value={clin.age == null ? "" : Math.round(clin.age * 10)}
                onChange={(e) => { const v = parseFloat(e.target.value); set("age", Number.isFinite(v) && v >= 18 && v <= 100 ? v / 10 : null); }} />
            </div>
            {seg("T", "Tumour size", [{ value: "1", label: "≤ 2 cm" }, { value: "2", label: "2–5 cm" }, { value: "3", label: "> 5 cm" }, { value: "u", label: "Unknown" }])}
            {seg("N", "Lymph nodes with cancer", [{ value: "0", label: "None" }, { value: "1", label: "1–3" }, { value: "2", label: "4 or more" }, { value: "u", label: "Unknown" }])}
            {seg("grade", "Grade", [{ value: "1", label: "1" }, { value: "2", label: "2" }, { value: "3", label: "3" }, { value: "u", label: "Unknown" }])}
            {seg("chemo", "Chemotherapy after surgery", yn)}
            {seg("endocrine", "Hormone therapy after surgery", yn)}
            {sub === "HER2+" && seg("anti_her2", "Anti-HER2 therapy after surgery", yn)}
            </div>
          </section>

          <section className="group">
            <h3>What moved it</h3>
            <div className="list">
              {parts.sort((x, y) => Math.abs(y[1]) - Math.abs(x[1])).map(([k, v]) => (
                <div key={k} className="disc-head static">
                  <span className="grow">
                    <span className="t">{RELAPSE.terms[k] ?? SIGNATURES[k as Signature]?.title ?? k}</span>
                    <span className="s">{Math.abs(v) < 0.02 * maxAbs ? "No real effect" : v > 0 ? "Raises the risk" : "Lowers the risk"}
                      {k in SIGNATURES ? " · gene signature" : clin[k as keyof Clinical] == null ? " · unknown, counted as average" : ""}</span>
                  </span>
                  <span className="bar" aria-hidden>
                    <span className="mid" />
                    <motion.span className="fill" style={{ background: v > 0 ? "var(--warn)" : "var(--accent)" }}
                      initial={{ left: "50%", width: 0 }}
                      animate={{ left: `${v < 0 ? 50 - (Math.abs(v) / maxAbs) * 50 : 50}%`, width: `${(Math.abs(v) / maxAbs) * 50}%` }}
                      transition={{ type: "spring", stiffness: 120, damping: 18 }} />
                  </span>
                </div>
              ))}
            </div>
          </section>
        </>
      )}

      <section className="group">
        <div className="list">
          <Disclosure open={open === "how"} onToggle={() => setOpen(open === "how" ? null : "how")}
            head={<span className="grow"><span className="t">How good is it?</span></span>}>
            <p>{RELAPSE.evidence(ev)}</p>
          </Disclosure>
          <Disclosure open={open === "not"} onToggle={() => setOpen(open === "not" ? null : "not")}
            head={<span className="grow"><span className="t">What it doesn't tell you</span></span>}>
            {RELAPSE.limits.map((t, i) => <p key={i}>{t}</p>)}
          </Disclosure>
        </div>
      </section>
    </div>
  );
}
