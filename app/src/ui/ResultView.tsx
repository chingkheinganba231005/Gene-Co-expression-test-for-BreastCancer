import { motion, useSpring, useTransform } from "framer-motion";
import { useEffect, useState } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import { PLATFORM_LABEL } from "../engine/types";
import { baseline, drivers, pointsLabel, qualityChecks, type ReferenceSpec } from "../insight";
import { DATA_LABEL, MARKERS, SUBTYPE_PLURAL, SUBTYPE_SHORT } from "../text";
import { Button, Disclosure, Icon, Info, Paras, spring } from "./controls";
const C = 150, Rr = 122, START = -135, SWEEP = 270;

const polar = (deg: number) => {
  const a = ((deg - 90) * Math.PI) / 180;
  return [C + Rr * Math.cos(a), C + Rr * Math.sin(a)];
};
const arc = (p0: number, p1: number) => {
  const a0 = START + SWEEP * p0, a1 = START + SWEEP * Math.max(p1, p0 + 1e-4);
  const [x0, y0] = polar(a0), [x1, y1] = polar(a1);
  return `M ${x0} ${y0} A ${Rr} ${Rr} 0 ${a1 - a0 > 180 ? 1 : 0} 1 ${x1} ${y1}`;
};

function Dial({ p, lo, hi }: { p: number; lo: number; hi: number }) {
  const mv = useSpring(0, { stiffness: 55, damping: 17 });
  useEffect(() => { mv.set(p); }, [p, mv]);
  const d = useTransform(mv, (v) => arc(0, v));
  const kx = useTransform(mv, (v) => polar(START + SWEEP * v)[0]);
  const ky = useTransform(mv, (v) => polar(START + SWEEP * v)[1]);
  const pct = useTransform(mv, (v) => `${Math.round(v * 100)}`);
  return (
    <div className="dial-wrap" role="img" aria-label={`Probability of residual disease ${Math.round(p * 100)} percent, site range ${Math.round(lo * 100)} to ${Math.round(hi * 100)} percent`}>
      <svg viewBox="0 0 300 300" width="100%" height="100%">
        <defs>
          <linearGradient id="g" x1="0" y1="1" x2="1" y2="0">
            <stop offset="0%" stopColor="#64d2ff" /><stop offset="55%" stopColor="#0a84ff" /><stop offset="100%" stopColor="#5e5ce6" />
          </linearGradient>
          <filter id="glow" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="6" /></filter>
        </defs>
        <path d={arc(0, 1)} stroke="var(--card-2)" strokeWidth={20} fill="none" strokeLinecap="round" />
        <motion.path d={arc(lo, hi)} stroke="var(--accent-soft)" strokeWidth={34} fill="none" strokeLinecap="round"
          initial={{ opacity: 0, pathLength: 0 } as never} animate={{ opacity: 1, pathLength: 1 } as never} transition={{ delay: 0.5, duration: 0.9, ease: [0.2, 0.8, 0.2, 1] }} />
        <motion.path d={d} stroke="url(#g)" strokeWidth={20} fill="none" strokeLinecap="round" />
        <motion.circle cx={kx} cy={ky} r={16} fill="#0a84ff" opacity={0.45} filter="url(#glow)" />
        <motion.circle cx={kx} cy={ky} r={8.5} fill="white" stroke="#0a84ff" strokeWidth={3} />
      </svg>
      <div className="dial-center">
        <div>
          <div className="dial-value"><motion.span>{pct}</motion.span><span style={{ fontSize: 30 }}>%</span></div>
          <div className="dial-label">chance of residual disease</div>
        </div>
      </div>
    </div>
  );
}

export default function ResultView({ a, engine, reference, onNew }: { a: Analysis; engine: Engine; reference?: ReferenceSpec; onNew: () => void }) {
  const r = a.result;
  const sub = a.setup.subtype;
  const [open, setOpen] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);
  const flags = Object.entries(r.markers ?? {}).filter(([, m]) => m.check);
  const checks = qualityChecks(a, engine);
  const download = async () => {
    setBusy(true);
    try {
      const { downloadReport } = await import("../report");
      await downloadReport(a, engine, reference);
    } finally {
      setBusy(false);
    }
  };
  const actions = (
    <div className="row" style={{ marginTop: 4 }}>
      <Button onClick={download} disabled={busy}>{Icon.download}{busy ? "Preparing…" : "Download report"}</Button>
      <Button kind="secondary" onClick={onNew}>New analysis</Button>
    </div>
  );
  const sample = <SampleList a={a} />;
  const quality = (
    <section className="group">
      <h3>Quality checks</h3>
      <div className="list">
        {checks.map((c) => (
          <Disclosure key={c.name} open={open === c.name} onToggle={() => setOpen(open === c.name ? null : c.name)}
            head={<>
              <span className={`mark ${c.ok ? "ok" : "bad"}`}>{c.ok ? Icon.check : Icon.cross}</span>
              <span className="grow">{c.name}</span>
              <span className="val">{c.value}</span>
            </>}>
            <p>{c.meaning}</p>
            <p className="small">Needs to be {c.limit}. {c.ok ? "This sample passed." : "This sample didn't pass, so no number is shown."}</p>
          </Disclosure>
        ))}
      </div>
    </section>
  );

  if (r.withheld || !r.score) {
    const why = engine.b.gate.reasons[r.withheld ?? ""] ?? r.detail ?? "";
    return (
      <div className="result">
        <motion.div className="dial-wrap" initial={{ scale: 0.9, opacity: 0 }} animate={{ scale: 1, opacity: 1 }} transition={spring}>
          <svg viewBox="0 0 300 300" width="100%" height="100%">
            <motion.path d={arc(0, 1)} stroke="var(--text-3)" strokeOpacity={0.5} strokeWidth={6} fill="none" strokeLinecap="round" strokeDasharray="0.5 11"
              animate={{ strokeDashoffset: [0, -23] }} transition={{ duration: 4, repeat: Infinity, ease: "linear" }} />
          </svg>
          <div className="dial-center" style={{ color: "var(--text-2)" }}>
            <div>
              <motion.div animate={{ opacity: [0.5, 1, 0.5] }} transition={{ duration: 3, repeat: Infinity }} style={{ display: "grid", placeItems: "center" }}>{Icon.pause}</motion.div>
              <div style={{ fontSize: 22, fontWeight: 700, color: "var(--text)", marginTop: 8 }}>No result</div>
              <div className="dial-label">{r.withheld ? r.withheld[0].toUpperCase() + r.withheld.slice(1) : ""}</div>
            </div>
          </div>
        </motion.div>
        <p className="sub" style={{ maxWidth: 460, textAlign: "center", margin: 0 }}>
          {why} The app only gives a number for samples like the ones it was tested on, because for anything else the
          number wouldn't be trustworthy. About 1 in 10 samples from a new hospital is held back like this.
        </p>
        <div className="stack">
          {checks.length > 0 && quality}
          {sample}
        </div>
        {actions}
      </div>
    );
  }

  const s = r.score;
  const pct = Math.round(s.percentile_in_subtype * 100);
  const parts = drivers(a, engine, reference);
  const base = baseline(a, engine);
  return (
    <div className="result">
      <Dial p={s.p_resistance} lo={s.p_site_low} hi={s.p_site_high} />
      <motion.div className="row" initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={{ ...spring, delay: 0.35 }}>
        <span className="capsule">{pct >= 50 ? `Higher than ${Math.min(pct, 99)}%` : `Lower than ${Math.min(100 - pct, 99)}%`} of {SUBTYPE_PLURAL[sub]}{" "}
        <Info label="How to read this">
          <p>The big number is the chance that some cancer is still there at surgery after chemotherapy. The opposite is a complete response, where none is left.</p>
          <p>The shaded band ({Math.round(s.p_site_low * 100)} to {Math.round(s.p_site_high * 100)}%) is the hospital range. Response rates differ between hospitals, so the exact number could shift. The comparison with other {SUBTYPE_PLURAL[sub]} is steadier.</p>
          <p>In a test on 732 new patients, given one patient who still had cancer after chemotherapy and one who didn't, the app gave the higher number to the first 64% of the time (AUROC 0.64). That's fine for research but not for deciding one person's treatment.</p>
          <p>The comparison is with {SUBTYPE_PLURAL[sub]} in the training data: lower means a better expected response.</p>
          {s.platform_centre !== "platform" && <p>This array wasn't in the training data, so subtype averages from other platforms were used.</p>}
        </Info></span>
      </motion.div>

      <div className="stack">
        <section className="group">
          <h3>What moved the number</h3>
          <div className="list">
            <Disclosure open={open === "base"} onToggle={() => setOpen(open === "base" ? null : "base")}
              head={<>
                <span className="arrow">·</span>
                <span className="grow"><span className="t">Starting point</span><span className="s">Average for {SUBTYPE_PLURAL[sub]}</span></span>
                <span className="val">{base.pct}%</span>
              </>}>
              <p>{base.detail}</p>
            </Disclosure>
            {parts.map((d) => (
              <Disclosure key={d.key} open={open === d.key} onToggle={() => setOpen(open === d.key ? null : d.key)}
                head={<>
                  <span className={`arrow ${d.points > 0 ? "up" : d.points < 0 ? "down" : ""}`}>{d.points > 0 ? "↑" : d.points < 0 ? "↓" : "·"}</span>
                  <span className="grow">
                    <span className="t">{d.title}</span>
                    {d.percentile !== null && <span className="s">{d.percentile >= 0.5 ? `Higher than ${Math.min(99, Math.round(d.percentile * 100))}%` : `Lower than ${Math.min(99, Math.round((1 - d.percentile) * 100))}%`} of {SUBTYPE_PLURAL[sub]}</span>}
                  </span>
                  <span className="val">{pointsLabel(d.points)}</span>
                </>}>
                <Paras text={d.detail} />
              </Disclosure>
            ))}
            {flags.map(([m, f]) => (
              <Disclosure key={m} open={open === m} onToggle={() => setOpen(open === m ? null : m)}
                head={<>
                  <span className="arrow warn">{Icon.warn}</span>
                  <span className="grow"><span className="t">{MARKERS[m]?.name ?? m} RNA is unusual for this subtype</span></span>
                  <span className="val">check</span>
                </>}>
                <p>{f.check?.includes("high") ? `The ${MARKERS[m]?.name} RNA level is higher than in most tumours that test negative for it.` : `The ${MARKERS[m]?.name} RNA level is lower than in most tumours that test positive for it.`} It doesn't change the number, but it may be worth checking the hospital test, because the subtype you chose does change it.</p>
              </Disclosure>
            ))}
          </div>
          <p className="foot">Each line shows how many percentage points it moved the chance, compared with an average tumour of the same subtype. Tap a line to read why.</p>
        </section>
        {sample}
        {quality}
      </div>
      {actions}
    </div>
  );
}

function SampleList({ a }: { a: Analysis }) {
  const s = a.setup;
  const rows: [string, string][] = [
    ["File", a.file],
    ...(a.sample ? [["Sample", a.samples > 1 ? `${a.sample} (1 of ${a.samples} in the file)` : a.sample] as [string, string]] : []),
    ["Subtype", SUBTYPE_SHORT[s.subtype]],
    ["Data", `${DATA_LABEL[s.inputType]}${s.inputType === "microarray_log2" ? `, ${PLATFORM_LABEL[s.platform] ?? s.platform}` : ""}`],
    ["Taxane", s.taxane ? "Yes" : "No"],
    ...(s.subtype === "HER2+" ? [["Anti-HER2 drug", s.antiHer2 ? "Yes" : "No"] as [string, string]] : []),
    ["Genes found", `${a.matched.toLocaleString()} of 18,030 (${a.idKind === "ensembl" ? "Ensembl IDs" : "gene symbols"})`],
    ["Analysed", a.at.toLocaleString(undefined, { dateStyle: "medium", timeStyle: "short" })],
  ];
  return (
    <section className="group">
      <h3>This sample</h3>
      <div className="list">
        {rows.map(([k, v]) => <div className="kv" key={k}><span>{k}</span><span>{v}</span></div>)}
      </div>
    </section>
  );
}
