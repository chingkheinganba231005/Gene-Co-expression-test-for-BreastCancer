import { motion, useSpring, useTransform } from "framer-motion";
import { useEffect } from "react";
import type { Analysis } from "../App";
import type { Engine } from "../engine/engine";
import { Button, Icon, Info, spring } from "./controls";

const SUB_LABEL: Record<string, string> = { "HR+/HER2-": "HR+ / HER2−", "HER2+": "HER2+", TNBC: "triple-negative" };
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

export default function ResultView({ a, engine, onNew }: { a: Analysis; engine: Engine; onNew: () => void }) {
  const r = a.result;
  const sub = SUB_LABEL[a.setup.subtype];
  const flags = Object.entries(r.markers ?? {}).filter(([, m]) => m.check);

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
              <div style={{ fontSize: 22, fontWeight: 700, color: "var(--text)", marginTop: 8 }}>Score withheld</div>
              <div className="dial-label">{r.withheld ? r.withheld[0].toUpperCase() + r.withheld.slice(1) : ""}</div>
            </div>
          </div>
        </motion.div>
        <p className="sub" style={{ maxWidth: 420, textAlign: "center", margin: 0 }}>
          {why} The model only scores samples like the ones it was tested on. <Info>
            {r.withheld === "unlike the training samples" && <>Distance from training samples: {r.ood_d2?.toFixed(1)} (limit {engine.b.gate.ood_threshold.toFixed(1)}).</>}
            {r.withheld === "module structure lost" && <>Co-expression coherence: {r.coherence_median?.toFixed(3)} (limit for this platform {engine.b.gate.coherence_threshold[r.platform]?.toFixed(3)}).</>}
            {r.withheld === "too few genes detected" && <>Genes detected: {r.expressed_genes?.toLocaleString()} (minimum {Math.round(engine.b.gate.min_expressed_genes).toLocaleString()}).</>}
            {r.withheld === "too few genes measured" && r.detail}
            <br />About 1 in 10 samples from a new hospital is withheld.
          </Info>
        </p>
        <Button kind="secondary" onClick={onNew}>New Analysis</Button>
      </div>
    );
  }

  const s = r.score;
  const pct = Math.round(s.percentile_in_subtype * 100);
  const drivers = Object.entries(r.drivers ?? {}).map(([k, v]) => ({ k, v, name: k === "prolif" ? "Proliferation" : "Immune activity" }));
  return (
    <div className="result">
      <Dial p={s.p_resistance} lo={s.p_site_low} hi={s.p_site_high} />
      <motion.div className="row" initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={{ ...spring, delay: 0.35 }}>
        <span className="capsule">{pct >= 50 ? `Higher than ${pct}%` : `Lower than ${100 - pct}%`} of {sub} patients</span>
        <Info>
          <b>Probability</b> of residual disease after neoadjuvant chemotherapy, rather than a complete response.
          The light band is the <b>site range</b> ({Math.round(s.p_site_low * 100)}–{Math.round(s.p_site_high * 100)}%): outcome rates differ between hospitals, so the absolute number can shift.
          The <b>rank among {sub} patients</b> is the more reliable output.
          <br /><br />Independent test: AUROC 0.64 (732 patients). Modest — for research, not for individual decisions.
          {s.platform_centre !== "platform" && <><br /><br />This platform was not in training; subtype references were used.</>}
        </Info>
      </motion.div>
      <motion.div className="chips" initial="h" animate="s" variants={{ s: { transition: { staggerChildren: 0.08, delayChildren: 0.5 } } }}>
        {drivers.map((d) => (
          <motion.div key={d.k} className="chip" variants={{ h: { opacity: 0, y: 10, scale: 0.96 }, s: { opacity: 1, y: 0, scale: 1 } }} transition={spring}>
            <span style={{ fontSize: 16, color: d.v > 0 ? "#ff9f0a" : "#30d158" }}>{d.v > 0 ? "↑" : "↓"}</span>
            <span><b>{d.name}</b> {d.v > 0 ? "raises" : "lowers"} it</span>
          </motion.div>
        ))}
        {flags.length > 0 && (
          <motion.div className="chip" variants={{ h: { opacity: 0, y: 10 }, s: { opacity: 1, y: 0 } }} transition={spring} style={{ color: "var(--warn)" }}>
            {Icon.warn}<span>{flags.length === 1 ? "A marker is" : "Markers are"} unusual for the stated subtype</span>
          </motion.div>
        )}
      </motion.div>
      <p className="small" style={{ margin: 0 }}>{r.genesMatched?.toLocaleString()} genes · {a.setup.taxane ? "taxane regimen" : "no taxane"}{a.setup.subtype === "HER2+" ? (a.setup.antiHer2 ? " · anti-HER2" : " · no anti-HER2") : ""}</p>
      <Button kind="secondary" onClick={onNew}>New Analysis</Button>
    </div>
  );
}
