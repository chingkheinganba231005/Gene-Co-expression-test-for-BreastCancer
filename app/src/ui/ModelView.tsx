import { motion } from "framer-motion";
import type { Engine } from "../engine/engine";
import { switchVersion, type Layout } from "../platform";
import { spring } from "./controls";

export default function ModelView({ engine, layout }: { engine: Engine; layout: Layout }) {
  const m = engine.b.model;
  const stats = [
    { v: "0.64", k: "AUROC on 732 unseen patients", s: "locked test, run once" },
    { v: m.c1.training.patients.toLocaleString(), k: "training patients", s: `${m.c1.training.cohorts} cohorts · 5 platforms` },
    { v: "1 in 10", k: "samples withheld", s: "when unlike training or degraded" },
    { v: "0 bytes", k: "uploaded", s: "everything runs on this device" },
  ];
  return (
    <>
      <h1>Model A <span style={{ color: "var(--text-3)", fontWeight: 600 }}>v1</span></h1>
      <p className="sub" style={{ maxWidth: 620 }}>
        Estimates, from a pre-treatment breast tumour biopsy, the chance of residual disease after neoadjuvant
        chemotherapy. It combines a proliferation and an immune signature with subtype and treatment.
      </p>
      <motion.div className="stats" initial="h" animate="s" variants={{ s: { transition: { staggerChildren: 0.06 } } }}>
        {stats.map((x) => (
          <motion.div key={x.k} className="card stat" variants={{ h: { opacity: 0, y: 12 }, s: { opacity: 1, y: 0 } }} transition={spring}>
            <div className="v">{x.v}</div><div style={{ fontSize: 13.5, fontWeight: 500 }}>{x.k}</div><div className="small">{x.s}</div>
          </motion.div>
        ))}
      </motion.div>
      <h2>Limitations</h2>
      <ul className="plain">
        <li>Modest discrimination; not suitable for individual treatment decisions.</li>
        <li>Absolute probabilities vary between hospitals; the rank within subtype is more reliable.</li>
        <li>Adding platinum lowers residual disease more than the model expects.</li>
        <li>Trained on public, mostly North American and European cohorts.</li>
        <li>Co-expression modules explain the tumour but did not improve prediction in three tests.</li>
      </ul>
      <p className="small" style={{ marginTop: 22 }}>Frozen {m.created} · research use only · not a medical device.</p>
      <button className="switch-link" onClick={() => switchVersion(layout === "mobile" ? "desktop" : "mobile")}>
        Switch to the {layout === "mobile" ? "desktop" : "mobile"} version
      </button>
    </>
  );
}
