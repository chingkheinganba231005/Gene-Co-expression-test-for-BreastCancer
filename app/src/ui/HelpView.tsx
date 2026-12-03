import { motion } from "framer-motion";
import { useState } from "react";
import { applyTheme, getTheme, switchVersion, type Layout, type Theme } from "../platform";
import { APP, APP_VERSION, HELP, RESEARCH_NAME } from "../text";
import { Disclosure, Segmented, spring } from "./controls";

export default function HelpView({ layout }: { layout: Layout }) {
  const [open, setOpen] = useState<string | null>("what");
  const [theme, setTheme] = useState<Theme>(getTheme());
  const other = layout === "mobile" ? "desktop" : "mobile";
  return (
    <div className="narrow">
      <h1 style={{ marginBottom: 6 }}>Help</h1>
      <p className="sub" style={{ marginTop: 0 }}>How to use {APP} and how to read what it shows. Tap a topic to open it.</p>
      <motion.section className="group" initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={spring}>
        <div className="list">
          {HELP.map((h) => (
            <Disclosure key={h.id} open={open === h.id} onToggle={() => setOpen(open === h.id ? null : h.id)}
              head={<span className="grow"><span className="t">{h.title}</span></span>}>
              {h.body.map((b, i) => Array.isArray(b)
                ? (h.id === "how" ? <ol key={i}>{b.map((x) => <li key={x}>{x}</li>)}</ol> : <ul key={i}>{b.map((x) => <li key={x}>{x}</li>)}</ul>)
                : <p key={i}>{b}</p>)}
            </Disclosure>
          ))}
        </div>
      </motion.section>

      <section className="group">
        <h3>Settings</h3>
        <div className="list">
          <div className="kv setting">
            <span>Appearance</span>
            <div style={{ width: 230 }}>
              <Segmented label="Appearance" value={theme} onChange={(t) => { setTheme(t); applyTheme(t); }}
                options={[{ value: "system", label: "Auto" }, { value: "light", label: "Light" }, { value: "dark", label: "Dark" }]} />
            </div>
          </div>
          <button className="kv link" onClick={() => switchVersion(other)}>
            <span>Layout</span><span className="accent">Switch to the {other} version</span>
          </button>
        </div>
      </section>

      <section className="group">
        <h3>About</h3>
        <div className="list">
          <div className="kv"><span>Version</span><span>{APP} {APP_VERSION}</span></div>
          <div className="kv"><span>Model</span><span>{RESEARCH_NAME}, frozen before testing</span></div>
          <div className="kv"><span>Use</span><span>Research only, not a medical device</span></div>
        </div>
      </section>
    </div>
  );
}
