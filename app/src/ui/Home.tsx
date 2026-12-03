import { AnimatePresence, motion } from "framer-motion";
import { useRef, useState } from "react";
import { appRoot, type Layout } from "../platform";
import type { Demo } from "../bundle";
import { FILE_FORMAT } from "../text";
import { Button, Icon, Info, spring } from "./controls";

export function FileFormatInfo() {
  return (
    <Info wide label="What file do I need?">
      <b>What file do I need?</b>
      <ul className="tight">{FILE_FORMAT.short.map((t) => <li key={t}>{t}</li>)}</ul>
      <div className="small" style={{ marginBottom: 4 }}>A file with two samples could start like this:</div>
      <pre className="example">{FILE_FORMAT.example}</pre>
      <div className="small">
        Save it as .csv, .tsv or .txt. There's more detail under Help, in Preparing your file.{" "}
        <a href={appRoot() + "bundle/demos/demo_GSE341672.tsv"} download="genesis-example.tsv">Download an example file</a>.
      </div>
    </Info>
  );
}

export default function Home({ demos, onFile, onDemo, error, layout }: {
  demos: Demo[]; onFile: (text: string, name: string) => void; onDemo: (d: Demo) => void; error: string | null; layout: Layout;
}) {
  const mobile = layout === "mobile";
  const [over, setOver] = useState(false);
  const [showDemos, setShowDemos] = useState(false);
  const input = useRef<HTMLInputElement>(null);
  const read = async (f: File | undefined) => f && onFile(await f.text(), f.name);

  return (
    <div className="home">
      <motion.div className={`drop ${over ? "over" : ""}`} animate={{ scale: over ? 1.02 : 1 }} transition={spring}
        onDragOver={(e) => { e.preventDefault(); setOver(true); }} onDragLeave={() => setOver(false)}
        onDrop={(e) => { e.preventDefault(); setOver(false); read(e.dataTransfer.files[0]); }}>
        <div>
          <motion.div className="drop-icon" animate={{ y: over ? -6 : [0, -4, 0] }}
            transition={over ? spring : { duration: 3.2, repeat: Infinity, ease: "easeInOut" }}>{Icon.upload}</motion.div>
          <h1>{mobile ? "Open an expression file" : "Drop an expression file here"}</h1>
          <p className="sub" style={{ margin: "8px 0 22px", display: "flex", gap: 6, alignItems: "center", justifyContent: "center", flexWrap: "wrap" }}>
            <span>Gene expression of one tumour biopsy, as a CSV or TSV table.</span> <FileFormatInfo />
          </p>
          <div className="row">
            <Button onClick={() => input.current?.click()}>Choose File</Button>
            <Button kind="secondary" onClick={() => setShowDemos((s) => !s)}>Try a Sample</Button>
          </div>
          <AnimatePresence>
            {showDemos && (
              <motion.div initial={{ opacity: 0, height: 0 }} animate={{ opacity: 1, height: "auto" }} exit={{ opacity: 0, height: 0 }}
                transition={spring} style={{ overflow: "hidden" }}>
                <div style={{ display: "grid", gap: 8, marginTop: 18 }}>
                  {demos.map((d, i) => (
                    <motion.button key={d.file} className="chip" style={{ justifyContent: "space-between" }}
                      initial={{ opacity: 0, y: 8 }} animate={{ opacity: 1, y: 0 }} transition={{ ...spring, delay: i * 0.05 }}
                      whileHover={{ scale: 1.015 }} whileTap={{ scale: 0.97 }} onClick={() => onDemo(d)}>
                      <b>{d.title}</b><span className="small">{d.source}</span>
                    </motion.button>
                  ))}
                </div>
              </motion.div>
            )}
          </AnimatePresence>
          {error && <p className="small" style={{ color: "var(--warn)", marginTop: 14 }}>{error}</p>}
        </div>
        <input ref={input} type="file" accept=".csv,.tsv,.txt,.tab" hidden onChange={(e) => { read(e.target.files?.[0]); e.target.value = ""; }} />
      </motion.div>
    </div>
  );
}
