import { AnimatePresence, MotionConfig, motion } from "framer-motion";
import { useEffect, useMemo, useState } from "react";
import { demoText, loadBundle, type Demo } from "./bundle";
import type { ReferenceSpec } from "./insight";
import { APP } from "./text";
import { Engine } from "./engine/engine";
import { parseTable, type ParsedTable } from "./engine/parse";
import type { Clinical, InputType, Result, Subtype } from "./engine/types";
import type { Layout } from "./platform";
import { Icon } from "./ui/controls";
import Home from "./ui/Home";
import MarkersView from "./ui/MarkersView";
import HelpView from "./ui/HelpView";
import ModulesView from "./ui/ModulesView";
import RelapseView, { EMPTY_CLINICAL } from "./ui/RelapseView";
import ResultView from "./ui/ResultView";
import SetupSheet, { type Setup } from "./ui/SetupSheet";

type View = "analyse" | "result" | "relapse" | "modules" | "markers" | "help";
const NAV: { id: View; label: string; needsResult: boolean }[] = [
  { id: "analyse", label: "Analyse", needsResult: false },
  { id: "result", label: "Result", needsResult: true },
  { id: "relapse", label: "Relapse", needsResult: true },
  { id: "modules", label: "Modules", needsResult: false },
  { id: "markers", label: "Markers", needsResult: true },
  { id: "help", label: "Help", needsResult: false },
];

export interface Analysis {
  result: Result;
  setup: Setup;
  name: string; // what the title bar shows: the sample column when the file has several, else the file name
  file: string;
  sample: string | null;
  samples: number;
  idKind: "ensembl" | "symbol";
  matched: number;
  at: Date;
}

export default function App({ layout }: { layout: Layout }) {
  const [engine, setEngine] = useState<Engine | null>(null);
  const [demos, setDemos] = useState<Demo[]>([]);
  const [reference, setReference] = useState<ReferenceSpec | undefined>();
  const [error, setError] = useState<string | null>(null);
  const [view, setView] = useState<View>("analyse");
  const isMobile = layout === "mobile";
  const [table, setTable] = useState<{ t: ParsedTable; name: string; preset?: Partial<Setup> } | null>(null);
  const [analysis, setAnalysis] = useState<Analysis | null>(null);
  const [clin, setClin] = useState<Clinical>(EMPTY_CLINICAL);

  useEffect(() => {
    loadBundle().then(({ bundle, demos, reference }) => { setEngine(new Engine(bundle)); setDemos(demos); setReference(reference); })
      .catch((e) => setError(String(e)));
  }, []);

  const open = (text: string, name: string, preset?: Partial<Setup>) => {
    if (!engine) return;
    try {
      setTable({ t: parseTable(text, engine), name, preset });
      setView("analyse");
      setError(null);
    } catch (e) {
      setError((e as Error).message);
    }
  };
  const openDemo = async (d: Demo) => open(await demoText(d), d.file.split("/").pop() ?? d.title, {
    subtype: d.subtype as Subtype, inputType: d.input_type as InputType, platform: d.platform,
  });
  const analyse = (s: Setup) => {
    if (!engine || !table) return;
    const result = engine.run(table.t.values(s.sample), {
      inputType: s.inputType, subtype: s.subtype, platform: s.platform, regimen: s.regimen,
    }, table.t.inputMin(s.sample));
    result.genesMatched = table.t.matched;
    const many = table.t.samples.length > 1;
    setAnalysis({ result, setup: s, name: many ? table.t.samples[s.sample] : table.name.replace(/\.[^.]+$/, ""), file: table.name,
      sample: many || !/^(sample ?\d*|values?|counts?|expression|expr|intensity|signal|log2.*)$/i.test(table.t.samples[s.sample].trim()) ? table.t.samples[s.sample] : null, samples: table.t.samples.length,
      idKind: table.t.idKind, matched: table.t.matched, at: new Date() });
    setClin(EMPTY_CLINICAL);
    setTable(null);
    setView("result");
  };

  const title = useMemo(() => (analysis && view !== "analyse" && view !== "help" ? analysis.name : APP), [analysis, view]);

  return (
    <MotionConfig reducedMotion="user">
      <Backdrop />
      <div className="stage">
        <motion.div className="window" initial={{ opacity: 0, scale: 0.96, y: 10 }} animate={{ opacity: 1, scale: 1, y: 0 }}
          transition={{ type: "spring", stiffness: 200, damping: 26 }}>
          <nav className="sidebar" aria-label="Sections">
            {!isMobile && <div className="traffic" aria-hidden><span style={{ background: "#ff5f57" }} /><span style={{ background: "#febc2e" }} /><span style={{ background: "#28c840" }} /></div>}
            {NAV.map((n) => {
              const disabled = n.needsResult && !analysis;
              const active = view === n.id;
              return (
                <motion.button key={n.id} className="side-item" aria-disabled={disabled} aria-current={active ? "page" : undefined}
                  whileTap={disabled ? undefined : { scale: 0.97 }} onClick={() => !disabled && setView(n.id)}>
                  {active && <motion.span className="pill" layoutId="side-pill" transition={{ type: "spring", stiffness: 500, damping: 38 }} />}
                  {Icon[n.id]}
                  <span>{n.label}</span>
                </motion.button>
              );
            })}
            <div className="side-foot">Runs on this device.<br />Nothing is uploaded.</div>
          </nav>
          <main className="main">
            <div className="titlebar"><AnimatePresence mode="wait"><motion.span key={title} initial={{ opacity: 0, y: 4 }} animate={{ opacity: 1, y: 0 }} exit={{ opacity: 0, y: -4 }}>{title}</motion.span></AnimatePresence></div>
            <div className="content">
              {!engine ? (
                <div className="splash">{error ?? "Loading model…"}</div>
              ) : (
                <AnimatePresence mode="popLayout" initial={false}>
                  <motion.section key={view} className="view" initial={{ opacity: 0, y: 10 }}
                    animate={{ opacity: 1, y: 0 }} exit={{ opacity: 0, y: -6 }}
                    transition={{ duration: 0.18, ease: [0.2, 0.8, 0.2, 1] }}>
                    {view === "analyse" && <Home demos={demos} onFile={open} onDemo={openDemo} error={error} layout={layout} />}
                    {view === "result" && analysis && <ResultView a={analysis} engine={engine} reference={reference} onNew={() => setView("analyse")} />}
                    {view === "relapse" && analysis && <RelapseView engine={engine} a={analysis} clin={clin} setClin={setClin} />}
                    {view === "modules" && <ModulesView engine={engine} a={analysis} reference={reference} />}
                    {view === "markers" && analysis && <MarkersView engine={engine} a={analysis} />}
                    {view === "help" && <HelpView layout={layout} />}
                  </motion.section>
                </AnimatePresence>
              )}
            </div>
            <div className="notice">Research use only · not for diagnosis or treatment decisions</div>
            {engine && <SetupSheet table={table} onClose={() => setTable(null)} onAnalyse={analyse} />}
          </main>
        </motion.div>
      </div>
    </MotionConfig>
  );
}

/** Soft colour fields behind the window. Static on purpose: moving them made the browser redraw the whole window every frame. */
function Backdrop() {
  const blobs = [
    { c: "var(--bg-a)", x: "-4vw", y: "-9vh" },
    { c: "var(--bg-b)", x: "48vw", y: "47vh" },
    { c: "var(--bg-c)", x: "17vw", y: "45vh" },
  ];
  return (
    <div className="backdrop" aria-hidden>
      {blobs.map((b, i) => <div key={i} className="blob" style={{ background: b.c, ["--x" as string]: b.x, ["--y" as string]: b.y }} />)}
    </div>
  );
}
