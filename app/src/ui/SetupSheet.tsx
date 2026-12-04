import { AnimatePresence, motion } from "framer-motion";
import { useEffect, useState } from "react";
import type { ParsedTable } from "../engine/parse";
import { PLATFORM_LABEL, type AntiHer2, type InputType, type Regimen, type Subtype } from "../engine/types";
import { ANTI_HER2_LABEL } from "../text";
import { Button, Info, Segmented, Sheet, Toggle, spring } from "./controls";

export interface Setup {
  sample: number;
  subtype: Subtype;
  inputType: InputType;
  platform: string;
  regimen: Regimen;
}

type DataKind = "counts" | "log2" | "array";
const KIND_TO_INPUT: Record<DataKind, InputType> = { counts: "rnaseq_counts", log2: "rnaseq_log2", array: "microarray_log2" };
const ARRAYS = ["GPL96", "GPL571", "GPL570", "GPL6884", "Agilent"];

export default function SetupSheet({ table, onClose, onAnalyse }: {
  table: { t: ParsedTable; name: string; preset?: Partial<Setup> } | null;
  onClose: () => void; onAnalyse: (s: Setup) => void;
}) {
  const [s, set] = useState<Setup>({ sample: 0, subtype: "HR+/HER2-", inputType: "rnaseq_counts", platform: "RNA-seq",
    regimen: { taxane: true, platinum: false, immunotherapy: false, antiHer2: "single" } });
  useEffect(() => {
    if (!table) return;
    const it = table.preset?.inputType ?? table.t.guess;
    set((p) => ({ ...p, sample: 0, inputType: it, platform: table.preset?.platform ?? (it === "microarray_log2" ? "GPL570" : "RNA-seq"),
      subtype: table.preset?.subtype ?? p.subtype }));
  }, [table]);
  const kind: DataKind = s.inputType === "rnaseq_counts" ? "counts" : s.inputType === "rnaseq_log2" ? "log2" : "array";
  const few = table && table.t.matched < 8000;

  return (
    <Sheet open={!!table} onClose={onClose}>
      {table && (
        <>
          <h2 style={{ marginBottom: 2 }}>About this sample</h2>
          <p className="small" style={{ margin: 0 }}>
            Found {table.t.matched.toLocaleString()} of the 18,030 genes the model uses ({table.t.idKind === "ensembl" ? "Ensembl IDs" : "gene symbols"}).
            {few && <span style={{ color: "var(--warn)" }}> That's fewer than expected, so the result may be held back.</span>}
          </p>

          {table.t.samples.length > 1 && (
            <div className="field">
              <div className="field-label">Sample</div>
              <select className="native" value={s.sample} onChange={(e) => set({ ...s, sample: +e.target.value })}>
                {table.t.samples.map((n, i) => <option key={i} value={i}>{n}</option>)}
              </select>
            </div>
          )}

          <div className="field">
            <div className="field-label">Clinical subtype <Info label="About the subtype">
              The subtype from the hospital's pathology report, based on the hormone receptor (ER and PR) and HER2 tests.
              HR+ / HER2− means ER or PR positive and HER2 negative. Triple-negative means all three are negative.
              The app compares the tumour with others of the same subtype, so this matters.
            </Info></div>
            <Segmented label="Clinical subtype" value={s.subtype} onChange={(v) => set({ ...s, subtype: v })}
              options={[{ value: "HR+/HER2-", label: "HR+ / HER2−" }, { value: "HER2+", label: "HER2+" }, { value: "TNBC", label: "Triple-negative" }]} />
          </div>

          <div className="field">
            <div className="field-label">Data <Info label="About the data type">
              The app guessed this from the numbers in the file. Please check it.
              <ul className="tight">
                <li><b>RNA-seq counts</b>: raw read counts, whole numbers.</li>
                <li><b>RNA-seq log2</b>: log2 of counts or counts per million.</li>
                <li><b>Microarray</b>: normalised log2 values. Pick the array below.</li>
              </ul>
              TPM and FPKM values don't work.
            </Info></div>
            <Segmented label="Data type" value={kind}
              onChange={(v) => set({ ...s, inputType: KIND_TO_INPUT[v], platform: v === "array" ? (ARRAYS.includes(s.platform) ? s.platform : "GPL570") : "RNA-seq" })}
              options={[{ value: "counts", label: "RNA-seq counts" }, { value: "log2", label: "RNA-seq log2" }, { value: "array", label: "Microarray" }]} />
            <AnimatePresence initial={false}>
              {kind === "array" && (
                <motion.div initial={{ opacity: 0, height: 0 }} animate={{ opacity: 1, height: "auto" }} exit={{ opacity: 0, height: 0 }} transition={spring} style={{ overflow: "hidden" }}>
                  <select className="native" style={{ marginTop: 10 }} value={s.platform} onChange={(e) => set({ ...s, platform: e.target.value })} aria-label="Array platform">
                    {ARRAYS.map((p) => <option key={p} value={p}>{PLATFORM_LABEL[p]}</option>)}
                  </select>
                </motion.div>
              )}
            </AnimatePresence>
          </div>

          <div className="field">
            <div className="field-label">Planned treatment <Info label="About the treatment">
              The drugs planned before surgery. Taxanes are paclitaxel and docetaxel; platinum drugs are carboplatin and
              cisplatin; immunotherapy means a checkpoint drug such as pembrolizumab. Each changes the expected chance,
              because response rates differed with them in the training studies.
            </Info></div>
            <Toggle label="Taxane" on={s.regimen.taxane} onChange={(v) => set({ ...s, regimen: { ...s.regimen, taxane: v } })} />
            <Toggle label="Platinum" on={s.regimen.platinum} onChange={(v) => set({ ...s, regimen: { ...s.regimen, platinum: v } })} />
            <Toggle label="Immunotherapy" on={s.regimen.immunotherapy} onChange={(v) => set({ ...s, regimen: { ...s.regimen, immunotherapy: v } })} />
            <AnimatePresence initial={false}>
              {s.subtype === "HER2+" && (
                <motion.div initial={{ opacity: 0, height: 0 }} animate={{ opacity: 1, height: "auto" }} exit={{ opacity: 0, height: 0 }} transition={spring} style={{ overflow: "hidden" }}>
                  <div className="field-label" style={{ marginTop: 10 }}>Anti-HER2 therapy</div>
                  <select className="native" value={s.regimen.antiHer2} aria-label="Anti-HER2 therapy"
                    onChange={(e) => set({ ...s, regimen: { ...s.regimen, antiHer2: e.target.value as AntiHer2 } })}>
                    {(["single", "dual", "tdm1", "none"] as AntiHer2[]).map((k) => <option key={k} value={k}>{ANTI_HER2_LABEL[k]}</option>)}
                  </select>
                </motion.div>
              )}
            </AnimatePresence>
          </div>

          <div className="row" style={{ justifyContent: "stretch", marginTop: 22 }}>
            <div style={{ flex: 1 }} />
            <Button kind="secondary" large onClick={onClose}>Cancel</Button>
            <Button large onClick={() => onAnalyse(s)}>Analyse</Button>
          </div>
        </>
      )}
    </Sheet>
  );
}
