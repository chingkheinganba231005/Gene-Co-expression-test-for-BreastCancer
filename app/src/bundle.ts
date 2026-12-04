import type { Bundle } from "./engine/types";
import type { ReferenceSpec } from "./insight";
import { appRoot } from "./platform";

export interface Demo { file: string; title: string; subtype: string; platform: string; input_type: string; source: string }

export async function loadBundle(): Promise<{ bundle: Bundle; demos: Demo[]; reference?: ReferenceSpec }> {
  const base = appRoot() + "bundle/";
  const get = (f: string) => fetch(base + f).then((r) => { if (!r.ok) throw new Error(f); return r.json(); });
  const [model, gate, markers, coherence, universe, network, demos, modelB] = await Promise.all(
    ["model.json", "gate.json", "markers.json", "coherence.json", "universe.json", "network.json", "demos.json",
      "model_b.json"].map(get));
  const reference = await get("reference.json").catch(() => undefined);
  return { bundle: { model, modelB, gate, markers, coherence, universe, network }, demos, reference };
}

export const demoText = (d: Demo) => fetch(appRoot() + "bundle/" + d.file).then((r) => r.text());
