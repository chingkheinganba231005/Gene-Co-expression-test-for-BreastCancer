import type { Bundle } from "./engine/types";
import { appRoot } from "./platform";

export interface Demo { file: string; title: string; subtype: string; platform: string; input_type: string; source: string }

export async function loadBundle(): Promise<{ bundle: Bundle; demos: Demo[] }> {
  const base = appRoot() + "bundle/";
  const get = (f: string) => fetch(base + f).then((r) => { if (!r.ok) throw new Error(f); return r.json(); });
  const [model, gate, markers, coherence, universe, network, demos] = await Promise.all(
    ["model.json", "gate.json", "markers.json", "coherence.json", "universe.json", "network.json", "demos.json"].map(get));
  return { bundle: { model, gate, markers, coherence, universe, network }, demos };
}

export const demoText = (d: Demo) => fetch(appRoot() + "bundle/" + d.file).then((r) => r.text());
