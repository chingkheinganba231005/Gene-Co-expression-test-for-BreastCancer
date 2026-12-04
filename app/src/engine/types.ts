export type InputType = "rnaseq_counts" | "rnaseq_log2" | "microarray_log2";
export type Subtype = "HR+/HER2-" | "HER2+" | "TNBC";
export const SUBTYPES: Subtype[] = ["HR+/HER2-", "HER2+", "TNBC"];
export const PLATFORMS = ["RNA-seq", "GPL96", "GPL571", "GPL570", "GPL6884", "Agilent"] as const;
export const PLATFORM_LABEL: Record<string, string> = {
  "RNA-seq": "RNA-seq",
  GPL96: "Affymetrix U133A",
  GPL571: "Affymetrix U133A 2.0",
  GPL570: "Affymetrix U133 Plus 2.0",
  GPL6884: "Illumina HT-12",
  Agilent: "Agilent (I-SPY2 design)",
};

type Centres = Record<string, Record<string, Record<string, number>>>;

export type AntiHer2 = "none" | "single" | "dual" | "tdm1";

export interface Regimen {
  taxane: boolean;
  platinum: boolean;
  immunotherapy: boolean;
  antiHer2: AntiHer2; // ignored unless HER2+
}

export interface ModelSpec {
  version: string;
  created: string;
  /** Model A v2. Coefficients named "feature|HER2+" apply to HER2+ patients only. */
  score: {
    coef: Record<string, number>;
    cov_coef: Record<string, number>;
    C: number;
    subtype_intercepts: Record<string, number>;
    tau: number;
    centres: Centres;
    subtype_centres: Record<string, Record<string, number>>;
    training_core: Record<string, number[]>;
    training: { patients: number; cohorts: number; platforms: string[] };
  };
  /** every gene set scored for a sample: score signatures, gate features (v1 hubs) and network-v2 programmes */
  gene_sets: Record<string, string[]>;
  /** network-v2 stable programmes (background only) */
  modules: {
    gene_sets: Record<string, string[]>;
    names: Record<string, string>;
    centres: Centres;
    subtype_centres: Record<string, Record<string, number>>;
    sd: Record<string, number>;
  };
  anti_her2: AntiHer2[];
  platform_alias: Record<string, string>;
}

export interface GateSpec {
  features: string[];
  centres: Record<string, Record<string, number[]>>;
  subtype_centres: Record<string, number[]>;
  precision: number[][];
  ood_threshold: number;
  coherence_threshold: Record<string, number>;
  min_expressed_genes: number;
  reasons: Record<string, string>;
  patients: number;
}

export interface DrugEntry {
  marker: string;
  drug: string;
  fda_brand: string;
  fda_label_date: number | string;
  statement: string;
  hk_registered: boolean;
  hk_products: number;
  hk_db_updated: string;
  retrieved: string;
}

export interface MarkerSpec {
  markers: Record<string, string>;
  reference_quantiles: Record<string, Record<string, number[] | null>>;
  subtype_check_thresholds: Record<string, Record<string, { median_pos: number; median_neg: number }>>;
  subtype_check_shown: Record<string, Record<string, boolean>>;
  validation: Record<string, { auroc: number; ci_low: number; ci_high: number; pass: boolean | null }>;
  drugs: DrugEntry[];
  notice: string;
}

export type CoherenceSpec = Record<string, { genes: string[]; mu: number[]; sigma: number[]; w: number[] }>;

export interface UniverseSpec {
  ensembl: string[];
  symbol: string[];
  length: number[];
  loglen: number[];
  bin: number[];
  centers: number[];
}

export interface NetworkSpec {
  modules: { id: string; name: string; color: string; hubs: number }[]; // ids M1, M3, M8 (feature net_<id>)
  nodes: { id: string; symbol: string; module: string; kME: number; pos: [number, number, number] }[];
  edges: [number, number, number][];
}

/** Model B v1: relapse after surgery-first treatment (research only). Cox coefficients on centred values. */
export interface ModelBSpec {
  version: string;
  created: string;
  models: Record<"B0" | "B1", { coef: Record<string, number> }>;
  centres: Centres; // signatures, platform x subtype
  subtype_centres: Record<string, Record<string, number>>;
  clinical_centres: Record<string, Record<string, number>>;
  reference: Record<"B0" | "B1", Record<string, number[]>>; // 201 quantiles of the linear predictor, by subtype
  reference_patients: Record<string, number>;
  evidence: { development_dC: number[]; metabric_dC: number[]; metabric_C_B0: number; metabric_C_B1: number;
    metabric_patients: number; metabric_events: number };
}

/** Clinical inputs for Model B; null = unknown (contributes nothing). age in decades, T 1-3, N 0-2, grade 1-3, treatments 0/1. */
export interface Clinical {
  age: number | null;
  T: number | null;
  N: number | null;
  grade: number | null;
  chemo: number | null;
  endocrine: number | null;
  anti_her2: number | null;
}

export interface RelapseResult {
  lp_B0: number;
  lp_B1: number;
  parts: Record<string, number>; // log-hazard contribution of each B1 term
  platform_centre: string;
  percentile_B1: number;
  percentile_B0: number;
}

export interface Bundle {
  model: ModelSpec;
  modelB: ModelBSpec;
  gate: GateSpec;
  markers: MarkerSpec;
  coherence: CoherenceSpec;
  universe: UniverseSpec;
  network: NetworkSpec;
}

export interface PatientOptions {
  inputType: InputType;
  subtype: Subtype;
  platform: string;
  regimen: Regimen;
}

export interface MarkerResult {
  level: number | null;
  percentile_on_platform: number | null;
  check: string | null;
}

export interface Result {
  withheld: string | null;
  detail?: string;
  platform: string;
  features?: Record<string, number>;
  coherence?: Record<string, number>;
  coherence_median?: number;
  expressed_genes?: number;
  ood_d2?: number;
  score?: {
    lp: number;
    p_resistance: number;
    p_site_low: number;
    p_site_high: number;
    percentile_in_subtype: number;
    platform_centre: string;
  };
  drivers?: Record<string, number>; // log-odds contribution of each signature (centred), for this subtype
  covariates?: Record<string, number>; // log-odds contribution of each treatment term that applies
  modules?: Record<string, number>; // network-v2 programmes, in SDs from the platform x subtype centre
  markers?: Record<string, MarkerResult>;
  hubRanks?: Float64Array; // per network node: the patient's within-sample rank (0..1), for the 3D view
  genesMatched?: number;
}
