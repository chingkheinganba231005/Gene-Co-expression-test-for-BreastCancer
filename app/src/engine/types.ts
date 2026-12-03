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

export interface ModelSpec {
  version: string;
  created: string;
  c1: {
    features: string[];
    coef: Record<string, number>;
    cov_coef: Record<string, number>;
    C: number;
    subtype_intercepts: Record<string, number>;
    tau: number;
    centres: Centres;
    subtype_centres: Record<string, Record<string, number>>;
    training_core: Record<string, number[]>;
    gene_sets: Record<string, string[]>;
    training: { patients: number; cohorts: number; platforms: string[] };
  };
  c2: {
    features: string[];
    gene_sets: Record<string, string[]>;
    centres: Centres;
    subtype_centres: Record<string, Record<string, number>>;
  };
  module_sd: Record<string, number>;
  module_names: Record<string, string>;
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
  modules: { id: string; name: string; color: string; hubs: number }[];
  nodes: { id: string; symbol: string; module: string; kME: number; pos: [number, number, number] }[];
  edges: [number, number, number][];
}

export interface Bundle {
  model: ModelSpec;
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
  noTaxane: boolean;
  her2NoAntiHer2: boolean;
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
  drivers?: Record<string, number>;
  modules?: Record<string, number>;
  markers?: Record<string, MarkerResult>;
  hubRanks?: Float64Array; // per network node: the patient's within-sample rank (0..1), for the 3D view
  genesMatched?: number;
}
