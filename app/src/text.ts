// Everything the app says in words lives here, so the wording stays consistent between the screens,
// the Help tab and the PDF report.
import type { AntiHer2, Regimen, Subtype } from "./engine/types";

export const APP = "Genesis";
export const APP_VERSION = "2.1";
export const RESEARCH_NAME = "Model A v2";

export const SUBTYPE_SHORT: Record<Subtype, string> = { "HR+/HER2-": "HR+ / HER2−", "HER2+": "HER2+", TNBC: "Triple-negative" };
/** "of triple-negative tumours" style wording */
export const SUBTYPE_PLURAL: Record<Subtype, string> = {
  "HR+/HER2-": "HR+ / HER2− tumours",
  "HER2+": "HER2+ tumours",
  TNBC: "triple-negative tumours",
};
export const SUBTYPE_ONE: Record<Subtype, string> = {
  "HR+/HER2-": "an HR+ / HER2− tumour",
  "HER2+": "a HER2+ tumour",
  TNBC: "a triple-negative tumour",
};

export const DATA_LABEL: Record<string, string> = {
  rnaseq_counts: "RNA-seq, raw counts",
  rnaseq_log2: "RNA-seq, log2 values",
  microarray_log2: "Microarray, log2 values",
};

// ------------------------------------------------------------------ the signatures in the score
export interface Explainer { title: string; what: string; high: string; low: string; genes?: string }

export type Signature = "prolif" | "immune" | "her2amp" | "er";
/** her2amp and er are used for HER2+ tumours only */
export const HER2_ONLY: Signature[] = ["her2amp", "er"];

export const SIGNATURES: Record<Signature, Explainer> = {
  prolif: {
    title: "Cell division",
    what: "11 genes that go up when cells divide, including MKI67 (the gene behind the Ki-67 test), CCNB1 and BIRC5.",
    high: "Chemotherapy works best on cells that are dividing, so a tumour with a lot of cell division is more likely to disappear completely.",
    low: "With fewer cells dividing, chemotherapy has less to work on, so some cancer is more likely to be left at surgery.",
  },
  immune: {
    title: "Immune activity",
    what: "18 genes made by active immune cells, mostly killer T cells, such as CD8A, CXCL9 and LAG3.",
    high: "Tumours with many immune cells respond better to chemotherapy. Once the drugs damage the cancer cells, the immune system seems to help clear them.",
    low: "Tumours with few immune cells respond less well to chemotherapy on average.",
  },
  her2amp: {
    title: "HER2 amplification",
    what: "5 genes that sit next to each other on chromosome 17 and are copied together when the HER2 gene is amplified: ERBB2 (HER2 itself), GRB7, STARD3, PGAP3 and MIEN1. Used for HER2+ tumours only.",
    high: "A strongly amplified HER2 region means the tumour depends on HER2, so anti-HER2 drugs such as trastuzumab work better and complete response is more likely.",
    low: "A weaker HER2 signal means the tumour depends less on HER2, so anti-HER2 drugs have less to act on.",
  },
  er: {
    title: "Estrogen signalling",
    what: "10 genes switched on by the estrogen receptor, such as ESR1, PGR, GATA3 and FOXA1. Used for HER2+ tumours only.",
    high: "HER2+ tumours that also run on estrogen respond less completely to chemotherapy and anti-HER2 drugs, so some cancer is more likely to be left at surgery.",
    low: "Little estrogen signalling. HER2+ tumours like this respond completely more often.",
  },
};

// ------------------------------------------------------------------ treatment
export const ANTI_HER2_LABEL: Record<AntiHer2, string> = {
  none: "None", single: "Trastuzumab", dual: "Trastuzumab + pertuzumab", tdm1: "T-DM1",
};

/** The treatment terms of the model, in plain words (shown when they apply). */
export const TREATMENT: Record<string, { title: string; detail: string }> = {
  no_taxane: { title: "No taxane planned", detail: "In the training data, patients whose chemotherapy didn't include a taxane (paclitaxel or docetaxel) more often had cancer left at surgery." },
  her2_no_antiher2: { title: "No anti-HER2 drug planned", detail: "HER2+ patients who didn't get an anti-HER2 drug such as trastuzumab more often had cancer left at surgery in the training data." },
  platinum: { title: "Platinum drug planned", detail: "Adding carboplatin or cisplatin raised the complete response rate in randomised studies in the training data." },
  immunotherapy: { title: "Immunotherapy planned", detail: "Adding an immune checkpoint drug such as pembrolizumab raised the complete response rate in the training data." },
  her2_dual: { title: "Two anti-HER2 drugs", detail: "Trastuzumab together with pertuzumab (or lapatinib) gave more complete responses than trastuzumab alone in the training data." },
  her2_tdm1: { title: "T-DM1 planned", detail: "T-DM1 (trastuzumab emtansine) carries chemotherapy into HER2+ cells. In the training data it went with more complete responses than trastuzumab alone." },
};

export function regimenRows(subtype: Subtype, r: Regimen): [string, string][] {
  return [
    ["Taxane", r.taxane ? "Yes" : "No"],
    ["Platinum", r.platinum ? "Yes" : "No"],
    ["Immunotherapy", r.immunotherapy ? "Yes" : "No"],
    ...(subtype === "HER2+" ? [["Anti-HER2", ANTI_HER2_LABEL[r.antiHer2]] as [string, string]] : []),
  ];
}

// ------------------------------------------------------------------ co-expression modules
export interface ModuleText extends Explainer { short: string; label: string; reliable?: "high" | "medium" | "low" }

export const RELIABILITY = {
  high: "Reliable. This programme came back almost unchanged when we rebuilt the map 20 times from resampled studies and patients.",
  medium: "Fairly reliable. Most of this programme came back when we rebuilt the map from resampled studies and patients.",
  low: "Borderline. When this programme forms it is clear, but in about a quarter of rebuilt maps it didn't form at all, so read it with care.",
};

/** The three programmes of network v2 that passed the stability check (5 others were dropped). */
export const MODULES: Record<string, ModuleText> = {
  M1: {
    title: "Immune cells", short: "Immune", label: "allograft rejection (Hallmark)", reliable: "high",
    what: "Genes switched on in white blood cells, such as CD48, CD53 and IL10RA. It overlaps the immune activity signature used in the score.",
    high: "Many immune cells have moved into the tumour. In triple-negative and HER2+ breast cancer this usually goes with a better response to chemotherapy.",
    low: "Few immune cells in the tumour. Doctors sometimes call these tumours immune-cold.",
  },
  M3: {
    title: "Cell cycle", short: "Cell cycle", label: "E2F targets (Hallmark)", reliable: "medium",
    what: "Genes a cell needs to copy its DNA and split in two, such as CDK1, CCNA2 and ASPM. It overlaps the cell division signature used in the score.",
    high: "A large share of the cancer cells are dividing. These tumours shrink completely more often with chemotherapy.",
    low: "Few cells are dividing. Slow-growing tumours are less likely to disappear completely with chemotherapy.",
  },
  M8: {
    title: "Interferon response", short: "Interferon", label: "interferon alpha response (Hallmark)", reliable: "low",
    what: "Genes switched on by interferon, an alarm signal cells send when they sense a virus or damaged DNA, such as MX1, OAS1, IFIT1 and ISG15.",
    high: "A strong interferon alarm in the tumour. It often goes with immune activity, but adding it to the score didn't improve the predictions.",
    low: "Little interferon signalling.",
  },
};

// ------------------------------------------------------------------ treatment markers
export const MARKERS: Record<string, { name: string; about: string }> = {
  ERBB2: {
    name: "HER2",
    about: "HER2 is a receptor on the cell surface that tells cells to grow. About 1 in 5 breast cancers make far too much of it, and those are treated with drugs that target HER2. Hospitals test it with immunohistochemistry (IHC) and, if that's unclear, with in situ hybridisation (ISH).",
  },
  ESR1: {
    name: "Estrogen receptor (ER)",
    about: "Tumours with estrogen receptors usually grow in response to estrogen and are treated with hormone therapy, such as tamoxifen or an aromatase inhibitor. Hospitals test it with IHC.",
  },
  PGR: {
    name: "Progesterone receptor (PR)",
    about: "Estrogen switches this gene on, so PR usually goes along with ER. Hospitals test it with IHC.",
  },
  AR: {
    name: "Androgen receptor (AR)",
    about: "A receptor for male hormones. Many breast cancers have it, including some triple-negative ones. Drugs that block it are still being studied in breast cancer.",
  },
  CD274: {
    name: "PD-L1",
    about: "A protein that tumours and immune cells use to switch off T cells. Pembrolizumab blocks this brake. Some of its breast cancer uses need a PD-L1 test (IHC).",
  },
  TACSTD2: {
    name: "TROP-2",
    about: "A surface protein found on most breast cancers. Sacituzumab govitecan and datopotamab deruxtecan use it to carry chemotherapy into cancer cells. Neither needs a TROP-2 test.",
  },
};

/** FDA label summary in plain words. */
export function drugStatement(s: string, marker: string): string {
  const parts: string[] = [];
  if (s.includes("requires HER2-positive")) parts.push("Its US label requires HER2-positive disease for at least one use.");
  if (s.includes("requires hormone-receptor-positive")) parts.push("Its US label requires hormone receptor-positive disease for at least one use.");
  if (s.includes("requires PD-L1-positive")) parts.push("Its US label requires a positive PD-L1 test for at least one use.");
  if (s.includes("not selected by this marker")) parts.push(`Approved for breast cancer, but the label doesn't ask for a ${MARKERS[marker]?.name ?? marker} test.`);
  if (s.includes("DNA test")) parts.push("Some uses also need a genetic test of the tumour.");
  return parts.join(" ") || s;
}

// ------------------------------------------------------------------ file format
export const FILE_FORMAT = {
  short: [
    "One row per gene, one column per sample.",
    "First column: gene IDs, either Ensembl IDs (ENSG00000141736) or gene symbols (ERBB2).",
    "First row: sample names.",
    "Numbers: raw RNA-seq counts, log2 RNA-seq values or log2 microarray values. Not TPM or FPKM.",
    "The whole transcriptome, not a small gene panel.",
  ],
  example: "gene\ttumour_01\ttumour_02\nERBB2\t5321\t210\nESR1\t18\t9033\nMKI67\t1460\t388",
};

// ------------------------------------------------------------------ relapse (Model B)
export const RELAPSE = {
  intro: "Model B estimates how likely the cancer is to come back after surgery-first treatment, compared with patients of the same subtype. It uses the same gene signatures as the main result plus a few clinical details. It's a separate research model: it was built for tumours removed at surgery before any chemotherapy, not for patients treated with chemotherapy before surgery.",
  withheld: "The result for this sample was held back, so the relapse estimate isn't shown either.",
  platform: "This array wasn't among the Model B development data, so the comparison is less exact.",
  inputs: "These come from the pathology report and the treatment plan after surgery. Leave anything you don't know as Unknown: it then counts as average for the subtype and moves nothing. The estimate changes as you edit.",
  terms: {
    age: "Age", T: "Tumour size", N: "Lymph nodes", grade: "Grade", chemo: "Chemotherapy after surgery",
    endocrine: "Hormone therapy after surgery", anti_her2: "Anti-HER2 therapy after surgery",
  } as Record<string, string>,
  evidence: (e: { development_dC: number[]; metabric_dC: number[]; metabric_C_B0: number; metabric_C_B1: number; metabric_patients: number; metabric_events: number }) =>
    `Model B was built on 4,809 patients from 8 studies and frozen, then tested once on ${e.metabric_patients.toLocaleString()} patients from the METABRIC study (${e.metabric_events} relapses, up to 10 years of follow-up). There, its ranking accuracy (C-index) was ${e.metabric_C_B1.toFixed(3)}, against ${e.metabric_C_B0.toFixed(3)} for the clinical details alone: a gain of ${e.metabric_dC[0].toFixed(3)} (95% range ${e.metabric_dC[1].toFixed(3)} to ${e.metabric_dC[2].toFixed(3)}), mostly in HR+ / HER2− tumours. A C-index of 0.5 is a coin toss and 1 is perfect. In development the genes helped in all 8 studies, but the combined gain (${e.development_dC[0].toFixed(3)}) missed the rule set in advance; the METABRIC test was run afterwards by a separate decision. Read both results together.`,
  limits: [
    "It gives a ranking, not a percentage chance. Relapse rates differ a lot between hospitals, eras and treatments, so an absolute number would mislead.",
    "It wasn't compared with PREDICT, Oncotype DX or MammaPrint, and it isn't a substitute for them.",
    "The treatment lines describe the development studies, where treatment followed each hospital's practice. They don't show what a treatment would do for this patient.",
    "In HER2+ and triple-negative tumours the genes added little that could be confirmed.",
  ],
};

// ------------------------------------------------------------------ help
export interface HelpSection { id: string; title: string; body: (string | string[])[] }

export const HELP: HelpSection[] = [
  {
    id: "what", title: `What ${APP} does`,
    body: [
      `${APP} looks at gene activity in a breast tumour biopsy taken before treatment. From that it estimates the chance that some cancer will still be there after chemotherapy given before surgery (neoadjuvant chemotherapy). Doctors call leftover cancer residual disease. When no invasive cancer is left, it's called a pathological complete response, or pCR.`,
      "It's a research tool. It hasn't been approved for patient care and shouldn't be used to make treatment decisions.",
    ],
  },
  {
    id: "how", title: "How to use it",
    body: [[
      "Open an expression file on the Analyse tab, or press Try a Sample to see how it works.",
      "Tell the app the clinical subtype, what kind of data the file holds and the planned treatment. It guesses the data type from the numbers, so check that before you continue.",
      "Read the result. You'll see the chance, how it compares with similar patients and what moved it up or down. Tap any line for more.",
      "Look at Modules and Markers for background on the tumour.",
      "Press Download report on the Result tab to save everything as a PDF.",
    ]],
  },
  {
    id: "file", title: "Preparing your file",
    body: [
      `${APP} reads a plain table saved as .csv, .tsv or .txt. Each row is a gene and each column is a sample.`,
      [
        "The first column holds gene IDs: Ensembl gene IDs such as ENSG00000141736 (a version ending like .15 is fine) or official gene symbols such as ERBB2. If the file has both, the Ensembl column is used.",
        "The first row holds the sample names. If there is more than one sample, you pick which one to analyse.",
        "Every other cell is a number. Blank cells and NA count as missing. Lines starting with # or ! are skipped, and a gene that appears twice is averaged.",
        "Columns can be separated by tabs or commas.",
      ],
      "What the numbers should be:",
      [
        "RNA-seq counts: raw read counts per gene, before any normalisation. Output from featureCounts, HTSeq or STAR works, and so do gene-level estimated counts from Salmon or RSEM.",
        "RNA-seq log2: log2 of counts or of counts per million, for example log2(count + 1).",
        "Microarray: normalised log2 values with probes already combined into genes, for example RMA output. Supported arrays are Affymetrix U133A, U133A 2.0 and U133 Plus 2.0, Illumina HT-12 and the Agilent design used in I-SPY2. Other arrays still work, but the comparison with other patients is less exact.",
      ],
      "Please don't use TPM, FPKM or RPKM. The app corrects for gene length itself, so these values would be corrected twice.",
      "The sample should be a profile of the whole transcriptome from a primary breast tumour, taken before any treatment. RNA-seq samples need at least 13,186 genes with a count above zero. Small gene panels don't have enough genes to work.",
    ],
  },
  {
    id: "result", title: "Reading the result",
    body: [
      "The big number is the chance of residual disease after neoadjuvant chemotherapy. 30% means that, out of 100 patients with similar tumours and treatment, about 30 would still have some cancer at surgery and about 70 would have none.",
      "The shaded band around it is the hospital range. The share of patients who reach pCR differs from hospital to hospital, so the same tumour could get a somewhat different number in a different place. The ranking within the subtype is steadier than the exact number.",
      "The line under the dial compares this tumour with patients of the same subtype in the training data. A lower number means a better expected response to chemotherapy.",
      "What moved it shows the gene measurements the calculation uses (cell division and immune activity for every tumour; HER2 amplification and estrogen signalling for HER2+ tumours), plus the planned treatment. Each line says how many percentage points it moved the chance compared with a typical tumour of the same subtype.",
      "Sometimes no number is shown. That happens when the sample doesn't look like the samples the model was built on, when too few genes were detected or when the usual gene patterns are broken, as happens with degraded RNA. About 1 in 10 samples from a new hospital is held back like this. That's on purpose: a number for a sample like that wouldn't be trustworthy.",
    ],
  },
  {
    id: "modules", title: "Gene programmes and the 3D map",
    body: [
      "Genes that go up and down together across many tumours form groups. Each group usually reflects one kind of cell or one activity, such as immune cells or cell division. We call these groups programmes. They were found in 20 breast cancer studies (about 4,000 tumours), without looking at outcomes.",
      "We then rebuilt the map 20 times from resampled studies and patients. Eight programmes were found, but only three came back reliably: immune cells, cell cycle and interferon response. Only those three are shown. The other five changed too much to be trusted.",
      "The 3D map shows the 75 genes that best represent the three programmes. Lines join genes that move together. After you analyse a sample, each dot grows and brightens with how active that gene is in your sample. Point at or tap a dot to see the gene's name.",
      "The programmes are background only. Adding them to the calculation didn't improve the predictions.",
    ],
  },
  {
    id: "markers", title: "Markers and drugs",
    body: [
      "Six proteins are linked to targeted breast cancer drugs: HER2, ER, PR, AR, PD-L1 and TROP-2. The app can only see the RNA for each one, and it compares that with other tumours measured on the same kind of platform.",
      "For HER2 and ER the RNA agrees well with hospital test results, but it can't replace those tests. Drugs are chosen with the hospital tests (IHC, ISH or DNA sequencing).",
      "For each marker the app lists breast cancer drugs whose US label refers to it, and whether each drug is registered in Hong Kong. Registration doesn't mean the drug is approved for that use in Hong Kong or paid for. Nothing here is a treatment recommendation.",
    ],
  },
  {
    id: "performance", title: "How well it works",
    body: [
      "The model was built on 4,305 patients from 24 studies measured on 8 kinds of platform, then frozen. It was then tested once on patients from three studies it had never seen.",
      "In HER2+ patients treated with anti-HER2 drugs, the group the test is aimed at, the AUROC was 0.67 (141 patients). Put simply: take one patient who still had cancer after treatment and one who didn't, and the app gives the higher number to the first 67% of the time. A coin toss would get 50% and a perfect test 100%. The earlier version (v1) reached 0.58 in the same patients.",
      "The test also asked whether the top fifth of scores picks out a group with clearly more residual disease. It pointed that way (64% against 52% on average) but the study was too small to confirm it. On a separate trial measured with a gene panel, the top fifth had 63% against 41%.",
      "That's useful for research but too weak to decide treatment for one person.",
    ],
  },
  {
    id: "relapse", title: "Relapse (Model B)",
    body: [
      "The Relapse tab shows a second, separate research model. It ranks how likely the cancer is to come back after surgery-first treatment, compared with patients of the same subtype, from the same gene signatures plus age, tumour size, lymph nodes, grade and the treatment given after surgery.",
      "It was frozen and then tested once on 1,965 patients from the METABRIC study. Adding the genes improved the ranking over the clinical details alone (C-index 0.642 against 0.619), mostly in HR+ / HER2− tumours. In its development the improvement didn't meet the rule set in advance, so treat it as a research finding that needs confirming.",
      "It shows a ranking only, not a percentage chance, and it wasn't compared with tests used in clinics such as Oncotype DX.",
    ],
  },
  {
    id: "limits", title: "Limitations",
    body: [[
      "The ability to tell patients apart is modest (AUROC about 0.67).",
      "The exact chance can differ between hospitals. The ranking within the subtype is steadier.",
      "The comparison with other patients depends on the platform. On an array the model wasn't built on, it can be off.",
      "The treatment effects come from the studies in the training data, mostly randomised trials. They describe those patients and aren't a guide to choosing drugs.",
      "The training patients came from public studies, mostly from North America and Europe, with few from Asia.",
      "The gene programmes help explain the tumour but didn't improve the predictions.",
    ]],
  },
  {
    id: "privacy", title: "Privacy",
    body: [
      "Your file never leaves your device. All the calculations happen in your browser, and nothing is uploaded. After your first visit the app also works offline.",
    ],
  },
];
