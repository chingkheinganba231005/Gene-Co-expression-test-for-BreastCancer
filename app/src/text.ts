// Everything the app says in words lives here, so the wording stays consistent between the screens,
// the Help tab and the PDF report.
import type { Subtype } from "./engine/types";

export const APP = "Genesis";
export const APP_VERSION = "1.0";
export const RESEARCH_NAME = "Model A v1";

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

// ------------------------------------------------------------------ the two signatures in the score
export interface Explainer { title: string; what: string; high: string; low: string; genes?: string }

export const SIGNATURES: Record<"prolif" | "immune", Explainer> = {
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
};

// ------------------------------------------------------------------ co-expression modules
export interface ModuleText extends Explainer { short: string; label: string; reliable?: "high" | "medium" | "low" }

export const RELIABILITY = {
  high: "Reliable. This group came back almost unchanged when we rebuilt the map from resampled patients and with one study left out.",
  medium: "Fairly reliable. Most of this group came back when we rebuilt the map from resampled patients.",
  low: "Less reliable. When we rebuilt the map from resampled patients, this group often came back quite different, so read it with care.",
};

export const MODULES: Record<string, ModuleText> = {
  M1: {
    title: "Immune cells", short: "Immune", label: "allograft rejection (Hallmark)", reliable: "high",
    what: "Genes that are switched on in white blood cells, mostly T cells and B cells, and genes that respond to interferon, an alarm signal of the immune system.",
    high: "Many immune cells have moved into the tumour. In triple-negative and HER2+ breast cancer this usually goes with a better response to chemotherapy.",
    low: "Few immune cells in the tumour. Doctors sometimes call these tumours immune-cold.",
  },
  M2: {
    title: "Cell cycle", short: "Cell cycle", label: "G2/M checkpoint (Hallmark)", reliable: "high",
    what: "Genes a cell needs to copy its DNA and split in two.",
    high: "A large share of the cancer cells are dividing. These tumours shrink completely more often with chemotherapy.",
    low: "Few cells are dividing. Slow-growing tumours are less likely to disappear completely with chemotherapy.",
  },
  M3: {
    title: "Vessels and tissue remodelling", short: "Remodelling", label: "KRAS signalling up (Hallmark)", reliable: "low",
    what: "Genes used to build blood vessels and to help cells move through tissue. The research label says KRAS signalling because these genes overlap a standard list of genes that KRAS switches on, but the closer match is blood vessel and tissue development.",
    high: "More vessel building and tissue remodelling in the biopsy. We didn't see a clear link with chemotherapy response.",
    low: "Less vessel building and remodelling than usual. We didn't see a clear link with chemotherapy response.",
  },
  M4: {
    title: "Estrogen-driven duct cells", short: "Estrogen", label: "estrogen response early (Hallmark)", reliable: "low",
    what: "Genes that respond to estrogen, together with genes for cilia, the tiny hairs on some of the cells that line the milk ducts. Hormone receptor-positive cancers keep many features of these cells.",
    high: "The tumour looks more like hormone-sensitive breast tissue. These tumours tend to grow slowly and respond less to chemotherapy, but often respond well to hormone therapy.",
    low: "Little sign of estrogen-driven activity.",
  },
  M5: {
    title: "Telomere maintenance", short: "Telomeres", label: "Extension of Telomeres (Reactome)", reliable: "low",
    what: "Genes linked to copying and protecting the ends of chromosomes. It isn't listed with the others: fewer than half of its genes are measured on older Affymetrix arrays, and its level depended mostly on which study a sample came from.",
    high: "", low: "",
  },
  M6: {
    title: "Support tissue (stroma)", short: "Stroma", label: "epithelial-mesenchymal transition (Hallmark)", reliable: "low",
    what: "Genes from fibroblasts, the cells that make collagen and the other support tissue around a tumour.",
    high: "The biopsy holds a lot of support tissue, which can also mean fewer cancer cells in the sample. Some studies link dense stroma with a poorer response to chemotherapy.",
    low: "Little support tissue in the sample.",
  },
  M7: {
    title: "Developmental genes in stroma", short: "Developmental", label: "negative regulation of developmental process (GO)", reliable: "low",
    what: "A second group of support-tissue genes, many of them active while tissues form in the embryo. Only a few standard gene lists matched it, so its label is weak.",
    high: "More of this support tissue in the sample. Its link with chemotherapy response is unclear.",
    low: "Less of this support tissue in the sample. Its link with chemotherapy response is unclear.",
  },
  M8: {
    title: "TGF-β signalling", short: "TGF-β", label: "TGF-beta signalling (Hallmark)", reliable: "low",
    what: "Genes partly controlled by TGF-β, a signal involved in wound healing and scarring that can also hold back immune attack. The match to the TGF-β gene list is weak.",
    high: "More TGF-β activity than usual. Its link with chemotherapy response is unclear.",
    low: "Less TGF-β activity than usual. Its link with chemotherapy response is unclear.",
  },
  M9: {
    title: "Blood vessel lining", short: "Vessel lining", label: "adipogenesis (Hallmark)", reliable: "low",
    what: "Its strongest genes belong to the cells that line blood and lymph vessels. The research label is adipogenesis (fat-cell formation), from a smaller overlap. The breast is fatty tissue, so vessels and fat both come along in a biopsy.",
    high: "More vessel and fatty tissue in the sample. This says more about where the needle went than about the cancer.",
    low: "Less vessel and fatty tissue in the sample than usual.",
  },
  M10: {
    title: "Inflammation", short: "Inflammation", label: "IL-6 / JAK-STAT3 signalling (Hallmark)", reliable: "low",
    what: "Genes switched on during inflammation, made mostly by macrophages and other immune cells.",
    high: "Signs of inflammation in or around the tumour.",
    low: "Little inflammation.",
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
        "Microarray: normalised log2 values with probes already combined into genes, for example RMA output. Supported arrays are Affymetrix U133A, U133A 2.0 and U133 Plus 2.0, Illumina HT-12 and the Agilent design used in I-SPY2.",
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
      "What moved it shows the two gene measurements the calculation uses, cell division and immune activity, plus the treatment. Each line says how many percentage points it moved the chance compared with a typical tumour of the same subtype.",
      "Sometimes no number is shown. That happens when the sample doesn't look like the samples the model was built on, when too few genes were detected or when the usual gene patterns are broken, as happens with degraded RNA. About 1 in 10 samples from a new hospital is held back like this. That's on purpose: a number for a sample like that wouldn't be trustworthy.",
    ],
  },
  {
    id: "modules", title: "Gene programmes and the 3D map",
    body: [
      "Genes that go up and down together across many tumours form groups. Each group usually reflects one kind of cell or one activity, such as immune cells or cell division. We call these groups programmes. They were found in RNA-seq data from four breast cancer studies, without looking at outcomes.",
      "The 3D map shows the 222 genes that best represent the programmes. Lines join genes that move together. Before you analyse a sample it shows the reference map. After that, each dot grows and brightens with how active that gene is in your sample. Point at or tap a dot to see the gene's name.",
      "The list next to the map says where your sample sits for each programme, compared with tumours of the same subtype. Tap a programme to read what it means.",
      "Only the cell division and immune signatures are used to calculate the chance. We tested whether adding the other programmes improved the predictions, and they didn't, so they are shown as background only.",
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
      "The model was built on 2,849 patients from 16 studies measured on 5 kinds of platform. It was then tested once on 732 patients from studies it had never seen.",
      "In that test the AUROC was 0.64. Put simply: take one patient who still had cancer after chemotherapy and one who didn't, and the app gives the higher number to the first patient 64% of the time. A coin toss would get 50% and a perfect test 100%.",
      "That's useful for research but too weak to decide treatment for one person.",
    ],
  },
  {
    id: "limits", title: "Limitations",
    body: [[
      "The ability to tell patients apart is modest (AUROC 0.64).",
      "The exact chance can differ between hospitals. The ranking within the subtype is steadier.",
      "Adding platinum drugs lowers residual disease more than the model expects.",
      "The training patients came from public studies, mostly from North America and Europe.",
      "The gene programmes help explain the tumour but didn't improve the predictions in three separate tests.",
    ]],
  },
  {
    id: "privacy", title: "Privacy",
    body: [
      "Your file never leaves your device. All the calculations happen in your browser, and nothing is uploaded. After your first visit the app also works offline.",
    ],
  },
];
