# P3.5: network v2 (docs/P3_model_protocol.md). As O5 except: consensus and consensus kME = 25th percentile
# across sets, and bootstrap resamples draw cohorts with replacement, then patients within each drawn cohort.
# Input : <fold_dir>/genes.tsv and <fold_dir>/<GSE>.tsv.gz (samples x genes, per-gene ranks
#         across samples => Pearson on these is Spearman).
# Output: <fold_dir>/result/{modules,kme,hubs,soft_threshold,eigengenes_<GSE>,run_info}.tsv
# Usage : Rscript consensus_wgcna_v2.R <fold_dir> [n_bootstrap] [worker n_workers]

suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)
allowWGCNAThreads(4)

args <- commandArgs(trailingOnly = TRUE)
fold_dir <- args[1]
n_boot <- if (length(args) > 1) as.integer(args[2]) else 0L
out <- file.path(fold_dir, "result")
dir.create(out, showWarnings = FALSE)

genes <- read.delim(file.path(fold_dir, "genes.tsv"))$ensembl_gene_id
files <- sort(list.files(fold_dir, pattern = "^GSE.*\\.tsv\\.gz$", full.names = TRUE))
sets <- sub("\\.tsv\\.gz$", "", basename(files))
read_set <- function(f) {
  m <- read.delim(gzfile(f), row.names = 1, check.names = FALSE)
  as.matrix(m[, genes])
}
multiExpr <- setNames(lapply(files, function(f) list(data = read_set(f))), sets)

# ---- soft threshold per study (signed, R^2 >= 0.80, else 12)
pick_power <- function(x) {
  sft <- pickSoftThreshold(x, powerVector = 1:20, networkType = "signed", nBreaks = 10,
                           corFnc = cor, verbose = 0)
  fi <- sft$fitIndices
  fi$signed_R2 <- -sign(fi$slope) * fi$SFT.R.sq
  p <- fi$Power[which(fi$signed_R2 >= 0.80)[1]]
  list(power = if (is.na(p)) 12 else p, reached = !is.na(p), table = fi)
}
pw <- lapply(multiExpr, function(s) pick_power(s$data))
sft_tab <- do.call(rbind, lapply(names(pw), function(s) cbind(study = s, pw[[s]]$table)))
write.table(sft_tab, file.path(out, "soft_threshold.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
powers <- sapply(pw, `[[`, "power")

run_consensus <- function(mexpr, seed = 12345, pw_vec = powers) {
  blockwiseConsensusModules(
    mexpr, power = pw_vec, networkType = "signed", TOMType = "signed", corType = "pearson",
    maxBlockSize = length(genes) + 1000,
    networkCalibration = "single quantile", calibrationQuantile = 0.95, consensusQuantile = 0.25,
    deepSplit = 2, minModuleSize = 30, pamRespectsDendro = FALSE,
    mergeCutHeight = 0.25, mergeConsensusQuantile = 0.25,
    minCoreKME = 0.5, minCoreKMESize = 30 / 3, minKMEtoStay = 0.2, reassignThresholdPS = 1e-4,
    numericLabels = TRUE, saveTOMs = FALSE, saveIndividualTOMs = FALSE,
    individualTOMFileNames = file.path(tempdir(), "individualTOM-Set%s-Block%b.RData"),
    randomSeed = seed, verbose = 0)
}
# ---- bootstrap stability: one resample b (seed 2026 + b), best-match Jaccard of each module
boot_one <- function(b) {
  set.seed(2026 + b)
  pick <- sample(sets, length(sets), replace = TRUE)
  boot <- lapply(pick, function(nm) {
    s <- multiExpr[[nm]]
    idx <- sample(nrow(s$data), replace = TRUE)
    list(data = apply(s$data[idx, ], 2, rank))  # re-rank per gene across the resampled samples
  })
  nb <- run_consensus(boot, seed = 12345 + b, pw_vec = unname(powers[pick]))$colors
  row <- sapply(mods, function(m) {
    ref <- labels == m
    max(c(0, sapply(setdiff(unique(nb), 0), function(m2) {
      q <- nb == m2
      sum(ref & q) / sum(ref | q)
    })))
  })
  data.frame(resample = b, t(setNames(row, paste0("M", mods))))
}
boot_loop <- function(bs, ck) {
  # appended per resample, so an interrupted run resumes where it stopped with identical results
  done <- if (file.exists(ck)) read.delim(ck) else NULL
  for (b in setdiff(bs, done$resample)) {
    line <- boot_one(b)
    write.table(line, ck, sep = "\t", quote = FALSE, row.names = FALSE,
                append = file.exists(ck), col.names = !file.exists(ck))
    cat(format(Sys.time()), "bootstrap", b, "\n")
  }
}

# ---- worker mode: Rscript consensus_wgcna_v2.R <dir> <n_boot> <worker> <n_workers>
# Reuses the finished main network (result/modules.tsv) and runs resamples b with (b - 1) %% K == worker,
# into result/bootstrap_jaccard_w<worker>.tsv. The stability summary is made in Python.
if (length(args) > 3) {
  worker <- as.integer(args[3]); K <- as.integer(args[4])
  md <- read.delim(file.path(out, "modules.tsv"))
  labels <- setNames(md$module, md$ensembl_gene_id)[genes]
  mods <- setdiff(sort(unique(labels)), 0)
  bs <- seq_len(n_boot)[(seq_len(n_boot) - 1) %% K == worker]
  boot_loop(bs, file.path(out, paste0("bootstrap_jaccard_w", worker, ".tsv")))
  quit(save = "no")
}

net <- run_consensus(multiExpr)
labels <- net$colors
names(labels) <- genes
write.table(data.frame(ensembl_gene_id = genes, module = labels),
            file.path(out, "modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- eigengenes and kME per study; consensus kME = minimum across studies
kme_list <- list()
for (s in sets) {
  me <- net$multiMEs[[s]]$data
  write.table(cbind(sample = rownames(multiExpr[[s]]$data), me),
              file.path(out, paste0("eigengenes_", s, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  kme_list[[s]] <- cor(multiExpr[[s]]$data, me, use = "p")   # Pearson on ranks = Spearman
}
mods <- setdiff(sort(unique(labels)), 0)
kme <- data.frame(ensembl_gene_id = genes, module = labels)
for (s in sets) {
  own <- sapply(seq_along(genes), function(i)
    if (labels[i] == 0) NA else kme_list[[s]][i, paste0("ME", labels[i])])
  kme[[paste0("kME_", s)]] <- own
}
kme$kME_consensus <- apply(kme[, paste0("kME_", sets), drop = FALSE], 1, quantile, 0.25, na.rm = TRUE)
write.table(kme, file.path(out, "kme.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

hubs <- do.call(rbind, lapply(mods, function(m) {
  k <- kme[kme$module == m & !is.na(kme$kME_consensus) & kme$kME_consensus >= 0.5, ]
  k <- k[order(-k$kME_consensus), ]
  head(k[, c("ensembl_gene_id", "module", "kME_consensus")], min(25, nrow(k)))
}))
write.table(hubs, file.path(out, "hubs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- optional bootstrap stability in the same process (final network only)
if (n_boot > 0) {
  ck <- file.path(out, "bootstrap_jaccard.tsv")
  boot_loop(seq_len(n_boot), ck)
  jac <- as.matrix(read.delim(ck)[, paste0("M", mods), drop = FALSE])
  stab <- data.frame(module = mods, median_jaccard = apply(jac, 2, median),
                     q25 = apply(jac, 2, quantile, 0.25), unstable = apply(jac, 2, median) < 0.5)
  write.table(stab, file.path(out, "stability.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

info <- data.frame(
  key = c("R", "WGCNA", "dynamicTreeCut", "fastcluster", "studies", "powers", "power_R2_reached",
          "n_genes", "n_modules", "n_grey", "n_bootstrap"),
  value = c(R.version.string, as.character(packageVersion("WGCNA")),
            as.character(packageVersion("dynamicTreeCut")), as.character(packageVersion("fastcluster")),
            paste(sets, collapse = ","), paste(powers, collapse = ","),
            paste(sapply(pw, `[[`, "reached"), collapse = ","),
            length(genes), length(mods), sum(labels == 0), n_boot))
write.table(info, file.path(out, "run_info.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(info)
print(table(labels))
