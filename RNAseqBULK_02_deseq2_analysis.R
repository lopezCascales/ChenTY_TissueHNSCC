#!/usr/bin/env Rscript
##########################################################################
# Bulk RNA-seq — DESeq2 differential expression
# Patient PBMC: T31, T34, T96
#   Ctrl = immune cells only | CSM = tumor-cell control medium | FSM = tumor-cell FGF2 medium
#   A / B = replicates of the same experiment
#
# Input : STAR ReadsPerGene.out.tab (from 01_preprocess_RNAseq.sh) + gene_annotation.tsv
# Usage : Rscript 02_deseq2_analysis.R /path/to/analysis
#
# Analyses
#   1. Per patient           : design ~ condition                  (n = 2 per group)
#   2. Integrated, collapsed : A+B counts summed per patient x condition,
#                              design ~ patient + condition         (n = 3 patients, paired) <- main result
#   3. Integrated, all reps  : design ~ patient + condition, A and B kept separate
#                              (sensitivity check; treats A/B as independent)
# Contrasts : FSM vs CSM, CSM vs Ctrl, FSM vs Ctrl
#
# Significance: padj < 0.05 and |shrunken log2FC| >= 1 (ashr shrinkage)
##########################################################################

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
})
if (!requireNamespace("ashr", quietly = TRUE)) stop("Install the 'ashr' package (needed for lfcShrink).")

args <- commandArgs(trailingOnly = TRUE)
OUT  <- if (length(args) >= 1) args[1] else "/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/analysis"

PADJ_CUT  <- 0.05
LFC_CUT   <- 1
MIN_COUNT <- 10
CONTRASTS <- list(
  FSM_vs_CSM  = c("FSM", "CSM"),
  CSM_vs_Ctrl = c("CSM", "Ctrl"),
  FSM_vs_Ctrl = c("FSM", "Ctrl")
)

DE_DIR <- file.path(OUT, "04_deseq2")
dir.create(DE_DIR, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

#### ---- 1. Count matrix from STAR ------------------------------------------
files <- sort(Sys.glob(file.path(OUT, "02_star", "*", "*_ReadsPerGene.out.tab")))
if (length(files) == 0) stop("No ReadsPerGene.out.tab files found under ", file.path(OUT, "02_star"))
samples <- sub("_ReadsPerGene\\.out\\.tab$", "", basename(files))
tabs <- lapply(files, read.delim, header = FALSE, stringsAsFactors = FALSE)
genes <- tabs[[1]][-(1:4), 1]
stopifnot(all(vapply(tabs, function(t) identical(t[-(1:4), 1], genes), logical(1))))

# Strandedness: col2 unstranded, col3 forward, col4 reverse
tot   <- rowSums(sapply(tabs, function(t) colSums(t[-(1:4), 2:4])))
ratio <- unname(tot["V4"] / tot["V3"])
strand_col <- if (ratio > 3) 4 else if (ratio < 1/3) 3 else if (ratio > 0.8 && ratio < 1.25) 2 else NA
if (is.na(strand_col)) stop(sprintf("Ambiguous strandedness (rev/fwd ratio %.2f). Check 02_star/strandedness.tsv and set strand_col manually.", ratio))
strand_lab <- c("2" = "unstranded", "3" = "forward", "4" = "reverse")[as.character(strand_col)]
message(sprintf("Strandedness: %s (rev/fwd ratio %.2f) -> ReadsPerGene column %d", strand_lab, ratio, strand_col))

cts <- sapply(tabs, function(t) as.integer(t[-(1:4), strand_col]))
dimnames(cts) <- list(genes, samples)

star_qc <- sapply(tabs, function(t) t[1:4, strand_col])
dimnames(star_qc) <- list(tabs[[1]][1:4, 1], samples)
star_qc <- rbind(star_qc, N_assigned = colSums(cts))
write.csv(t(star_qc), file.path(DE_DIR, "STAR_count_assignment.csv"))
writeLines(sprintf("strandedness=%s ratio_rev_fwd=%.3f column=%d", strand_lab, ratio, strand_col),
           file.path(DE_DIR, "strandedness_used.txt"))
write.csv(cts, file.path(DE_DIR, "raw_counts_all_samples.csv"))

#### ---- 2. Annotation ---------------------------------------------------------
ann <- read.delim(file.path(OUT, "gene_annotation.tsv"), header = FALSE, quote = "",
                  col.names = c("gene_id", "gene_name", "gene_biotype"), stringsAsFactors = FALSE)
ann <- ann[match(genes, ann$gene_id), ]
ann$gene_id <- genes
noname <- is.na(ann$gene_name) | ann$gene_name == "NA"
ann$gene_name[noname] <- genes[noname]
rownames(ann) <- genes

#### ---- 3. Sample table -------------------------------------------------------
cd <- data.frame(
  sample    = samples,
  patient   = sub("_.*$", "", samples),
  condition = ifelse(grepl("Ctrl", samples), "Ctrl",
              ifelse(grepl("CSM",  samples), "CSM",
              ifelse(grepl("FSM",  samples), "FSM", NA))),
  replicate = substr(samples, nchar(samples), nchar(samples)),
  row.names = samples, stringsAsFactors = FALSE
)
if (anyNA(cd$condition)) stop("Could not assign condition to: ", paste(samples[is.na(cd$condition)], collapse = ", "))
cd$condition <- factor(cd$condition, levels = c("Ctrl", "CSM", "FSM"))
cd$patient   <- factor(cd$patient)
cd$group     <- factor(paste(cd$patient, cd$condition, sep = "_"))
write.csv(cd, file.path(DE_DIR, "sample_table.csv"), row.names = FALSE)
message("Design check (patient x condition):")
print(table(cd$patient, cd$condition))

#### ---- Helpers ---------------------------------------------------------------
filter_dds <- function(dds, min_samples) {
  keep <- rowSums(counts(dds) >= MIN_COUNT) >= min_samples
  message(sprintf("  genes kept: %d / %d", sum(keep), length(keep)))
  dds[keep, ]
}

qc_plots <- function(dds, label, dir) {
  vsd <- if (nrow(dds) >= 1000) vst(dds, blind = TRUE) else varianceStabilizingTransformation(dds, blind = TRUE)
  write.csv(assay(vsd), file.path(dir, paste0(label, "_vst.csv")))
  cdf <- as.data.frame(colData(vsd))
  cdf$name <- colnames(vsd)

  pca_plot <- function(mat, suffix, subtitle) {
    rv  <- apply(mat, 1, var)
    top <- order(rv, decreasing = TRUE)[seq_len(min(500, length(rv)))]
    pc  <- prcomp(t(mat[top, ]))
    pv  <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
    df  <- cbind(cdf, PC1 = pc$x[, 1], PC2 = pc$x[, 2])
    g <- ggplot(df, aes(PC1, PC2, colour = condition, shape = patient)) +
      geom_point(size = 3.5) +
      geom_text(aes(label = name), size = 2.3, vjust = -1.2, show.legend = FALSE) +
      labs(title = paste(label, "- PCA (top 500 variable genes)"), subtitle = subtitle,
           x = paste0("PC1: ", pv[1], "%"), y = paste0("PC2: ", pv[2], "%")) +
      theme_bw()
    ggsave(file.path(dir, paste0(label, "_PCA", suffix, ".pdf")), g, width = 7, height = 5.5)
  }
  pca_plot(assay(vsd), "", "vst, blind")

  if (nlevels(droplevels(cdf$patient)) > 1 && requireNamespace("limma", quietly = TRUE)) {
    mat_bc <- limma::removeBatchEffect(assay(vsd), batch = cdf$patient,
                                       design = model.matrix(~ condition, cdf))
    pca_plot(mat_bc, "_patientRemoved", "vst, patient effect removed (visualisation only)")
  }

  d <- as.matrix(dist(t(assay(vsd))))
  pheatmap(d, annotation_col = cdf[, c("patient", "condition"), drop = FALSE],
           main = paste(label, "- sample distances (vst)"),
           filename = file.path(dir, paste0(label, "_sample_distances.pdf")), width = 8, height = 7)
}

volcano <- function(tab, title, file) {
  df <- tab[!is.na(tab$padj), ]
  df$status <- "n.s."
  df$status[df$padj < PADJ_CUT & df$log2FC_shrunk >=  LFC_CUT] <- "up"
  df$status[df$padj < PADJ_CUT & df$log2FC_shrunk <= -LFC_CUT] <- "down"
  df$mlp <- -log10(pmax(df$pvalue, 1e-300))
  lab <- head(df[df$status != "n.s.", ], 20)
  g <- ggplot(df, aes(log2FC_shrunk, mlp, colour = status)) +
    geom_point(size = 0.8, alpha = 0.7) +
    scale_colour_manual(values = c(down = "#2166ac", n.s. = "grey70", up = "#b2182b")) +
    geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = 2, colour = "grey40") +
    labs(title = title,
         subtitle = sprintf("up %d | down %d  (padj < %.2f, |shrunken LFC| >= %g)",
                            sum(df$status == "up"), sum(df$status == "down"), PADJ_CUT, LFC_CUT),
         x = "log2 fold change (ashr-shrunken)", y = "-log10 p-value") +
    theme_bw()
  if (nrow(lab) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      g <- g + ggrepel::geom_text_repel(data = lab, aes(label = gene_name), size = 2.6,
                                        show.legend = FALSE, max.overlaps = 30)
    } else {
      g <- g + geom_text(data = lab, aes(label = gene_name), size = 2.4, vjust = -0.8, show.legend = FALSE)
    }
  }
  ggsave(file, g, width = 7, height = 6)
}

run_de <- function(dds, label) {
  dir <- file.path(DE_DIR, label)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  message("== ", label, " | design: ", paste(deparse(design(dds)), collapse = ""),
          " | samples: ", ncol(dds))

  qc_plots(dds, label, dir)
  dds <- DESeq(dds, quiet = TRUE)
  saveRDS(dds, file.path(dir, paste0(label, "_dds.rds")))
  norm <- counts(dds, normalized = TRUE)
  write.csv(norm, file.path(dir, paste0(label, "_normalized_counts.csv")))
  pdf(file.path(dir, paste0(label, "_dispersion.pdf"))); plotDispEsts(dds); dev.off()

  summ <- list()
  for (cn in names(CONTRASTS)) {
    a <- CONTRASTS[[cn]][1]; b <- CONTRASTS[[cn]][2]
    res <- results(dds, contrast = c("condition", a, b), alpha = PADJ_CUT)
    shr <- lfcShrink(dds, contrast = c("condition", a, b), res = res, type = "ashr", quiet = TRUE)
    ids <- rownames(res)
    tab <- data.frame(
      gene_id = ids, gene_name = ann[ids, "gene_name"], gene_biotype = ann[ids, "gene_biotype"],
      baseMean = res$baseMean, log2FC = res$log2FoldChange, lfcSE = res$lfcSE,
      stat = res$stat, pvalue = res$pvalue, padj = res$padj,
      log2FC_shrunk = shr$log2FoldChange, stringsAsFactors = FALSE
    )
    in_cmp <- colData(dds)$condition %in% c(a, b)
    nc <- round(norm[ids, in_cmp, drop = FALSE], 2)
    colnames(nc) <- paste0("norm_", colnames(nc))
    tab <- cbind(tab, nc)
    tab <- tab[order(tab$padj, tab$pvalue, na.last = TRUE), ]
    tab$significant <- !is.na(tab$padj) & tab$padj < PADJ_CUT & abs(tab$log2FC_shrunk) >= LFC_CUT

    stem <- file.path(dir, paste(label, cn, sep = "_"))
    write.csv(tab, paste0(stem, "_all_genes.csv"), row.names = FALSE)
    write.csv(tab[tab$significant, ], paste0(stem, "_significant.csv"), row.names = FALSE)

    # Pre-ranked list (Wald stat) for GSEA / pathway tools
    rk <- tab[!is.na(tab$stat), c("gene_name", "stat")]
    rk <- rk[order(-abs(rk$stat)), ]
    rk <- rk[!duplicated(rk$gene_name), ]
    rk <- rk[order(-rk$stat), ]
    write.table(rk, paste0(stem, ".rnk"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

    pdf(paste0(stem, "_MA.pdf")); plotMA(shr, main = paste(label, cn), ylim = c(-6, 6)); dev.off()
    volcano(tab, paste(label, ":", a, "vs", b), paste0(stem, "_volcano.pdf"))

    summ[[cn]] <- data.frame(
      analysis = label, contrast = cn,
      up   = sum(tab$significant & tab$log2FC_shrunk > 0),
      down = sum(tab$significant & tab$log2FC_shrunk < 0),
      padj_lt_0.05_any_LFC = sum(!is.na(tab$padj) & tab$padj < PADJ_CUT)
    )
  }
  do.call(rbind, summ)
}

#### ---- 4. Per-patient analyses -------------------------------------------------
summary_all <- list()
for (p in levels(cd$patient)) {
  idx <- cd$patient == p
  cdp <- droplevels(cd[idx, ])
  dds <- DESeqDataSetFromMatrix(cts[, idx], cdp, design = ~ condition)
  dds <- filter_dds(dds, min_samples = 2)
  summary_all[[p]] <- run_de(dds, paste0("patient_", p))
}

#### ---- 5. Integrated analyses ---------------------------------------------------
dds_all <- DESeqDataSetFromMatrix(cts, cd, design = ~ patient + condition)

# 5a. Collapse A+B (sum counts) -> one library per patient x condition; paired design (main result)
dds_col <- collapseReplicates(dds_all, groupby = cd$group, run = cd$sample)
dds_col <- filter_dds(dds_col, min_samples = 3)
summary_all[["collapsed"]] <- run_de(dds_col, "integrated_collapsedAB")

# 5b. All replicates kept separately (sensitivity)
dds_rep <- filter_dds(dds_all, min_samples = 3)
summary_all[["allreps"]] <- run_de(dds_rep, "integrated_allReplicates")

#### ---- 6. Summary ---------------------------------------------------------------
summary_df <- do.call(rbind, summary_all)
rownames(summary_df) <- NULL
write.csv(summary_df, file.path(DE_DIR, "DE_summary.csv"), row.names = FALSE)
print(summary_df)

writeLines(capture.output(sessionInfo()), file.path(DE_DIR, "sessionInfo.txt"))
message("Done. Results in ", DE_DIR)
