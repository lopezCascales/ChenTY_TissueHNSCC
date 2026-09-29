# =============================================================================
# DE: niche x metastasis x malignancy -- 4 comparaciones
# =============================================================================
#   1. niche_meta_vs_niche_nonmeta          : Niche-meta vs Niche-nonmeta
#      (efecto METASTASIS, dentro de Niche) -- YA CALCULADA en script 21,
#      se reusa si existe.
#   2. nonniche_meta_vs_nonniche_nonmeta    : Nonniche-meta vs Nonniche-nonmeta
#      (efecto METASTASIS, dentro de Nonniche) -- NUEVA.
#   3. niche_meta_malig_vs_normal           : dentro de Niche-metastasis,
#      Malignant vs Normal (efecto MALIGNIDAD, dentro de Niche+metastasis) -- NUEVA.
#   4. nonniche_meta_malig_vs_normal        : dentro de Nonniche-metastasis,
#      Malignant vs Normal (efecto MALIGNIDAD, dentro de Nonniche+metastasis) -- NUEVA.
#
# Misma metodologia de siempre: limma celula-a-celula, Wilcoxon (presto),
# LR y LSVC sobre genes candidatos. Guardado en DE_results/.

library(Seurat)
library(dplyr)
library(limma)
library(presto)

setwd(".")   # AJUSTA a tu ruta real

CUTOFFpadj <- 0.05
dir.create("DE_results", showWarnings = FALSE)

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"                        # "Niche" / "Nonniche"
STATUS_COL    <- "status"                        # "metastasis" / "nonmetastasis"
MALIGNANT_COL <- "scMalignantFinder_prediction"  # "Malignant" / "Normal"

tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data[[NICHE_COL]]), " - ",
                                       as.character(tumor@meta.data[[STATUS_COL]]))

tumor@meta.data$niche_status_malig <- paste0(
  as.character(tumor@meta.data[[NICHE_COL]]), " - ",
  as.character(tumor@meta.data[[STATUS_COL]]), " - ",
  as.character(tumor@meta.data[[MALIGNANT_COL]])
)

print(table(tumor@meta.data$niche_group))
print(table(tumor@meta.data$niche_status_malig))

# =============================================================================
# FUNCION DE DE (misma de siempre)
# =============================================================================
run_de_comparison <- function(seurat_obj, group_col, group1, group2,
                               comparison_name, min_pct_expr = 0.1, n_candidate_genes = 500) {
  message("\n========== DE: ", comparison_name, " (", group1, " vs ", group2, ") ==========")
  keep_cells <- seurat_obj@meta.data[[group_col]] %in% c(group1, group2)
  sub_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[keep_cells])
  sub_obj@meta.data[[group_col]] <- factor(as.character(sub_obj@meta.data[[group_col]]),
                                            levels = c(group2, group1))
  message("Celulas: ", sum(sub_obj@meta.data[[group_col]] == group1), " (", group1, ") vs ",
          sum(sub_obj@meta.data[[group_col]] == group2), " (", group2, ")")

  DefaultAssay(sub_obj) <- "RNA"
  counts <- GetAssayData(sub_obj, layer = "counts")
  pct_expr <- Matrix::rowMeans(counts > 0)
  genes_keep <- names(pct_expr)[pct_expr >= min_pct_expr]

  norm_data <- GetAssayData(sub_obj, layer = "data")[genes_keep, , drop = FALSE]
  group_factor <- factor(as.character(sub_obj@meta.data[[group_col]]), levels = c(group2, group1))
  design <- model.matrix(~ group_factor)
  colnames(design) <- c("Intercept", "group1_vs_group2")
  fit <- eBayes(lmFit(as.matrix(norm_data), design))
  limma_res <- topTable(fit, coef = "group1_vs_group2", number = Inf, sort.by = "none")
  limma_res$gene <- rownames(limma_res)
  limma_res <- limma_res %>% transmute(gene, limma_logFC = logFC, limma_pval = P.Value, limma_padj = adj.P.Val)

  wilcox_all <- presto::wilcoxauc(sub_obj, group_by = group_col)
  wilcox_res <- wilcox_all %>% filter(group == group1, feature %in% genes_keep) %>%
    transmute(gene = feature, wilcox_logFC = logFC, wilcox_pval = pval, wilcox_padj = padj)

  scores_combined <- limma_res %>% inner_join(wilcox_res, by = "gene") %>%
    filter(!is.na(limma_padj), !is.na(wilcox_padj))

  candidate_genes <- scores_combined %>% filter(limma_padj < 0.1 | wilcox_padj < 0.1) %>% pull(gene)
  candidate_genes <- head(candidate_genes[order(
    pmin(scores_combined$limma_padj[match(candidate_genes, scores_combined$gene)],
         scores_combined$wilcox_padj[match(candidate_genes, scores_combined$gene)]))],
    n_candidate_genes)

  norm_data_cand <- GetAssayData(sub_obj, layer = "data")[candidate_genes, , drop = FALSE]
  y_bin <- as.integer(sub_obj@meta.data[[group_col]] == group1)
  LR_pvals <- sapply(candidate_genes, function(g) {
    x <- as.numeric(norm_data_cand[g, ])
    if (sd(x) == 0) return(NA_real_)
    fit_lr <- tryCatch(glm(y_bin ~ x, family = binomial()), error = function(e) NULL)
    if (is.null(fit_lr)) return(NA_real_)
    coef(summary(fit_lr))["x", "Pr(>|z|)"]
  })
  LR_padj <- p.adjust(LR_pvals, method = "BH")
  scores_combined$LR_selected <- scores_combined$gene %in% names(LR_padj)[!is.na(LR_padj) & LR_padj < CUTOFFpadj]

  X <- scale(t(as.matrix(norm_data_cand))); X[is.na(X)] <- 0
  lsvc_fit <- tryCatch(LiblineaR::LiblineaR(data = X, target = y_bin, type = 5, cost = 1, bias = TRUE),
                        error = function(e) NULL)
  LSVC_genes <- if (!is.null(lsvc_fit)) {
    coefs <- lsvc_fit$W[1, seq_len(ncol(X))]; names(coefs) <- colnames(X)
    names(coefs)[abs(coefs) > 1e-8]
  } else character(0)
  scores_combined$LSVC_selected <- scores_combined$gene %in% LSVC_genes

  saveRDS(scores_combined, file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds")))
  write.csv(scores_combined, file.path("DE_results", paste0("TABLE_scores_combined_", comparison_name, ".csv")),
            row.names = FALSE)
  scores_combined
}

run_or_skip <- function(seurat_obj, group_col, group1, group2, comparison_name) {
  path <- file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds"))
  if (file.exists(path)) {
    message(comparison_name, " ya existe en DE_results/, no se recalcula.")
  } else {
    run_de_comparison(seurat_obj, group_col, group1, group2, comparison_name)
  }
}

# =============================================================================
# LAS 4 COMPARACIONES
# =============================================================================

# 1. Metastasis vs nonmetastasis, DENTRO de Niche (reusa si ya existe del script 21)
run_or_skip(tumor, "niche_group", "Niche - metastasis", "Niche - nonmetastasis",
            "niche_meta_vs_niche_nonmeta")

# 2. Metastasis vs nonmetastasis, DENTRO de Nonniche -- NUEVA
run_or_skip(tumor, "niche_group", "Nonniche - metastasis", "Nonniche - nonmetastasis",
            "nonniche_meta_vs_nonniche_nonmeta")

# 3. Malignant vs Normal, DENTRO de Niche + metastasis -- NUEVA
run_or_skip(tumor, "niche_status_malig",
            "Niche - metastasis - Malignant", "Niche - metastasis - Normal",
            "niche_meta_malig_vs_normal")

# 4. Malignant vs Normal, DENTRO de Nonniche + metastasis -- NUEVA
run_or_skip(tumor, "niche_status_malig",
            "Nonniche - metastasis - Malignant", "Nonniche - metastasis - Normal",
            "nonniche_meta_malig_vs_normal")

message("\n============================================================")
message("LISTO. En DE_results/:")
message("  scores_combined_niche_meta_vs_niche_nonmeta.rds/.csv")
message("  scores_combined_nonniche_meta_vs_nonniche_nonmeta.rds/.csv")
message("  scores_combined_niche_meta_malig_vs_normal.rds/.csv")
message("  scores_combined_nonniche_meta_malig_vs_normal.rds/.csv")
message("============================================================")
