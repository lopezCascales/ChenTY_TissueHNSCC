# =============================================================================
# DE -- metastasis vs nonmetastasis, GLOBAL (niche pooled), en CD8 T cells
# =============================================================================
# "CD8 T cells" aqui = celulas dentro del compartimento TUMOR-anotado cuya
# clasificacion por marcadores (script 73) es biological_label == "CD8 T cell"
# (CD3+CD4-CD8+) -- son linfocitos T CD8 reales por expresion, simplemente
# etiquetados "Tumor" en el objeto original. Se comparan por METASTASIS vs
# NONMETASTASIS, juntando Niche y Nonniche (global, sin separar por niche).
#
# Requiere haber corrido el script 73 (TABLE_CD3CD4CD8_per_cell.csv) y el
# script 60 (query_niche_mapped.rds / query_nonniche_mapped.rds).
#
# Mismo pipeline de DE que el resto del proyecto: limma (celula a celula,
# metodo principal) + Wilcoxon (presto) + regresion logistica + LSVC
# (LiblineaR) como verificacion cruzada. padj<0.05, |log2FC|>log2(1.1).

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(svglite)
library(limma)
library(presto)

count <- dplyr::count; select <- dplyr::select; filter <- dplyr::filter
mutate <- dplyr::mutate; summarise <- dplyr::summarise; arrange <- dplyr::arrange

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_volcano", showWarnings = FALSE)

# =============================================================================
# PASO 1: identificar las celulas CD8 T cell (script 73) y recuperarlas de
# los objetos mapeados (script 60)
# =============================================================================
cls <- read.csv("TABLE_CD3CD4CD8_per_cell.csv", stringsAsFactors = FALSE)
cd8_cells <- cls %>% filter(biological_label == "CD8 T cell")

message("CD8 T cells (dentro del compartimento Tumor-anotado), por niche x status:")
print(table(cd8_cells$niche, cd8_cells$status))
message("\nTotal GLOBAL (niche agrupado), por status:")
print(table(cd8_cells$status))

MIN_CELLS_PER_GROUP <- 10
tab_status <- table(cd8_cells$status)
if (any(tab_status < MIN_CELLS_PER_GROUP)) {
  message("\nAVISO: algun grupo tiene menos de ", MIN_CELLS_PER_GROUP, " celulas -- el DE celula a ",
          "celula sera posible pero con poca potencia estadistica. Revisa los numeros de arriba ",
          "antes de interpretar el resultado.")
}

niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

# un solo objeto Seurat con SOLO las celulas CD8 T cell, Niche+Nonniche juntas
cd8_niche    <- subset(niche_mapped,    cells = cd8_cells$cell[cd8_cells$niche == "Niche"])
cd8_nonniche <- subset(nonniche_mapped, cells = cd8_cells$cell[cd8_cells$niche == "Nonniche"])

common_genes <- intersect(rownames(cd8_niche), rownames(cd8_nonniche))
cd8_obj <- merge(cd8_niche[common_genes, ], cd8_nonniche[common_genes, ])
cd8_obj <- JoinLayers(cd8_obj)
cd8_obj$status <- cls$status[match(colnames(cd8_obj), cls$cell)]

message("\nObjeto CD8 T cell final (Niche+Nonniche, global): ", ncol(cd8_obj), " celulas")
print(table(cd8_obj$status))

# =============================================================================
# PASO 2: funcion de DE (identica al patron usado en el resto del proyecto)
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

  sub_obj <- NormalizeData(sub_obj, verbose = FALSE)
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

  if (length(candidate_genes) >= 2) {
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
  } else {
    message("Menos de 2 genes candidatos -- se omiten LR y LSVC para esta comparacion.")
    scores_combined$LR_selected <- FALSE
    scores_combined$LSVC_selected <- FALSE
  }

  saveRDS(scores_combined, file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds")))
  write.csv(scores_combined, file.path("DE_results", paste0("TABLE_scores_combined_", comparison_name, ".csv")),
           row.names = FALSE)
  scores_combined
}

# =============================================================================
# PASO 3: correr el DE
# =============================================================================
de_cd8_global <- run_de_comparison(cd8_obj, "status", "metastasis", "nonmetastasis",
                                   "cd8Tcells_global_meta_vs_nonmeta")

sig <- de_cd8_global %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc)
message("\nGenes significativos (limma, padj<", CUTOFFpadj, ", |log2FC|>", round(CUTOFFfc, 3), "): ", nrow(sig))
message("  Up en metastasis: ", sum(sig$limma_logFC > 0))
message("  Up en nonmetastasis: ", sum(sig$limma_logFC < 0))
write.csv(sig %>% arrange(limma_padj), "TABLE_DE_cd8Tcells_global_significant.csv", row.names = FALSE)

# =============================================================================
# PASO 4: volcano plot
# =============================================================================
save_plot_multi <- function(p, filename_base, width = 8, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
        dpi = dpi, compression = "lzw", device = "tiff")
}

df <- de_cd8_global %>%
  filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
  mutate(neg_log10_padj = -log10(pmax(limma_padj, 1e-300)),
        direction = case_when(limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up (metastasis)",
                              limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Up (nonmetastasis)",
                              TRUE ~ "NS"))
top_labels <- df %>% filter(direction != "NS") %>% arrange(limma_padj) %>% head(20)

p_volcano <- ggplot(df, aes(x = limma_logFC, y = neg_log10_padj, color = direction)) +
  geom_point(size = 0.8, alpha = 0.6) +
  geom_vline(xintercept = c(-CUTOFFfc, CUTOFFfc), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = -log10(CUTOFFpadj), linetype = "dashed", color = "grey50", linewidth = 0.3) +
  ggrepel::geom_text_repel(data = top_labels, aes(label = gene), size = 2.8, color = "black",
                           fontface = "italic", max.overlaps = 30) +
  scale_color_manual(values = c("Up (metastasis)" = "#E41A1C", "Up (nonmetastasis)" = "#377EB8", "NS" = "grey80")) +
  theme_classic(base_size = 12) +
  labs(title = "CD8 T cells (within tumor-annotated compartment) -- metastasis vs nonmetastasis",
      subtitle = paste0("Global (niche pooled); n=", sum(cd8_obj$status == "metastasis"), " metastasis, ",
                        sum(cd8_obj$status == "nonmetastasis"), " nonmetastasis"),
      x = "log2FC (metastasis - nonmetastasis)", y = "-log10(padj)", color = NULL)
save_plot_multi(p_volcano, "figures_volcano/VOLCANO_cd8Tcells_global_meta_vs_nonmeta", width = 9, height = 7)

message("\n============================================================")
message("LISTO:")
message("  DE_results/scores_combined_cd8Tcells_global_meta_vs_nonmeta.rds / .csv")
message("  TABLE_DE_cd8Tcells_global_significant.csv")
message("  figures_volcano/VOLCANO_cd8Tcells_global_meta_vs_nonmeta.*")
message("============================================================")
