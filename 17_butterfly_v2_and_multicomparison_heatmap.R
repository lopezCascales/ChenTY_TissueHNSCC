# =============================================================================
# BUTTERFLY PLOT v2 (ejes redefinidos) + HEATMAP MULTI-COMPARACION (logFC)
# =============================================================================
# Butterfly v2:
#   X = malignancy "pura" -- Malignant-metastasis vs Normal-nonmetastasis
#       (malig_meta_vs_normal_nonmeta, ya en DE_results/)
#   Y = metastasis en TODO el tumor -- metastasis vs nonmetastasis, sin
#       separar por malignidad (tumor_status, ya en DE_results/)
#
# Heatmap multi-comparacion ("tipo temporal"):
#   Ojo -- esto NO es un analisis de pseudotiempo/trayectoria real (no hay
#   inferencia de trayectoria tipo Monocle/Slingshot aqui). Es un heatmap
#   que pone en columnas una SECUENCIA de 4 comparaciones pairwise
#   (ordenadas de forma que insinuan un "gradiente" normal->maligno y
#   no-metastasico->metastasico), y en cada celda el logFC de ese gen en
#   esa comparacion concreta. Util para ver que genes responden sobre todo
#   al eje de malignidad, cuales al eje de metastasis, y cuales a ambos --
#   pero es una comparacion de 4 contrastes independientes, no una
#   trayectoria continua de verdad.
#
# Las 4 comparaciones (columnas del heatmap), en este orden:
#   1. malig_meta_vs_malig_nonmeta     (efecto metastasis, DENTRO de malignas)
#   2. malig_meta_vs_normal_meta       (efecto malignidad, DENTRO de metastasis)
#   3. normal_meta_vs_normal_nonmeta   (efecto metastasis, DENTRO de normales) -- NUEVA
#   4. malig_meta_vs_normal_nonmeta    (efecto combinado, los 2 extremos)

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(limma)
library(presto)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_fibroblast_CAF", showWarnings = FALSE)

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)

save_ggplot_multi <- function(p, filename_base, width = 9, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 8, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# PASO 0: calcular la comparacion que falta (Normal-metastasis vs
#         Normal-nonmetastasis) -- misma funcion que en el script 10, solo
#         que aqui la corremos una unica vez para esta comparacion nueva
# =============================================================================
comparison_name_new <- "normal_meta_vs_normal_nonmeta"
scores_path_new <- file.path("DE_results", paste0("scores_combined_", comparison_name_new, ".rds"))

if (!file.exists(scores_path_new)) {

  message("Calculando comparacion nueva: ", comparison_name_new, " ...")

  tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
  MALIGNANT_COL <- "scMalignantFinder_prediction"
  STATUS_COL    <- "status"
  tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                    as.character(tumor@meta.data[[STATUS_COL]]))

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
    scores_combined
  }

  run_de_comparison(tumor, "group4", "Normal - metastasis", "Normal - nonmetastasis",
                     comparison_name_new)
} else {
  message(comparison_name_new, " ya existe en DE_results/, no se recalcula.")
}

# =============================================================================
# PASO 1: BUTTERFLY PLOT v2
# =============================================================================
caf_genes <- c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM",
               "ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2",
               "IL6","CXCL12","CFD","LMNA","FAP","FN1")

scoresX <- readRDS("DE_results/scores_combined_malig_meta_vs_normal_nonmeta.rds")
scoresY <- readRDS("DE_results/scores_combined_tumor_status.rds")

butterfly_df <- scoresX %>%
  dplyr::select(gene, logFC_X = limma_logFC, padj_X = limma_padj) %>%
  inner_join(scoresY %>% dplyr::select(gene, logFC_Y = limma_logFC, padj_Y = limma_padj), by = "gene") %>%
  mutate(
    is_caf = gene %in% caf_genes,
    quadrant = case_when(
      logFC_X > 0 & logFC_Y > 0 ~ "++ (sube en ambas)",
      logFC_X < 0 & logFC_Y < 0 ~ "-- (baja en ambas)",
      logFC_X > 0 & logFC_Y < 0 ~ "+- (discordante)",
      logFC_X < 0 & logFC_Y > 0 ~ "-+ (discordante)",
      TRUE ~ "0"
    )
  )
write.csv(butterfly_df, "TABLE_butterfly_v2_malignancy_vs_metastasis.csv", row.names = FALSE)

p_butterfly2 <- ggplot(butterfly_df, aes(x = logFC_X, y = logFC_Y)) +
  geom_point(data = ~filter(.x, !is_caf), color = "grey80", size = 0.6, alpha = 0.5) +
  geom_point(data = ~filter(.x, is_caf), aes(color = quadrant), size = 2.2) +
  geom_text_repel(data = ~filter(.x, is_caf), aes(label = gene), size = 3,
                   max.overlaps = 20, segment.size = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_brewer(palette = "Set1", name = "Cuadrante\n(genes CAF)") +
  theme_classic(base_size = 11) +
  labs(
    title = "Butterfly plot v2",
    subtitle = "X = malignidad pura (Malignant-meta vs Normal-nonmeta)  |  Y = metastasis (todo el tumor)",
    x = "logFC -- Malignant-metastasis vs Normal-nonmetastasis",
    y = "logFC -- metastasis vs nonmetastasis (tumor completo)"
  )
save_ggplot_multi(p_butterfly2, "figures_fibroblast_CAF/BUTTERFLY_v2_malignancy_vs_metastasis",
                   width = 10, height = 8)

message("\nDistribucion de genes CAF por cuadrante (butterfly v2):")
print(table(butterfly_df$quadrant[butterfly_df$is_caf]))

# =============================================================================
# PASO 2: HEATMAP MULTI-COMPARACION (4 comparaciones en columnas)
# =============================================================================
comp_names_ordered <- c("malig_meta_vs_malig_nonmeta", "malig_meta_vs_normal_meta",
                         "normal_meta_vs_normal_nonmeta", "malig_meta_vs_normal_nonmeta")
comp_labels <- c("Malig.meta vs\nMalig.nonmeta", "Malig.meta vs\nNormal.meta",
                  "Normal.meta vs\nNormal.nonmeta", "Malig.meta vs\nNormal.nonmeta")

all_scores <- lapply(comp_names_ordered, function(nm) {
  readRDS(file.path("DE_results", paste0("scores_combined_", nm, ".rds")))
})
names(all_scores) <- comp_names_ordered

logfc_mat <- sapply(comp_names_ordered, function(nm) {
  df <- all_scores[[nm]]
  df$limma_logFC[match(caf_genes, df$gene)]
})
rownames(logfc_mat) <- caf_genes
colnames(logfc_mat) <- comp_labels
logfc_mat[is.na(logfc_mat)] <- 0

padj_mat <- sapply(comp_names_ordered, function(nm) {
  df <- all_scores[[nm]]
  df$limma_padj[match(caf_genes, df$gene)]
})
rownames(padj_mat) <- caf_genes

write.csv(as.data.frame(logfc_mat), "TABLE_multicomparison_logFC_CAF_genes.csv")

draw_multi_ht <- function() {
  draw(Heatmap(
    logfc_mat, name = "logFC",
    col = colorRamp2(c(-max(abs(logfc_mat)), 0, max(abs(logfc_mat))),
                      c("#377EB8", "white", "#E41A1C")),
    cluster_columns = FALSE,
    cluster_rows = TRUE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    column_title = "Genes CAF -- logFC a traves de las 4 comparaciones",
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      p <- padj_mat[i, j]
      if (!is.na(p) && p < CUTOFFpadj) grid.text("*", x, y, gp = gpar(fontsize = 12, col = "black"))
    },
    rect_gp = gpar(col = "white", lwd = 0.5)
  ))
}
save_heatmap_multi(draw_multi_ht, "figures_fibroblast_CAF/HEATMAP_multicomparison_logFC_CAF",
                    width = 8, height = max(6, 0.3 * length(caf_genes) + 2))

message("\n============================================================")
message("LISTO:")
message("  DE_results/scores_combined_normal_meta_vs_normal_nonmeta.rds  (nueva)")
message("  TABLE_butterfly_v2_malignancy_vs_metastasis.csv")
message("  TABLE_multicomparison_logFC_CAF_genes.csv")
message("  figures_fibroblast_CAF/BUTTERFLY_v2_malignancy_vs_metastasis.*")
message("  figures_fibroblast_CAF/HEATMAP_multicomparison_logFC_CAF.*")
message("    (* = padj < 0.05 en esa comparacion)")
message("============================================================")
