# =============================================================================
# FIBROBLASTOS / CAFs -- Niche-nonmetastasis: Malignant vs Normal
# =============================================================================
# Version de 33_CAF_niche_meta_malig_vs_normal.R, pero para Niche +
# NONmetastasis. Esta comparacion (niche_nonmeta_malig_vs_normal) no estaba
# calculada todavia -- se calcula aqui primero (misma metodologia de
# siempre: limma celula-a-celula + Wilcoxon + LR + LSVC) y se guarda en
# DE_results/ para quedar disponible en el resto del pipeline tambien.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(limma)
library(presto)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_fibroblast_CAF", showWarnings = FALSE)

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"

tumor@meta.data$niche_status_malig <- paste0(
  as.character(tumor@meta.data[[NICHE_COL]]), " - ",
  as.character(tumor@meta.data[[STATUS_COL]]), " - ",
  as.character(tumor@meta.data[[MALIGNANT_COL]])
)

GROUP1 <- "Niche - nonmetastasis - Malignant"
GROUP2 <- "Niche - nonmetastasis - Normal"
COMPARISON_NAME <- "niche_nonmeta_malig_vs_normal"

# =============================================================================
# PASO 0: calcular el DE que falta (si no existe ya en DE_results/)
# =============================================================================
scores_path <- file.path("DE_results", paste0("scores_combined_", COMPARISON_NAME, ".rds"))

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

if (file.exists(scores_path)) {
  message(COMPARISON_NAME, " ya existe en DE_results/, no se recalcula.")
} else {
  run_de_comparison(tumor, "niche_status_malig", GROUP1, GROUP2, COMPARISON_NAME)
}

# =============================================================================
# PASO 1: subset a los 2 grupos + helpers (igual que el script 33)
# =============================================================================
tumor_sub <- subset(tumor, cells = colnames(tumor)[tumor@meta.data$niche_status_malig %in% c(GROUP1, GROUP2)])
tumor_sub@meta.data$niche_status_malig <- factor(tumor_sub@meta.data$niche_status_malig,
                                                   levels = c(GROUP2, GROUP1))
group_colors <- setNames(c("#377EB8", "#E41A1C"), c(GROUP2, GROUP1))

message("\nCelulas en la comparacion: ", ncol(tumor_sub))
print(table(tumor_sub@meta.data$niche_status_malig))

save_ggplot_multi <- function(p, filename_base, width = 7, height = 6.5, dpi = 300) {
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

caf_sigs <- list(
  "Pan-fibroblast" = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM"),
  "myCAF"          = c("ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2"),
  "iCAF"           = c("IL6","CXCL12","PDGFRA","CFD","LMNA","IL8","CXCL1","CXCL2"),
  "apCAF"          = c("HLA-DRA","HLA-DRB1","CD74","HLA-DQA1")
)
canonical_genes <- c("ACTA2","FAP","PDGFRA","PDGFRB","COL1A1","COL1A2","POSTN","FN1")
canonical_genes <- canonical_genes[canonical_genes %in% rownames(tumor_sub)]

# =============================================================================
# 2. COMPOSICION -- % Fibroblasts, Fisher exacto
# =============================================================================
comp_tab <- tumor_sub@meta.data %>%
  count(niche_status_malig, .data[[CELLTYPE_COL]]) %>%
  group_by(niche_status_malig) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  rename(celltype = 2)

fibro_comp <- comp_tab %>% filter(celltype == "Fibroblasts")
write.csv(fibro_comp, "TABLE_fibroblast_composition_niche_nonmeta_malig_vs_normal.csv", row.names = FALSE)
message("\n%% de Fibroblastos:")
print(fibro_comp %>% dplyr::select(niche_status_malig, n, pct))

n_fibro <- setNames(rep(0, 2), c(GROUP1, GROUP2))
n_fibro[fibro_comp$niche_status_malig] <- fibro_comp$n
n_total <- table(tumor_sub@meta.data$niche_status_malig)
tab_2x2 <- matrix(c(n_fibro[GROUP1], n_total[GROUP1] - n_fibro[GROUP1],
                     n_fibro[GROUP2], n_total[GROUP2] - n_fibro[GROUP2]),
                   nrow = 2, byrow = TRUE)
ft <- fisher.test(tab_2x2)
message("Fisher exacto (composicion Fibroblastos): p = ", signif(ft$p.value, 4))

p_comp <- ggplot(fibro_comp, aes(x = niche_status_malig, y = pct, fill = niche_status_malig)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct, n)), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = group_colors) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1)) +
  labs(title = "%% Fibroblastos -- Niche-nonmetastasis: Malignant vs Normal",
       subtitle = paste0("Fisher exacto p = ", signif(ft$p.value, 3)),
       x = NULL, y = "% of cells")
save_ggplot_multi(p_comp, "figures_fibroblast_CAF/BARPLOT_fibroblast_composition_niche_nonmeta_malig_vs_normal",
                   width = 5.5, height = 6)

# =============================================================================
# 3. MODULE SCORES CAF
# =============================================================================
set.seed(1234)
for (nm in names(caf_sigs)) {
  genes_ok <- caf_sigs[[nm]][caf_sigs[[nm]] %in% rownames(tumor_sub)]
  if (length(genes_ok) < 2) next
  col_name <- paste0("caf_", gsub("[^A-Za-z0-9]", "_", nm))
  tumor_sub <- AddModuleScore(tumor_sub, features = list(genes_ok), name = col_name, nbin = 19)
}
caf_score_cols <- grep("^caf_.*1$", colnames(tumor_sub@meta.data), value = TRUE)
names(caf_score_cols) <- gsub("^caf_|1$", "", caf_score_cols) %>% gsub("_", "-", .)

caf_score_stats <- list()
for (i in seq_along(caf_score_cols)) {
  sc <- caf_score_cols[i]; nm <- names(caf_score_cols)[i]
  df <- tumor_sub@meta.data
  wt <- wilcox.test(df[[sc]][df$niche_status_malig == GROUP1],
                     df[[sc]][df$niche_status_malig == GROUP2])
  caf_score_stats[[nm]] <- data.frame(signature = nm, p_value = wt$p.value)

  p_v <- ggplot(df, aes(x = niche_status_malig, y = .data[[sc]], fill = niche_status_malig)) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
    scale_fill_manual(values = group_colors) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1)) +
    labs(title = paste0("CAF module score: ", nm), x = NULL, y = "Module score") +
    ggpubr::stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.2)
  save_ggplot_multi(p_v, sprintf("figures_fibroblast_CAF/VIOLIN_caf_score_niche_nonmeta_malig_%s", nm),
                     width = 5.5, height = 6)
}
caf_score_stats <- bind_rows(caf_score_stats)
caf_score_stats$padj <- p.adjust(caf_score_stats$p_value, method = "BH")
write.csv(caf_score_stats, "TABLE_caf_module_scores_niche_nonmeta_malig_vs_normal_pvalues.csv", row.names = FALSE)

# =============================================================================
# 4. VIOLINES DE GENES CANONICOS
# =============================================================================
expr_df <- FetchData(tumor_sub, vars = c(canonical_genes, "niche_status_malig"))
for (g in canonical_genes) {
  p_g <- ggplot(expr_df, aes(x = niche_status_malig, y = .data[[g]], fill = niche_status_malig)) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
    geom_jitter(width = 0.15, size = 0.6, alpha = 0.5, color = "black") +
    scale_fill_manual(values = group_colors) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1)) +
    labs(title = g, x = NULL, y = "Log-normalized expression") +
    ggpubr::stat_compare_means(method = "wilcox.test", label = "p.format", size = 3.2)
  save_ggplot_multi(p_g, sprintf("figures_fibroblast_CAF/VIOLIN_gene_niche_nonmeta_malig_%s", g),
                     width = 5.5, height = 6)
}

# =============================================================================
# 5. HEATMAP -- significancia del DE recien calculado en el PASO 0
# =============================================================================
all_caf_genes <- unique(unlist(caf_sigs))
all_caf_genes <- all_caf_genes[all_caf_genes %in% rownames(tumor_sub)]

expr_all <- FetchData(tumor_sub, vars = c(all_caf_genes, "niche_status_malig"))
mean_expr <- expr_all %>%
  group_by(niche_status_malig) %>%
  summarise(across(all_of(all_caf_genes), mean), .groups = "drop") %>%
  column_to_rownames("niche_status_malig") %>%
  t()
mean_expr <- mean_expr[, c(GROUP1, GROUP2), drop = FALSE]

mean_expr_z <- t(scale(t(mean_expr)))
mean_expr_z[is.na(mean_expr_z)] <- 0

write.csv(as.data.frame(mean_expr), "TABLE_caf_genes_mean_expression_niche_nonmeta_malig_vs_normal_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_caf_genes_mean_expression_niche_nonmeta_malig_vs_normal_zscore.csv")

de_scores <- readRDS(scores_path)
gene_padj <- setNames(de_scores$limma_padj[match(all_caf_genes, de_scores$gene)], all_caf_genes)
gene_logfc <- setNames(de_scores$limma_logFC[match(all_caf_genes, de_scores$gene)], all_caf_genes)

gene_sig <- sapply(rownames(mean_expr_z), function(g) {
  hits <- names(caf_sigs)[sapply(caf_sigs, function(s) g %in% s)]
  hits[1]
})
sig_colors <- setNames(RColorBrewer::brewer.pal(max(3, length(caf_sigs)), "Set2")[seq_along(caf_sigs)],
                        names(caf_sigs))
row_ann <- rowAnnotation(
  Signature = gene_sig,
  DE_logFC = anno_barplot(gene_logfc[rownames(mean_expr_z)],
                           gp = gpar(fill = ifelse(gene_logfc[rownames(mean_expr_z)] > 0, "#E41A1C", "#377EB8")),
                           width = unit(1.5, "cm")),
  col = list(Signature = sig_colors)
)

draw_caf_ht <- function() {
  draw(Heatmap(
    mean_expr_z, name = "Z-score\n(expr. media)",
    col = colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C")),
    left_annotation = row_ann,
    cluster_columns = FALSE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    column_title = "Genes CAF -- Niche-nonmetastasis: Malignant vs Normal\n* = padj<0.05",
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      gname <- rownames(mean_expr_z)[i]
      p <- gene_padj[gname]
      if (!is.na(p) && p < 0.05) {
        grid.text("*", x, y, gp = gpar(fontsize = 13, fontface = "bold",
                                        col = ifelse(abs(mean_expr_z[i, j]) > 1, "white", "black")))
      }
    },
    rect_gp = gpar(col = "white", lwd = 0.5)
  ))
}
save_heatmap_multi(draw_caf_ht, "figures_fibroblast_CAF/HEATMAP_caf_genes_niche_nonmeta_malig_vs_normal",
                    width = 7, height = max(6, 0.3 * length(all_caf_genes) + 2))

message("\n============================================================")
message("LISTO:")
message("  DE_results/scores_combined_niche_nonmeta_malig_vs_normal.rds  (nueva)")
message("  TABLE_fibroblast_composition_niche_nonmeta_malig_vs_normal.csv")
message("  TABLE_caf_module_scores_niche_nonmeta_malig_vs_normal_pvalues.csv")
message("  TABLE_caf_genes_mean_expression_niche_nonmeta_malig_vs_normal_raw.csv / _zscore.csv")
message("  figures_fibroblast_CAF/BARPLOT_fibroblast_composition_niche_nonmeta_malig_vs_normal.*")
message("  figures_fibroblast_CAF/VIOLIN_caf_score_niche_nonmeta_malig_*.*  (", length(caf_score_cols), " firmas)")
message("  figures_fibroblast_CAF/VIOLIN_gene_niche_nonmeta_malig_*.*  (", length(canonical_genes), " genes)")
message("  figures_fibroblast_CAF/HEATMAP_caf_genes_niche_nonmeta_malig_vs_normal.*")
message("============================================================")
