# =============================================================================
# FIBROBLASTOS / CAFs -- Niche-metastasis: Malignant vs Normal
# =============================================================================
# Version de 16_fibroblast_CAF_analysis.R, restringida a los 2 grupos que
# pediste: dentro de Niche + metastasis, celulas Malignant vs Normal. Misma
# comparacion exacta que "niche_meta_malig_vs_normal" del script 28/32, asi
# que reusamos ese DE ya calculado para la significancia en vez de
# recalcularla aparte.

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

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"   # tiene "Fibroblasts" como categoria

tumor@meta.data$niche_status_malig <- paste0(
  as.character(tumor@meta.data[[NICHE_COL]]), " - ",
  as.character(tumor@meta.data[[STATUS_COL]]), " - ",
  as.character(tumor@meta.data[[MALIGNANT_COL]])
)

GROUP1 <- "Niche - metastasis - Malignant"
GROUP2 <- "Niche - metastasis - Normal"

tumor_sub <- subset(tumor, cells = colnames(tumor)[tumor@meta.data$niche_status_malig %in% c(GROUP1, GROUP2)])
tumor_sub@meta.data$niche_status_malig <- factor(tumor_sub@meta.data$niche_status_malig,
                                                   levels = c(GROUP2, GROUP1))

group_colors <- setNames(c("#377EB8", "#E41A1C"), c(GROUP2, GROUP1))

message("Celulas en la comparacion: ", ncol(tumor_sub))
print(table(tumor_sub@meta.data$niche_status_malig))

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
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

# =============================================================================
# 0. FIRMAS CAF/FIBROBLASTO (mismas del script 16)
# =============================================================================
caf_sigs <- list(
  "Pan-fibroblast" = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM"),
  "myCAF"          = c("ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2"),
  "iCAF"           = c("IL6","CXCL12","PDGFRA","CFD","LMNA","IL8","CXCL1","CXCL2"),
  "apCAF"          = c("HLA-DRA","HLA-DRB1","CD74","HLA-DQA1")
)
canonical_genes <- c("ACTA2","FAP","PDGFRA","PDGFRB","COL1A1","COL1A2","POSTN","FN1")
canonical_genes <- canonical_genes[canonical_genes %in% rownames(tumor_sub)]

# =============================================================================
# 1. COMPOSICION -- % Fibroblasts, Malignant vs Normal (dentro Niche-metastasis)
# =============================================================================
comp_tab <- tumor_sub@meta.data %>%
  count(niche_status_malig, .data[[CELLTYPE_COL]]) %>%
  group_by(niche_status_malig) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  rename(celltype = 2)

fibro_comp <- comp_tab %>% filter(celltype == "Fibroblasts")
write.csv(fibro_comp, "TABLE_fibroblast_composition_niche_meta_malig_vs_normal.csv", row.names = FALSE)
message("\n%% de Fibroblastos:")
print(fibro_comp %>% dplyr::select(niche_status_malig, n, pct))

# Fisher exacto (mismo criterio que el script 31, mas preciso que prop.test
# con conteos bajos)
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
  labs(title = "%% Fibroblastos -- Niche-metastasis: Malignant vs Normal",
       subtitle = paste0("Fisher exacto p = ", signif(ft$p.value, 3)),
       x = NULL, y = "% of cells")
save_ggplot_multi(p_comp, "figures_fibroblast_CAF/BARPLOT_fibroblast_composition_niche_meta_malig_vs_normal",
                   width = 5.5, height = 6)

# =============================================================================
# 2. MODULE SCORES CAF -- violin, 2 grupos
# =============================================================================
set.seed(1234)   # reproducibilidad: AddModuleScore usa sample() para genes control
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

  save_ggplot_multi(p_v, sprintf("figures_fibroblast_CAF/VIOLIN_caf_score_niche_meta_malig_%s", nm),
                     width = 5.5, height = 6)
}
caf_score_stats <- bind_rows(caf_score_stats)
caf_score_stats$padj <- p.adjust(caf_score_stats$p_value, method = "BH")
write.csv(caf_score_stats, "TABLE_caf_module_scores_niche_meta_malig_vs_normal_pvalues.csv", row.names = FALSE)

# =============================================================================
# 3. VIOLINES DE GENES CANONICOS -- 2 grupos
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
  save_ggplot_multi(p_g, sprintf("figures_fibroblast_CAF/VIOLIN_gene_niche_meta_malig_%s", g),
                     width = 5.5, height = 6)
}

# =============================================================================
# 4. HEATMAP -- expresion media, 2 columnas, significancia del DE YA
#    CALCULADO (niche_meta_malig_vs_normal, script 28) en vez de recalcular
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

write.csv(as.data.frame(mean_expr), "TABLE_caf_genes_mean_expression_niche_meta_malig_vs_normal_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_caf_genes_mean_expression_niche_meta_malig_vs_normal_zscore.csv")

# Significancia: DE ya calculado en niche_meta_malig_vs_normal (script 28) --
# NO se recalcula aqui, se reutiliza
de_path <- "DE_results/scores_combined_niche_meta_malig_vs_normal.rds"
if (file.exists(de_path)) {
  de_scores <- readRDS(de_path)
  gene_padj <- setNames(de_scores$limma_padj[match(all_caf_genes, de_scores$gene)], all_caf_genes)
  gene_logfc <- setNames(de_scores$limma_logFC[match(all_caf_genes, de_scores$gene)], all_caf_genes)
} else {
  message("AVISO: no se encontro ", de_path, " -- el heatmap se hace sin marcar significancia.")
  gene_padj <- setNames(rep(NA_real_, length(all_caf_genes)), all_caf_genes)
  gene_logfc <- setNames(rep(NA_real_, length(all_caf_genes)), all_caf_genes)
}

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
    column_title = "Genes CAF -- Niche-metastasis: Malignant vs Normal\n* = padj<0.05 (DE ya calculado, script 28)",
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
save_heatmap_multi(draw_caf_ht, "figures_fibroblast_CAF/HEATMAP_caf_genes_niche_meta_malig_vs_normal",
                    width = 7, height = max(6, 0.3 * length(all_caf_genes) + 2))

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_composition_niche_meta_malig_vs_normal.csv")
message("  TABLE_caf_module_scores_niche_meta_malig_vs_normal_pvalues.csv")
message("  TABLE_caf_genes_mean_expression_niche_meta_malig_vs_normal_raw.csv / _zscore.csv")
message("  figures_fibroblast_CAF/BARPLOT_fibroblast_composition_niche_meta_malig_vs_normal.*")
message("  figures_fibroblast_CAF/VIOLIN_caf_score_niche_meta_malig_*.*  (", length(caf_score_cols), " firmas)")
message("  figures_fibroblast_CAF/VIOLIN_gene_niche_meta_malig_*.*  (", length(canonical_genes), " genes)")
message("  figures_fibroblast_CAF/HEATMAP_caf_genes_niche_meta_malig_vs_normal.*")
message("============================================================")
