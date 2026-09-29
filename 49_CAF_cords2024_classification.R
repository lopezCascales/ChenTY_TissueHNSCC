# =============================================================================
# CAFs -- clasificacion segun Cords, de Souza & Bodenmiller (Cancer Cell, 2024)
# =============================================================================
# REFERENCIA:
#   Cords, L., de Souza, N., Bodenmiller, B. "Classifying cancer-associated
#   fibroblasts -- The good, the bad, and the target." Cancer Cell.
#   2024;42(9):1480-1485. doi:10.1016/j.ccell.2024.08.011
#
# Los 8 subtipos y sus genes marcadores (Figura 2 del paper): para cada
# subtipo se combinan los marcadores "fiables" que los autores proponen
# (arriba de la linea en su figura) con los marcadores de literatura mas
# citados (abajo de la linea), para tener firmas lo bastante ricas para
# AddModuleScore. El paper propone 5 tipos centrales (mCAF, iCAF, vCAF,
# apCAF, tCAF), con dCAF/ifnCAF/rCAF como subtipos adicionales de mayor
# resolucion identificados en su propio estudio (breast/lung/colon/head-
# and-neck/pancreatic cancer scRNA-seq) -- se incluyen los 8 aqui.
#
# NOTA: myCAF se renombra a mCAF en este esquema (los autores argumentan
# que "matrix CAF" describe mejor su funcion que "myofibroblast CAF").

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05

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
group8_levels <- c(
  "Niche - metastasis - Malignant",    "Niche - metastasis - Normal",
  "Niche - nonmetastasis - Malignant", "Niche - nonmetastasis - Normal",
  "Nonniche - metastasis - Malignant", "Nonniche - metastasis - Normal",
  "Nonniche - nonmetastasis - Malignant", "Nonniche - nonmetastasis - Normal"
)
group8_levels <- group8_levels[group8_levels %in% unique(tumor@meta.data$niche_status_malig)]
tumor@meta.data$niche_status_malig <- factor(tumor@meta.data$niche_status_malig, levels = group8_levels)

REF_GROUP <- "Nonniche - nonmetastasis - Normal"

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 10, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 10, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# 0. FIRMAS CAF -- clasificacion Cords et al. 2024 (8 subtipos)
# =============================================================================
caf_sigs <- list(
  "mCAF (matrix)" = c("MMP11","POSTN","CTHRC1","LRRC15","FAP","COL11A1","PDPN","MMP14",
                       "COL1A1","VIM","ACTA2","S100A4","DCN","LUM","VCAN","COL14A1",
                       "FBLN1","FBLN2","LOX","LOXL1","CXCL14","COL6A3","FN1","COL3A1",
                       "SPON2","COL5A1","PDGFRA","INHBA"),
  "tCAF (tumor-like)" = c("NT5E","MME","FAP","PDPN","NDRG1","SLC2A1","TSPAN8"),
  "vCAF (vessel-assoc.)" = c("MCAM","ACTA2","NOTCH3","COL18A1","NR2F2","VEGFA"),
  "dCAF (dividing)" = c("MKI67","TUBA1B"),
  "iCAF (inflammatory)" = c("IL6","IL1B","CD34","PLA2G2A","DPP4","CFD","C3","PI16",
                             "CXCL12","CXCL14","ACTA2","CXCL2","PDGFRA","FAP","VIM",
                             "IGF1","CXCL13","ALDH1A1","CCL19","CCL21","CXCL8","CCL2",
                             "C4B","PTGDS","S100A4","DES"),
  "ifnCAF (interferon-resp.)" = c("CXCL9","CXCL10","CXCL11","IDO1","SLC14A1","NRG1",
                                    "BMP5","STC1","IL32"),
  "rCAF (reticular-like)" = c("CCL19","CCL21","CFD","CXCL14","MMP14","ADH1B","CXCL12",
                               "IL6","NOTCH3","VCAM1","CXCL13","CCL5"),
  "apCAF (antigen-present.)" = c("HLA-DRA","HLA-DQA1","CD74","IGFBP3","CXCL12","RBP1",
                                   "HLA-DPB1","COLEC11","TMEM56","CCL2")
)

for (nm in names(caf_sigs)) {
  ok <- sum(caf_sigs[[nm]] %in% rownames(tumor))
  message(sprintf("  %-28s %d / %d genes presentes", nm, ok, length(caf_sigs[[nm]])))
}

# =============================================================================
# 1. COMPOSICION -- %% Fibroblasts, los 8 grupos (sin cambios respecto a antes
#    -- la composicion no depende de la subclasificacion CAF)
# =============================================================================
comp_tab <- tumor@meta.data %>%
  count(niche_status_malig, .data[[CELLTYPE_COL]]) %>%
  group_by(niche_status_malig) %>%
  mutate(pct = n / sum(n) * 100, n_total = sum(n)) %>%
  ungroup() %>%
  rename(celltype = 2)
fibro_comp <- comp_tab %>% filter(celltype == "Fibroblasts")
write.csv(fibro_comp, "TABLE_fibroblast_composition_8groups_cordsCAF.csv", row.names = FALSE)

# =============================================================================
# 2. MODULE SCORES -- 8 firmas CAF, violin en los 8 grupos, Wilcoxon vs REF_GROUP
# =============================================================================
set.seed(1234)   # reproducibilidad: AddModuleScore usa sample() para genes control
for (nm in names(caf_sigs)) {
  genes_ok <- caf_sigs[[nm]][caf_sigs[[nm]] %in% rownames(tumor)]
  if (length(genes_ok) < 2) { message("Saltando ", nm, " (menos de 2 genes presentes)"); next }
  col_name <- paste0("cords_", gsub("[^A-Za-z0-9]", "_", nm))
  tumor <- AddModuleScore(tumor, features = list(genes_ok), name = col_name, nbin = 19)
}
score_cols <- grep("^cords_.*1$", colnames(tumor@meta.data), value = TRUE)
names(score_cols) <- gsub("^cords_|1$", "", score_cols)

ref_vals_list <- setNames(lapply(score_cols, function(sc) tumor@meta.data[[sc]][tumor@meta.data$niche_status_malig == REF_GROUP]), score_cols)

score_stats_all <- list()
kw_results <- list()
for (i in seq_along(score_cols)) {
  sc <- score_cols[i]; nm <- names(score_cols)[i]
  df <- tumor@meta.data
  other_groups <- setdiff(group8_levels, REF_GROUP)

  # --- Test OMNIBUS: Kruskal-Wallis, ¿hay alguna diferencia entre los 8
  #     grupos a la vez? (equivalente no parametrico de un ANOVA de 1 via) ---
  kt <- kruskal.test(df[[sc]], df$niche_status_malig)
  kw_results[[nm]] <- data.frame(signature = nm, kruskal_p = kt$p.value)

  # --- Test PAIRWISE: Wilcoxon, cada grupo vs la referencia -----------------
  wilcox_res <- lapply(other_groups, function(g) {
    g_vals <- df[[sc]][df$niche_status_malig == g]
    ref_vals <- ref_vals_list[[sc]]
    wt <- tryCatch(wilcox.test(g_vals, ref_vals), error = function(e) list(p.value = NA_real_))
    data.frame(signature = nm, group = g, p_value = wt$p.value)
  })
  wilcox_res <- bind_rows(wilcox_res)
  score_stats_all[[nm]] <- wilcox_res

  comparisons_list <- lapply(other_groups, function(g) c(REF_GROUP, g))

  p_v <- ggplot(df, aes(x = niche_status_malig, y = .data[[sc]], fill = niche_status_malig)) +
    geom_violin(alpha = 0.6, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.25, outlier.shape = NA, fill = "white", alpha = 0.85,
                 linewidth = 0.4, fatten = 2.5) +
    geom_jitter(width = 0.12, size = 0.6, alpha = 0.4, color = "black") +
    scale_fill_manual(values = setNames(ifelse(grepl("Malignant$", group8_levels), "#E41A1C", "#377EB8"), group8_levels)) +
    theme_bw() +
    labs(x = NULL, y = "Module score",
         title = paste0("CAF module score (Cords et al. 2024): ", nm),
         subtitle = paste0("Kruskal-Wallis global p = ", signif(kt$p.value, 3))) +
    theme(
      axis.text.x = element_text(size = 12, angle = 25, hjust = 1),
      axis.text.y = element_text(size = 13),
      plot.title  = element_text(size = 14),
      plot.subtitle = element_text(size = 10, color = "grey40"),
      axis.title.x = element_text(size = 14),
      axis.title.y = element_text(size = 14),
      legend.position = "none",
      axis.ticks.length = unit(0.12, "inches"),
      axis.line = element_line(color = "black", linewidth = 0.8),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank()
    ) +
    stat_compare_means(
      method = "wilcox.test",
      label = "p.signif",
      p.adjust.method = "BH",
      comparisons = comparisons_list,
      size = 5,
      lineheight = 1.1,
      color = "black"
    )
  save_ggplot_multi(p_v, sprintf("figures_fibroblast_CAF/VIOLIN_cordsCAF_%02d_%s", i,
                                  gsub("[^A-Za-z0-9]", "_", nm)), width = 11, height = 7)
}

kw_results <- bind_rows(kw_results)
kw_results$padj <- p.adjust(kw_results$kruskal_p, method = "BH")
write.csv(kw_results, "TABLE_cordsCAF_kruskalWallis_omnibus.csv", row.names = FALSE)
message("\n=== Kruskal-Wallis (test global, 8 grupos a la vez) ===")
print(kw_results)

score_stats_all <- bind_rows(score_stats_all)
score_stats_all$padj <- p.adjust(score_stats_all$p_value, method = "BH")  # BH global, todas las firmas x grupos
score_stats_all$sig_stars <- case_when(
  is.na(score_stats_all$padj)  ~ "n/a",
  score_stats_all$padj < 0.001 ~ "***",
  score_stats_all$padj < 0.01  ~ "**",
  score_stats_all$padj < 0.05  ~ "*",
  TRUE ~ "ns"
)
write.csv(score_stats_all, "TABLE_cordsCAF_module_scores_wilcoxon_vs_reference.csv", row.names = FALSE)

# =============================================================================
# 3. HEATMAP -- expresion media por gen y grupo (los 8 grupos), anotada por
#    subtipo CAF (Cords et al. 2024)
# =============================================================================
all_caf_genes <- unique(unlist(caf_sigs))
all_caf_genes <- all_caf_genes[all_caf_genes %in% rownames(tumor)]

expr_all <- FetchData(tumor, vars = c(all_caf_genes, "niche_status_malig"))
mean_expr <- expr_all %>%
  group_by(niche_status_malig) %>%
  summarise(across(all_of(all_caf_genes), mean), .groups = "drop") %>%
  column_to_rownames("niche_status_malig") %>%
  t()
mean_expr <- mean_expr[, group8_levels, drop = FALSE]

mean_expr_z <- t(scale(t(mean_expr)))
mean_expr_z[is.na(mean_expr_z)] <- 0

write.csv(as.data.frame(mean_expr), "TABLE_cordsCAF_genes_mean_expression_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_cordsCAF_genes_mean_expression_zscore.csv")

# Cada gen se asigna a su PRIMER subtipo (algunos genes son compartidos --
# p.ej. ACTA2 aparece en mCAF, vCAF e iCAF -- se anota el primero segun el
# orden de la lista de arriba, igual criterio que usamos en heatmaps previos)
gene_subtype <- sapply(rownames(mean_expr_z), function(g) {
  hits <- names(caf_sigs)[sapply(caf_sigs, function(s) g %in% s)]
  hits[1]
})
subtype_colors <- setNames(RColorBrewer::brewer.pal(8, "Set2"), names(caf_sigs))
row_ann <- rowAnnotation(Subtype = gene_subtype, col = list(Subtype = subtype_colors),
                          annotation_legend_param = list(Subtype = list(title_gp = gpar(fontsize = 8),
                                                                          labels_gp = gpar(fontsize = 7))))

draw_ht <- function() {
  draw(Heatmap(
    mean_expr_z, name = "Z-score\n(expr. media)",
    col = colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C")),
    left_annotation = row_ann,
    row_split = gene_subtype,
    cluster_columns = FALSE,
    cluster_row_slices = FALSE,
    row_names_gp = gpar(fontsize = 6.5),
    column_names_gp = gpar(fontsize = 8, fontface = "bold"),
    column_names_rot = 30,
    row_title_gp = gpar(fontsize = 0),
    column_title = "Genes CAF (Cords et al. 2024) -- expresion media, los 8 grupos",
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 0.3)
  ))
}
save_heatmap_multi(draw_ht, "figures_fibroblast_CAF/HEATMAP_cordsCAF_genes_8groups",
                    width = 9, height = max(8, 0.2 * length(all_caf_genes) + 3))

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_composition_8groups_cordsCAF.csv")
message("  TABLE_cordsCAF_kruskalWallis_omnibus.csv  (test global, 8 grupos)")
message("  TABLE_cordsCAF_module_scores_wilcoxon_vs_reference.csv  (pairwise vs referencia)")
message("  TABLE_cordsCAF_genes_mean_expression_raw.csv / _zscore.csv")
message("  figures_fibroblast_CAF/VIOLIN_cordsCAF_*.*  (", length(score_cols), " subtipos)")
message("  figures_fibroblast_CAF/HEATMAP_cordsCAF_genes_8groups.*")
message("============================================================")
