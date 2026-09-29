# =============================================================================
# VIOLIN PLOTS -- COL1A1, COL1A2, FN1, S100A11, ANXA2, ACTG1
# 3 figuras por gen: Niche (4 grupos) | Non Niche (4 grupos) | Los 8 juntos
# =============================================================================
# TEST ESTADISTICO (definido explicitamente, igual para las 3 figuras):
#   Wilcoxon rank-sum test, celula a celula, sobre la expresion log-
#   normalizada del gen. Cada grupo se compara contra el grupo de
#   referencia "Normal - nonmetastasis" (el estado mas basal: ni maligno
#   ni metastasico), NO contra los demas grupos entre si.
#
#   - En el panel "Niche" (4 grupos), la referencia es
#     "Niche - nonmetastasis - Normal" (el basal DENTRO del niche).
#   - En el panel "Non Niche" (4 grupos), la referencia es
#     "Nonniche - nonmetastasis - Normal" (el basal DENTRO de nonniche).
#   - En el panel de los 8 grupos juntos, se usa UNA referencia unica para
#     todos: "Nonniche - nonmetastasis - Normal" (el mas basal de los 8).
#     Esto es una decision explicita -- si prefieres usar la referencia
#     "Niche - nonmetastasis - Normal" en su lugar, cambia REF_GROUP_8 abajo.
#
#   En los 3 casos, los p-valores de Wilcoxon se corrigen por Benjamini-
#   Hochberg DENTRO de cada figura (3 comparaciones en los paneles de 4
#   grupos, 7 en el de 8 grupos) -- no se mezclan correcciones entre genes
#   ni entre figuras distintas.

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"

GENES <- c("COL1A1", "COL1A2", "FN1", "S100A11", "ANXA2", "ACTG1")
GENES <- GENES[GENES %in% rownames(tumor)]
message("Genes encontrados en el objeto: ", paste(GENES, collapse = ", "))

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

niche_levels    <- group8_levels[grepl("^Niche",    group8_levels)]
nonniche_levels <- group8_levels[grepl("^Nonniche", group8_levels)]

REF_GROUP_NICHE    <- "Niche - nonmetastasis - Normal"
REF_GROUP_NONNICHE <- "Nonniche - nonmetastasis - Normal"
REF_GROUP_8         <- "Nonniche - nonmetastasis - Normal"   # <-- ajustable

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 7, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

group8_colors <- setNames(
  ifelse(grepl("Malignant$", group8_levels), "#E41A1C", "#377EB8"),
  group8_levels
)

# =============================================================================
# FUNCION: violin de UN gen, en UN panel (subset de grupos + referencia)
# =============================================================================
make_violin_panel <- function(gene, expr_df, levels_panel, ref_group, panel_label, file_suffix) {

  df <- expr_df %>% filter(niche_status_malig %in% levels_panel)
  df$niche_status_malig <- factor(as.character(df$niche_status_malig), levels = levels_panel)

  ref_vals <- df[[gene]][df$niche_status_malig == ref_group]

  # --- Wilcoxon vs referencia, BH DENTRO de este panel (para la tabla) ------
  other_groups <- setdiff(levels_panel, ref_group)
  wilcox_res <- lapply(other_groups, function(g) {
    g_vals <- df[[gene]][df$niche_status_malig == g]
    if (length(g_vals) < 2 || length(ref_vals) < 2) {
      return(data.frame(group = g, n = length(g_vals), p_value = NA_real_))
    }
    wt <- wilcox.test(g_vals, ref_vals)
    data.frame(group = g, n = length(g_vals), p_value = wt$p.value)
  })
  wilcox_res <- bind_rows(wilcox_res)
  wilcox_res$padj <- p.adjust(wilcox_res$p_value, method = "BH")
  wilcox_res$sig_stars <- case_when(
    is.na(wilcox_res$padj)  ~ "n/a",
    wilcox_res$padj < 0.001 ~ "***",
    wilcox_res$padj < 0.01  ~ "**",
    wilcox_res$padj < 0.05  ~ "*",
    TRUE ~ "ns"
  )
  write.csv(wilcox_res, sprintf("TABLE_violin_%s_%s_wilcoxon_vs_reference.csv", gene, file_suffix),
            row.names = FALSE)

  # --- Lista de comparaciones para stat_compare_means: cada grupo vs la
  #     referencia, con corchete/linea propia (estilo solicitado) -----------
  comparisons_list <- lapply(other_groups, function(g) c(ref_group, g))

  p <- ggplot(df, aes(x = niche_status_malig, y = .data[[gene]], fill = niche_status_malig)) +
    geom_violin(alpha = 0.6, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.25, outlier.shape = NA, fill = "white", alpha = 0.85,
                 linewidth = 0.4, fatten = 2.5) +
    geom_jitter(width = 0.12, size = 0.6, alpha = 0.4, color = "black") +
    scale_fill_manual(values = group8_colors[levels_panel]) +
    theme_bw() +
    labs(x = NULL, y = "Expression",
         title = paste0(gene, " -- ", panel_label)) +
    theme(
      axis.text.x = element_text(size = 13, angle = 25, hjust = 1),
      axis.text.y = element_text(size = 13),
      plot.title  = element_text(size = 15),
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

  save_ggplot_multi(p, sprintf("figures_fibroblast_CAF/VIOLIN_%s_%s", gene, file_suffix),
                     width = ifelse(length(levels_panel) > 4, 11, 7), height = 6.5)
}

# =============================================================================
# CORRER LAS 3 FIGURAS POR GEN
# =============================================================================
expr_df_all <- FetchData(tumor, vars = c(GENES, "niche_status_malig"))

for (gene in GENES) {
  message("\n=== ", gene, " ===")

  make_violin_panel(gene, expr_df_all, niche_levels, REF_GROUP_NICHE,
                     "Niche (4 grupos)", "niche4")

  make_violin_panel(gene, expr_df_all, nonniche_levels, REF_GROUP_NONNICHE,
                     "Non Niche (4 grupos)", "nonniche4")

  make_violin_panel(gene, expr_df_all, group8_levels, REF_GROUP_8,
                     "Los 8 grupos", "8groups")
}

message("\n============================================================")
message("LISTO -- por cada uno de los ", length(GENES), " genes:")
message("  figures_fibroblast_CAF/VIOLIN_<gen>_niche4.pdf/.svg/.tiff")
message("  figures_fibroblast_CAF/VIOLIN_<gen>_nonniche4.pdf/.svg/.tiff")
message("  figures_fibroblast_CAF/VIOLIN_<gen>_8groups.pdf/.svg/.tiff")
message("  TABLE_violin_<gen>_<panel>_wilcoxon_vs_reference.csv  (3 por gen)")
message("============================================================")
