# =============================================================================
# PROYECCION DE REFERENCIA -- vistas adicionales, malignant vs normal
# =============================================================================
# Reutiliza los objetos ya mapeados por el script 60 (query_niche_mapped.rds,
# query_nonniche_mapped.rds) -- NO se vuelve a correr FindTransferAnchors/
# MapQuery, solo se generan nuevas figuras/tablas a partir de lo ya calculado.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_reference_mapping", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 12, height = 10, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: cargar lo ya calculado
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")
atlas           <- readRDS("reference_atlas/atlas_with_umap_model.rds")   # solo para el fondo gris del UMAP

atlas_umap_df <- as.data.frame(Embeddings(atlas, "umap"))
colnames(atlas_umap_df) <- c("UMAP_1", "UMAP_2")

# =============================================================================
# PASO 2: tabla combinada -- niche + nonniche juntos, con columna de niche
#         explicita, restringida a TUMOR (malignant/normal)
# =============================================================================
build_tumor_df <- function(query_mapped, niche_label) {
  query_mapped@meta.data %>%
    filter(compartment == "Tumor") %>%
    dplyr::select(celltype_own, predicted.atlas_subcluster, predicted.atlas_subcluster.score) %>%
    mutate(niche = niche_label,
           UMAP_1 = Embeddings(query_mapped, "ref.umap")[, 1],
           UMAP_2 = Embeddings(query_mapped, "ref.umap")[, 2]) %>%
    tibble::rownames_to_column("cell_barcode")
}

tumor_niche_df    <- build_tumor_df(niche_mapped,    "Niche")
tumor_nonniche_df <- build_tumor_df(nonniche_mapped, "Nonniche")
tumor_combined_df <- bind_rows(tumor_niche_df, tumor_nonniche_df) %>%
  mutate(group4 = paste0(niche, " - ", celltype_own))

write.csv(tumor_combined_df, "TABLE_reference_mapping_tumor_combined_malignancy.csv", row.names = FALSE)

# =============================================================================
# PASO 3: UMAP de 4 paneles -- Niche-Malignant, Niche-Normal, Nonniche-
#         Malignant, Nonniche-Normal, cada uno resaltado sobre el atlas
#         completo en gris de fondo
# =============================================================================
group4_levels <- c("Niche - Malignant", "Niche - Normal", "Nonniche - Malignant", "Nonniche - Normal")
group4_colors <- c("Niche - Malignant" = "#E41A1C", "Niche - Normal" = "#377EB8",
                    "Nonniche - Malignant" = "#FF7F00", "Nonniche - Normal" = "#4DAF4A")

plot_highlighted_panel <- function(df, group_label) {
  df_highlight <- df %>% filter(group4 == group_label)
  ggplot() +
    geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2), color = "grey90", size = 0.3, alpha = 0.4) +
    geom_point(data = df_highlight, aes(x = UMAP_1, y = UMAP_2), color = group4_colors[group_label], size = 0.9) +
    theme_classic(base_size = 10) +
    labs(title = paste0(group_label, " (n=", nrow(df_highlight), ")"), x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 10, face = "bold"))
}

panels_4 <- lapply(group4_levels, function(g) plot_highlighted_panel(tumor_combined_df, g))
grid_4panel <- wrap_plots(panels_4, ncol = 2) +
  plot_annotation(title = "Celulas TUMOR proyectadas sobre el atlas -- por niche x malignancy",
                   theme = theme(plot.title = element_text(size = 13, face = "bold")))

save_plot_multi(grid_4panel, "figures_reference_mapping/PROJECTION_tumor_4groups_niche_malignancy",
                 width = 11, height = 9)

# =============================================================================
# PASO 4: UMAP unico -- los 4 grupos superpuestos a la vez (no en paneles
#         separados), para comparar solapamiento/separacion directamente
# =============================================================================
tumor_combined_df$group4 <- factor(tumor_combined_df$group4, levels = group4_levels)

p_overlay <- ggplot() +
  geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2), color = "grey92", size = 0.3, alpha = 0.4) +
  geom_point(data = tumor_combined_df, aes(x = UMAP_1, y = UMAP_2, color = group4), size = 0.7, alpha = 0.8) +
  scale_color_manual(values = group4_colors, name = NULL) +
  theme_classic(base_size = 11) +
  labs(title = "Celulas TUMOR -- los 4 grupos superpuestos sobre el atlas", x = "UMAP 1", y = "UMAP 2") +
  guides(color = guide_legend(override.aes = list(size = 3)))

save_plot_multi(p_overlay, "figures_reference_mapping/PROJECTION_tumor_overlay_niche_malignancy",
                 width = 9, height = 7)

# =============================================================================
# PASO 5: barplot de composicion -- %% de cada subcluster del atlas, DENTRO
#         de cada uno de los 4 grupos (niche x malignancy)
# =============================================================================
comp_tab <- tumor_combined_df %>%
  count(group4, predicted.atlas_subcluster) %>%
  group_by(group4) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

write.csv(comp_tab, "TABLE_reference_mapping_tumor_subcluster_composition_4groups.csv", row.names = FALSE)

p_comp <- ggplot(comp_tab, aes(x = predicted.atlas_subcluster, y = pct, fill = group4)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = group4_colors, name = NULL) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top") +
  labs(title = "%% de celulas TUMOR por subcluster del atlas -- niche x malignancy",
       x = NULL, y = "% of cells (dentro de cada grupo)")

save_plot_multi(p_comp, "figures_reference_mapping/BARPLOT_tumor_subcluster_composition_4groups",
                 width = 11, height = 6)

# =============================================================================
# PASO 6: heatmap resumen -- tabla de contingencia niche x malignancy x
#         subcluster, como matriz (para ver de un vistazo donde se concentra
#         cada grupo)
# =============================================================================
if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {
  library(ComplexHeatmap)
  library(circlize)

  comp_wide <- comp_tab %>%
    dplyr::select(group4, predicted.atlas_subcluster, pct) %>%
    pivot_wider(names_from = group4, values_from = pct, values_fill = 0) %>%
    tibble::column_to_rownames("predicted.atlas_subcluster")
  comp_mat <- as.matrix(comp_wide[, group4_levels[group4_levels %in% colnames(comp_wide)]])

  pdf("figures_reference_mapping/HEATMAP_tumor_subcluster_composition_4groups.pdf", width = 7, height = 6)
  draw(Heatmap(comp_mat, name = "%% cells",
               col = colorRamp2(c(0, max(comp_mat)), c("white", "#B2182B")),
               cluster_columns = FALSE,
               cell_fun = function(j, i, x, y, width, height, fill) {
                 grid.text(sprintf("%.1f", comp_mat[i, j]), x, y, gp = gpar(fontsize = 7))
               },
               column_title = "%% subcluster del atlas, por grupo (niche x malignancy)"))
  dev.off()
} else {
  message("(Opcional) install.packages('ComplexHeatmap') para el heatmap resumen.")
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_reference_mapping_tumor_combined_malignancy.csv")
message("  TABLE_reference_mapping_tumor_subcluster_composition_4groups.csv")
message("  figures_reference_mapping/PROJECTION_tumor_4groups_niche_malignancy.pdf/.svg/.tiff")
message("  figures_reference_mapping/PROJECTION_tumor_overlay_niche_malignancy.pdf/.svg/.tiff")
message("  figures_reference_mapping/BARPLOT_tumor_subcluster_composition_4groups.pdf/.svg/.tiff")
message("  figures_reference_mapping/HEATMAP_tumor_subcluster_composition_4groups.pdf  (si ComplexHeatmap esta instalado)")
message("============================================================")
