# =============================================================================
# PROYECCION DE REFERENCIA -- anadiendo METASTASIS/NONMETASTASIS, tumor e
# immune (status aplica a AMBOS compartimentos -- es una propiedad de toda
# la muestra, no solo del tumor)
# =============================================================================
# Reutiliza niche_mapped/nonniche_mapped (scripts 60/61/62) -- no recalcula
# el mapeo. "status" ya estaba en los metadatos originales de tumor E
# immune (es la misma muestra de paciente para ambos compartimentos), asi
# que no hace falta remapear nada para anadir este eje.

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggnewscale)
library(patchwork)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_reference_mapping", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 14, height = 12, dpi = 300) {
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
atlas           <- readRDS("reference_atlas/atlas_with_umap_model.rds")

atlas_umap_df <- as.data.frame(Embeddings(atlas, "umap"))
colnames(atlas_umap_df) <- c("UMAP_1", "UMAP_2")
atlas_umap_df$atlas_classification <- atlas@meta.data$atlas_classification

atlas_colors <- c(
  "T cells" = "#AAB8E8", "Epithelial" = "#F2A9A0", "Myeloid" = "#A8D8A8",
  "Immune/Myeloid" = "#A8D8A8", "Fibroblasts" = "#E8EDA0", "B cells" = "#FFD199",
  "Mast" = "#EFC2DE", "Endothelial" = "#C9B8DC", "Muscle" = "#D3D3D3"
)

# --- Confirmar que 'status' existe en ambos objetos y ver niveles ---------
message("Niveles de 'status' en niche_mapped: ", paste(unique(niche_mapped$status), collapse = ", "))
message("Niveles de 'status' en nonniche_mapped: ", paste(unique(nonniche_mapped$status), collapse = ", "))

# =============================================================================
# PASO 2: construir el dataframe combinado, con niche + status + compartment
# + celltype_own (Malignant/Normal para tumor, consensus_celltype para immune)
# =============================================================================
build_full_df <- function(query_mapped, niche_label) {
  embed <- Embeddings(query_mapped, "ref.umap")
  data.frame(
    UMAP_1 = embed[, 1], UMAP_2 = embed[, 2],
    niche = niche_label,
    status = query_mapped$status,
    compartment = query_mapped$compartment,
    celltype_own = query_mapped$celltype_own
  )
}

full_df <- bind_rows(
  build_full_df(niche_mapped,    "Niche"),
  build_full_df(nonniche_mapped, "Nonniche")
) %>%
  mutate(niche_status = paste0(niche, " - ", status))

niche_status_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                          "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_status_levels <- niche_status_levels[niche_status_levels %in% unique(full_df$niche_status)]
full_df$niche_status <- factor(full_df$niche_status, levels = niche_status_levels)

message("\nCelulas por niche x status x compartment:")
print(table(full_df$niche_status, full_df$compartment))

write.csv(full_df, "TABLE_reference_mapping_niche_status_malignancy_combined.csv", row.names = FALSE)

# =============================================================================
# PASO 3: TUMOR -- 4 paneles (Niche-meta, Niche-nonmeta, Nonniche-meta,
# Nonniche-nonmeta), Malignant/Normal con borde negro dentro de cada uno
# =============================================================================
plot_tumor_panel <- function(df, group_label) {
  df_sub <- df %>% filter(niche_status == group_label, compartment == "Tumor")
  ggplot() +
    geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2, color = atlas_classification),
               size = 0.3, alpha = 0.55) +
    scale_color_manual(values = atlas_colors, guide = "none") +
    ggnewscale::new_scale_fill() +
    geom_point(data = df_sub, aes(x = UMAP_1, y = UMAP_2, fill = celltype_own),
               shape = 21, color = "black", size = 1.4, stroke = 0.25) +
    scale_fill_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#00CFCF"), name = NULL) +
    theme_classic(base_size = 9) +
    labs(title = paste0(group_label, " -- Tumor (n=", nrow(df_sub), ")"), x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 10, face = "bold"), legend.position = "bottom")
}

tumor_panels <- lapply(niche_status_levels, function(g) plot_tumor_panel(full_df, g))
grid_tumor <- wrap_plots(tumor_panels, ncol = 2, guides = "collect") &
  theme(legend.position = "bottom")
grid_tumor <- grid_tumor +
  plot_annotation(title = "TUMOR -- Malignant/Normal, por niche x status",
                   theme = theme(plot.title = element_text(size = 13, face = "bold")))

save_plot_multi(grid_tumor, "figures_reference_mapping/PROJECTION_tumor_niche_status_malignancy",
                 width = 11, height = 10)

# =============================================================================
# PASO 4: IMMUNE -- los mismos 4 paneles, celulas immune resaltadas (no hay
# malignancy en immune, asi que se muestran en un solo color para destacar
# sobre el fondo del atlas)
# =============================================================================
plot_immune_panel <- function(df, group_label) {
  df_sub <- df %>% filter(niche_status == group_label, compartment == "Immune")
  ggplot() +
    geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2, color = atlas_classification),
               size = 0.3, alpha = 0.55) +
    scale_color_manual(values = atlas_colors, name = "Atlas\ncell type") +
    ggnewscale::new_scale_color() +
    geom_point(data = df_sub, aes(x = UMAP_1, y = UMAP_2), color = "black", size = 1, alpha = 0.85) +
    theme_classic(base_size = 9) +
    labs(title = paste0(group_label, " -- Immune (n=", nrow(df_sub), ")"), x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 10, face = "bold"), legend.position = "none")
}

immune_panels <- lapply(niche_status_levels, function(g) plot_immune_panel(full_df, g))
grid_immune <- wrap_plots(immune_panels, ncol = 2) +
  plot_annotation(title = "IMMUNE -- celulas propias, por niche x status",
                   theme = theme(plot.title = element_text(size = 13, face = "bold")))

save_plot_multi(grid_immune, "figures_reference_mapping/PROJECTION_immune_niche_status",
                 width = 11, height = 10)

# =============================================================================
# PASO 5: tabla de composicion -- conteo de celulas por los 8 grupos finales
# de tumor (niche x status x malignancy)
# =============================================================================
comp_tumor <- full_df %>%
  filter(compartment == "Tumor") %>%
  mutate(group8 = paste0(niche_status, " - ", celltype_own)) %>%
  count(group8) %>%
  mutate(pct_of_tumor_cells = n / sum(n) * 100)
write.csv(comp_tumor, "TABLE_reference_mapping_tumor_group8_niche_status_malignancy_counts.csv", row.names = FALSE)

message("\nCelulas TUMOR por los 8 grupos (niche x status x malignancy):")
print(comp_tumor)

message("\n============================================================")
message("LISTO:")
message("  TABLE_reference_mapping_niche_status_malignancy_combined.csv")
message("  TABLE_reference_mapping_tumor_group8_niche_status_malignancy_counts.csv")
message("  figures_reference_mapping/PROJECTION_tumor_niche_status_malignancy.pdf/.svg/.tiff")
message("  figures_reference_mapping/PROJECTION_immune_niche_status.pdf/.svg/.tiff")
message("============================================================")
