# =============================================================================
# PROYECCION DE REFERENCIA -- fondo del atlas COLOREADO por celltype (estilo
# Figura 1b del paper), con las celulas propias superpuestas encima
# =============================================================================
# Reutiliza lo ya calculado (scripts 60/61) -- no recalcula el mapeo. La
# unica diferencia respecto al script 61 es el FONDO: en vez de gris plano,
# se colorea por atlas_classification, con una paleta que imita la Figura 1b
# del paper (Kroehling et al. 2026), para que el contexto biologico del
# fondo sea visible de un vistazo, no solo "hay celulas aqui".
#
# NOTA: esto usa las coordenadas REALES del objeto .rds del atlas (no la
# imagen publicada del paper) -- es el mismo embedding que genero esa
# figura, asi que el resultado es equivalente pero completamente
# reproducible y sin depender de alinear una imagen estatica a mano.

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggnewscale)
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
atlas           <- readRDS("reference_atlas/atlas_with_umap_model.rds")

atlas_umap_df <- as.data.frame(Embeddings(atlas, "umap"))
colnames(atlas_umap_df) <- c("UMAP_1", "UMAP_2")
atlas_umap_df$atlas_classification <- atlas@meta.data$atlas_classification

# --- Paleta PASTEL (mas suave, para que las celulas propias destaquen encima) --
atlas_colors <- c(
  "T cells"        = "#AAB8E8",   # azul pastel
  "Epithelial"     = "#F2A9A0",   # rojo/salmon pastel
  "Myeloid"        = "#A8D8A8",   # verde pastel
  "Immune/Myeloid" = "#A8D8A8",
  "Fibroblasts"    = "#E8EDA0",   # amarillo-verde pastel
  "B cells"        = "#FFD199",   # naranja pastel
  "Mast"           = "#EFC2DE",   # rosa pastel
  "Endothelial"    = "#C9B8DC",   # morado pastel
  "Muscle"         = "#D3D3D3"    # gris pastel
)

# =============================================================================
# FUNCION: panel de fondo coloreado + celulas propias resaltadas encima
# =============================================================================
plot_on_colored_background <- function(query_meta_df, title_label, highlight_color = "black") {
  ggplot() +
    geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2, color = atlas_classification),
               size = 0.35, alpha = 0.6) +
    scale_color_manual(values = atlas_colors, name = "Atlas\ncell type") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    ggnewscale::new_scale_color() +
    geom_point(data = query_meta_df, aes(x = UMAP_1, y = UMAP_2),
               color = highlight_color, size = 0.9, alpha = 0.9) +
    theme_classic(base_size = 10) +
    labs(title = title_label, x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 11, face = "bold"))
}

# =============================================================================
# PASO 2: reconstruir los data.frames de query (tumor + immune) con sus
# coordenadas ref.umap, igual que en el script 61
# =============================================================================
build_query_df <- function(query_mapped, compartment_filter = NULL) {
  meta <- query_mapped@meta.data
  df <- data.frame(
    UMAP_1 = Embeddings(query_mapped, "ref.umap")[, 1],
    UMAP_2 = Embeddings(query_mapped, "ref.umap")[, 2],
    compartment = meta$compartment,
    celltype_own = meta$celltype_own
  )
  if (!is.null(compartment_filter)) df <- df %>% filter(compartment == compartment_filter)
  df
}

niche_tumor_df     <- build_query_df(niche_mapped,    "Tumor")
niche_immune_df    <- build_query_df(niche_mapped,    "Immune")
nonniche_tumor_df  <- build_query_df(nonniche_mapped, "Tumor")
nonniche_immune_df <- build_query_df(nonniche_mapped, "Immune")

# =============================================================================
# PASO 3: figuras -- fondo coloreado (estilo Fig 1b) + celulas propias encima
# =============================================================================
p_niche_tumor     <- plot_on_colored_background(niche_tumor_df,     "Niche -- Tumor",     "black")
p_niche_immune    <- plot_on_colored_background(niche_immune_df,    "Niche -- Immune",    "black")
p_nonniche_tumor  <- plot_on_colored_background(nonniche_tumor_df,  "Non Niche -- Tumor",  "black")
p_nonniche_immune <- plot_on_colored_background(nonniche_immune_df, "Non Niche -- Immune", "black")

grid_all <- (p_niche_tumor | p_niche_immune) / (p_nonniche_tumor | p_nonniche_immune) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Celulas propias (negro) proyectadas sobre el atlas (coloreado por celltype, estilo Fig. 1b)",
                   theme = theme(plot.title = element_text(size = 12, face = "bold")))

save_plot_multi(grid_all, "figures_reference_mapping/PROJECTION_colored_background_all4",
                 width = 13, height = 10)

# --- Version Malignant vs Normal, sobre el mismo fondo coloreado -----------
plot_malignancy_on_colored_bg <- function(query_mapped, niche_label) {
  embed <- Embeddings(query_mapped, "ref.umap")   # coordenadas de TODAS las celulas (tumor+immune)
  df <- query_mapped@meta.data %>%
    mutate(UMAP_1 = embed[, 1], UMAP_2 = embed[, 2]) %>%   # se anaden ANTES de filtrar -- mismo N de filas
    filter(compartment == "Tumor")                          # AHORA si se filtra, ya con coordenadas correctas

  ggplot() +
    geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2, color = atlas_classification),
               size = 0.35, alpha = 0.6) +
    scale_color_manual(values = atlas_colors, name = "Atlas\ncell type") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    ggnewscale::new_scale_color() +
    ggnewscale::new_scale_fill() +
    geom_point(data = df, aes(x = UMAP_1, y = UMAP_2, fill = celltype_own),
               shape = 21, color = "black", size = 1.6, stroke = 0.3) +
    scale_fill_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#00CFCF"), name = NULL) +
    guides(fill = guide_legend(override.aes = list(size = 4))) +
    theme_classic(base_size = 10) +
    labs(title = paste0(niche_label, " -- Tumor (Malignant/Normal)"), x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 11, face = "bold"))
}

p_niche_malig    <- plot_malignancy_on_colored_bg(niche_mapped,    "Niche")
p_nonniche_malig <- plot_malignancy_on_colored_bg(nonniche_mapped, "Non Niche")

grid_malig <- p_niche_malig | p_nonniche_malig
save_plot_multi(grid_malig, "figures_reference_mapping/PROJECTION_colored_background_malignancy",
                 width = 13, height = 6)

message("\n============================================================")
message("LISTO:")
message("  figures_reference_mapping/PROJECTION_colored_background_all4.pdf/.svg/.tiff")
message("  figures_reference_mapping/PROJECTION_colored_background_malignancy.pdf/.svg/.tiff")
message("============================================================")
