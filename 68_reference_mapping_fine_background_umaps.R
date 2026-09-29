# =============================================================================
# UMAPs on the atlas -- fine-label background, one panel per group
# =============================================================================
# The background of scripts 62/63/64 was coloured with atlas_classification,
# which merges Plasma (3577 cells) and pDC (674) into "B cells". Here the
# background uses Immune_Classification (fine) for immune cells and
# atlas_classification for the rest, so B cells, Plasma, pDC and cDC appear
# as separate regions.
#
# Positions of your cells (ref.umap) do NOT change: they depend on the mapping,
# not on the label column. Nothing from the mapping is recomputed.
#
# FIGURES (each one as .pdf / .svg / .tiff):
#   1) PROJECTION_fineBG_tumor_4groups
#        tumor, one panel per niche x status, Malignant and Normal together in the same panel
#   2) PROJECTION_fineBG_immune_4groups
#        immune, one panel per niche x status
#   3) PROJECTION_fineBG_immune_consensus_celltype_4groups
#        immune coloured by consensus_celltype (Masopust), one panel per niche x status
#   4) PROJECTION_fineBG_tumor_plus_immune_4groups
#        tumor + immune together in the same panel, one panel per niche x status
#
# Replaces scripts 62, 63 and 64 (part C). Script 61 is unchanged (grey background).
#
# Requires the mapped .rds files from script 60 and the light atlas files
# (created automatically from the full atlas if missing).

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggnewscale)
library(patchwork)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

# TRUE = the atlas background (231,000 points per panel) is stored as an image
# inside the PDF/SVG. A fully vector figure holds ~0.9 million background points
# (4 panels x 231,000) and is very heavy in Illustrator; own cells, axes and text
# stay vector.
# Needs the ggrastr package; if it is not installed the background is drawn as
# vectors and a message says so.
RASTERISE_BACKGROUND <- TRUE

dir.create("figures_reference_mapping", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 12, height = 10, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# STEP 1: light atlas (metadata + UMAP)
# =============================================================================
atlas_meta_path <- "reference_atlas/atlas_metadata_light.rds"
atlas_umap_path <- "reference_atlas/atlas_umap_light.rds"

if (!file.exists(atlas_meta_path) || !file.exists(atlas_umap_path)) {
  message("Light atlas files not found -- creating them now from the full atlas ",
          "(slow, ONLY this once)...")
  atlas_full <- readRDS("reference_atlas/atlas_with_umap_model.rds")
  saveRDS(atlas_full@meta.data, atlas_meta_path)
  saveRDS(as.data.frame(Embeddings(atlas_full, "umap")), atlas_umap_path)
  rm(atlas_full); gc()
}
atlas_meta <- readRDS(atlas_meta_path)
atlas_umap <- readRDS(atlas_umap_path)
atlas_umap <- as.data.frame(atlas_umap[rownames(atlas_meta), 1:2])
colnames(atlas_umap) <- c("UMAP_1", "UMAP_2")

# =============================================================================
# STEP 2: background label. EDITABLE: groups the 17 fine labels into the
# categories that are drawn. Naive and Proliferating are grouped with T/NK but
# are ambiguous (e.g. 393 "Naive" cells sit inside the B cell island): give
# them their own category here if you prefer not to assume it.
# =============================================================================
fine_display_map <- c(
  "Naive" = "T/NK", "CD8T" = "T/NK", "Tcm" = "T/NK", "Treg" = "T/NK", "Tfh" = "T/NK",
  "Dysfunctional" = "T/NK", "CytotoxicT/NK" = "T/NK", "Proliferating" = "T/NK",
  "Macrophages" = "Mono/Macro", "Mac/Mono/Neut" = "Mono/Macro",
  "CD14+ Mono" = "Mono/Macro", "CD16+ Mono" = "Mono/Macro",
  "cDC" = "cDC", "pDC" = "pDC", "B cells" = "B cells", "Plasma" = "Plasma", "Mast" = "Mast"
)
# Cells without Immune_Classification fall back to the coarse label
coarse_map <- c("T cells" = "T/NK", "Immune/Myeloid" = "Mono/Macro")

immune_fine <- as.character(atlas_meta$Immune_Classification)
coarse      <- as.character(atlas_meta$atlas_classification)
display     <- unname(fine_display_map[immune_fine])                       # NA if no fine label
fallback    <- ifelse(coarse %in% names(coarse_map), unname(coarse_map[coarse]), coarse)
atlas_display <- ifelse(is.na(display), fallback, display)

message("Background categories (n atlas cells):")
print(sort(table(atlas_display), decreasing = TRUE))

display_colors <- c(
  "T/NK" = "#AAB8E8", "Mono/Macro" = "#A8D8A8", "cDC" = "#7FCFC0", "pDC" = "#D9B99B",
  "B cells" = "#FFD199", "Plasma" = "#C39BD3", "Mast" = "#EFC2DE",
  "Epithelial" = "#F2A9A0", "Fibroblasts" = "#E8EDA0", "Endothelial" = "#A9D6E5", "Muscle" = "#D3D3D3"
)
unexpected <- setdiff(unique(atlas_display), names(display_colors))
if (length(unexpected) > 0) {
  message("Labels without an assigned colour (drawn in grey): ", paste(unexpected, collapse = ", "))
  display_colors <- c(display_colors, setNames(rep("#BDBDBD", length(unexpected)), unexpected))
}

atlas_bg <- atlas_umap
atlas_bg$display <- factor(atlas_display, levels = names(display_colors))

# =============================================================================
# STEP 3: shared background components
# =============================================================================
use_raster <- RASTERISE_BACKGROUND && requireNamespace("ggrastr", quietly = TRUE)
if (RASTERISE_BACKGROUND && !use_raster) message("ggrastr is not installed -- the background will be drawn as vectors.")

bg_layer <- function() {
  layer <- geom_point(data = atlas_bg, aes(x = UMAP_1, y = UMAP_2, color = display),
                      size = 0.3, alpha = 0.6)
  if (use_raster) layer <- ggrastr::rasterise(layer, dpi = 300)
  layer
}
bg_scale <- function() scale_color_manual(values = display_colors, name = "Atlas\n(fine label)")
bg_guide <- guides(color = guide_legend(override.aes = list(size = 4, alpha = 1)))
title_theme <- theme(plot.title = element_text(size = 10, face = "bold"))

# =============================================================================
# STEP 4: own cells (ref.umap positions already computed in script 60)
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

build_full_df <- function(query_mapped, niche_label) {
  embed <- Embeddings(query_mapped, "ref.umap")
  data.frame(UMAP_1 = embed[, 1], UMAP_2 = embed[, 2],
             niche = niche_label,
             status = query_mapped$status,
             compartment = query_mapped$compartment,
             celltype_own = as.character(query_mapped$celltype_own),
             stringsAsFactors = FALSE)
}

full_df <- bind_rows(build_full_df(niche_mapped, "Niche"),
                     build_full_df(nonniche_mapped, "Nonniche")) %>%
  mutate(niche_status = paste0(niche, " - ", status))

niche_status_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_status_levels <- niche_status_levels[niche_status_levels %in% unique(full_df$niche_status)]

message("\nOwn cells per niche x status x compartment:")
print(table(full_df$niche_status, full_df$compartment))
message("\nTumor cells per niche x status x malignancy:")
print(table(full_df$niche_status[full_df$compartment == "Tumor"],
            full_df$celltype_own[full_df$compartment == "Tumor"]))

# --- panel functions -----------------------------------------------------------
malig_colors <- c("Malignant" = "#E41A1C", "Normal" = "#00CFCF")

# Malignant and Normal together in the same panel. Row order is shuffled (fixed
# seed) so neither population systematically covers the other.
plot_tumor_on_bg <- function(df, title_label) {
  set.seed(1234)
  df <- df[sample(nrow(df)), ]
  n_mal  <- sum(df$celltype_own == "Malignant")
  n_norm <- sum(df$celltype_own == "Normal")
  ggplot() +
    bg_layer() + bg_scale() + bg_guide +
    geom_point(data = df, aes(x = UMAP_1, y = UMAP_2, fill = celltype_own),
               shape = 21, color = "black", size = 1.6, stroke = 0.3) +
    scale_fill_manual(values = malig_colors, limits = names(malig_colors), drop = FALSE, name = "Tumor cells") +
    guides(fill = guide_legend(override.aes = list(size = 4))) +
    theme_classic(base_size = 10) +
    labs(title = title_label,
         subtitle = paste0("Malignant n=", n_mal, ", Normal n=", n_norm),
         x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 8))
}

plot_own_on_bg <- function(df, title_label) {
  ggplot() +
    bg_layer() + bg_scale() + bg_guide +
    geom_point(data = df, aes(x = UMAP_1, y = UMAP_2), color = "black", size = 0.9, alpha = 0.9) +
    theme_classic(base_size = 10) +
    labs(title = paste0(title_label, " (n=", nrow(df), ")"), x = "UMAP 1", y = "UMAP 2") +
    title_theme
}

# =============================================================================
# FIGURE 1 -- tumor: niche x status (4 panels), Malignant and Normal together
# =============================================================================
tumor_panels <- lapply(niche_status_levels, function(g)
  plot_tumor_on_bg(full_df %>% filter(niche_status == g, compartment == "Tumor"), paste0(g, " - Tumor")))
fig1 <- wrap_plots(tumor_panels, ncol = 2, guides = "collect") +
  plot_annotation(title = "Tumor cells projected onto the HNSCC atlas, by niche and metastatic status (Malignant / Normal)",
                  theme = theme(plot.title = element_text(size = 12, face = "bold")))
save_plot_multi(fig1, "figures_reference_mapping/PROJECTION_fineBG_tumor_4groups", width = 12, height = 10)

# =============================================================================
# FIGURE 2 -- immune: niche x status (4 panels)
# =============================================================================
immune_panels <- lapply(niche_status_levels, function(g)
  plot_own_on_bg(full_df %>% filter(niche_status == g, compartment == "Immune"), paste0(g, " - Immune")))
fig2 <- wrap_plots(immune_panels, ncol = 2, guides = "collect") +
  plot_annotation(title = "Immune cells projected onto the HNSCC atlas, by niche and metastatic status",
                  theme = theme(plot.title = element_text(size = 12, face = "bold")))
save_plot_multi(fig2, "figures_reference_mapping/PROJECTION_fineBG_immune_4groups", width = 12, height = 10)

# =============================================================================
# FIGURE 3 -- immune coloured by consensus_celltype (Masopust), 4 panels.
# Fixed limits and colours so every category has the same colour in every panel
# and the legend is identical across panels.
# =============================================================================
consensus_levels <- sort(unique(full_df$celltype_own[full_df$compartment == "Immune"]))
consensus_colors <- setNames(scales::hue_pal()(length(consensus_levels)), consensus_levels)

plot_masopust_on_bg <- function(df, title_label) {
  ggplot() +
    bg_layer() + bg_scale() + bg_guide +
    ggnewscale::new_scale_color() +
    geom_point(data = df, aes(x = UMAP_1, y = UMAP_2, color = celltype_own), size = 1) +
    scale_color_manual(values = consensus_colors, limits = consensus_levels, drop = FALSE,
                       name = "Consensus\ncell type") +
    theme_classic(base_size = 9) +
    labs(title = paste0(title_label, " (n=", nrow(df), ")"), x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 10, face = "bold"),
          legend.text = element_text(size = 6), legend.key.size = unit(0.3, "cm"))
}

masopust_panels <- lapply(niche_status_levels, function(g)
  plot_masopust_on_bg(full_df %>% filter(niche_status == g, compartment == "Immune"), paste0(g, " - Immune")))
fig3 <- wrap_plots(masopust_panels, ncol = 2, guides = "collect") +
  plot_annotation(title = "Immune cells by consensus cell type (Masopust) projected onto the HNSCC atlas",
                  theme = theme(plot.title = element_text(size = 12, face = "bold")))
save_plot_multi(fig3, "figures_reference_mapping/PROJECTION_fineBG_immune_consensus_celltype_4groups",
                width = 15, height = 10)

# =============================================================================
# FIGURE 4 -- tumor + immune TOGETHER in the same panel, niche x status (4 panels)
# Immune cells drawn first (dark), tumor cells on top (Malignant red, Normal cyan)
# =============================================================================
combined_colors <- c("Tumor - Malignant" = "#E41A1C", "Tumor - Normal" = "#00CFCF", "Immune" = "#262626")

full_df <- full_df %>%
  mutate(own_group = ifelse(compartment == "Tumor", paste0("Tumor - ", celltype_own), "Immune"))

plot_combined_on_bg <- function(df, title_label) {
  df_immune <- df %>% filter(own_group == "Immune")
  df_tumor  <- df %>% filter(own_group != "Immune")
  ggplot() +
    bg_layer() + bg_scale() + bg_guide +
    geom_point(data = df_immune, aes(x = UMAP_1, y = UMAP_2, fill = own_group),
               shape = 21, color = "black", size = 1.1, stroke = 0.2) +
    geom_point(data = df_tumor, aes(x = UMAP_1, y = UMAP_2, fill = own_group),
               shape = 21, color = "black", size = 1.6, stroke = 0.3) +
    scale_fill_manual(values = combined_colors, limits = names(combined_colors), drop = FALSE,
                      name = "Own cells") +
    guides(fill = guide_legend(override.aes = list(size = 4))) +
    theme_classic(base_size = 10) +
    labs(title = title_label,
         subtitle = paste0("Tumor n=", nrow(df_tumor), ", Immune n=", nrow(df_immune)),
         x = "UMAP 1", y = "UMAP 2") +
    theme(plot.title = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 8))
}

combined_panels <- lapply(niche_status_levels, function(g)
  plot_combined_on_bg(full_df %>% filter(niche_status == g), g))
fig4 <- wrap_plots(combined_panels, ncol = 2, guides = "collect") +
  plot_annotation(title = "Tumor and immune cells projected onto the HNSCC atlas, by niche and metastatic status",
                  theme = theme(plot.title = element_text(size = 12, face = "bold")))
save_plot_multi(fig4, "figures_reference_mapping/PROJECTION_fineBG_tumor_plus_immune_4groups",
                width = 12, height = 10)

message("\n============================================================")
message("DONE (figures_reference_mapping/):")
message("  PROJECTION_fineBG_tumor_4groups")
message("  PROJECTION_fineBG_immune_4groups")
message("  PROJECTION_fineBG_immune_consensus_celltype_4groups")
message("  PROJECTION_fineBG_tumor_plus_immune_4groups")
message("  (each as .pdf / .svg / .tiff)")
message("============================================================")
