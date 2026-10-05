# =============================================================================
# Marker gene expression -- CD3E/TRAC/CD3D, KRT14/KRT5, PECAM1, COL1A1/COL1A2
# =============================================================================
# 6 PARTES:
#   1) Niche-metastasis TUMOR (497 cells) -- mean expression, bar plot
#   2) Niche-metastasis TUMOR vs IMMUNE -- violin
#   3) TUMOR across the 4 niche x status groups -- violin
#   4) TUMOR + IMMUNE across the 4 niche x status groups -- violin
#   5) TUMOR cells split by fine ATLAS REGION overlap (T cells, Plasma,
#      Epithelial, Fibroblasts, Mono/Macro/cDC/pDC) -- violin
#   6) Parts 3-5 repeated splitting tumor by MALIGNANT / NORMAL
#
# Expression = log1p(RNA counts / library size * 1e4); library size uses ALL
# genes, computed per cell from the mapped objects (script 60).
#
# Fine atlas region (part 5-6): for each TUMOR cell, the 15 nearest atlas
# cells in UMAP space vote on a region, using Immune_Classification where
# available and atlas_classification otherwise (same approach as script 67,
# applied here to tumor cells instead of Bcell). Mono/Macro, cDC and pDC are
# pooled into one category as requested; cells whose region is B cells, Mast,
# Endothelial or Muscle are excluded from parts 5-6 (not asked for, and few
# cells), kept in the full export table.
#
# Style: theme_bw, violin + boxplot(white, fatten=2.5) + jitter(0.6, alpha=0.5,
# black), consistent with the rest of this project (decisions-and-conventions).

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)
library(RANN)

count <- dplyr::count; select <- dplyr::select; filter <- dplyr::filter
mutate <- dplyr::mutate; summarise <- dplyr::summarise; arrange <- dplyr::arrange

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

GENES       <- c("CD3E", "TRAC", "CD3D", "KRT14", "KRT5", "PECAM1", "COL1A2", "COL1A1")
K_NEIGHBORS <- 15

dir.create("figures_marker_expression", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 14, height = 9, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# STEP 1: per-cell normalised expression of the 8 genes, all own cells
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

get_expr_long <- function(obj, niche_label) {
  counts   <- GetAssayData(obj, assay = "RNA", layer = "counts")
  lib      <- Matrix::colSums(counts)
  genes_ok <- intersect(GENES, rownames(counts))
  mat      <- as.matrix(counts[genes_ok, , drop = FALSE])
  norm     <- log1p(t(t(mat) / lib * 1e4))

  meta <- obj@meta.data
  out  <- as.data.frame(t(norm)); out$cell <- rownames(out)
  out  <- pivot_longer(out, -cell, names_to = "gene", values_to = "expr")
  idx  <- match(out$cell, rownames(meta))
  out$niche        <- niche_label
  out$status       <- meta$status[idx]
  out$compartment  <- meta$compartment[idx]
  out$celltype_own <- as.character(meta$celltype_own[idx])
  out$malignancy   <- ifelse(out$compartment == "Tumor", out$celltype_own, NA_character_)
  out
}

expr_long <- bind_rows(get_expr_long(niche_mapped, "Niche"),
                       get_expr_long(nonniche_mapped, "Nonniche")) %>%
  mutate(niche_status = paste0(niche, " - ", status),
         gene = factor(gene, levels = GENES[GENES %in% unique(gene)]))

missing_genes <- setdiff(GENES, unique(expr_long$gene))
if (length(missing_genes) > 0) message("Genes absent from the gene panel: ", paste(missing_genes, collapse = ", "))

niche_status_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_status_levels <- niche_status_levels[niche_status_levels %in% unique(expr_long$niche_status)]

write.csv(expr_long %>% distinct(cell, niche, status, compartment, celltype_own, malignancy),
         "TABLE_marker_expression_cell_metadata.csv", row.names = FALSE)

# =============================================================================
# PART 1 -- Niche-metastasis TUMOR: mean expression, bar plot (mean +/- SEM)
# =============================================================================
d1 <- expr_long %>% filter(niche_status == "Niche - metastasis", compartment == "Tumor")
message("\nPART 1 -- Niche-metastasis tumor cells: n=", n_distinct(d1$cell))

summary1 <- d1 %>% group_by(gene) %>%
  summarise(mean_expr = mean(expr), sem = sd(expr) / sqrt(n()), n_cells = n_distinct(cell), .groups = "drop")
write.csv(summary1, "TABLE_marker_expression_part1_niche_meta_tumor_mean.csv", row.names = FALSE)
print(summary1)

p1 <- ggplot(summary1, aes(x = gene, y = mean_expr)) +
  geom_col(fill = "#F2A9A0", color = "black", width = 0.7) +
  geom_errorbar(aes(ymin = mean_expr - sem, ymax = mean_expr + sem), width = 0.2) +
  theme_bw(base_size = 14) + theme(axis.line = element_line(linewidth = 0.6)) +
  labs(title = "Niche-metastasis tumor cells -- mean marker expression",
       subtitle = paste0("n=", n_distinct(d1$cell), " cells, mean +/- SEM"),
       x = NULL, y = "Mean log-normalised expression")
save_plot_multi(p1, "figures_marker_expression/PART1_niche_meta_tumor_mean_barplot", width = 9, height = 6)

# =============================================================================
# Shared dotplot helpers (used by all of parts 2-6)
#   x axis = group, y axis = gene -- genes and groups fit in ONE panel, no
#   faceting needed, so this scales much better than violins when there are
#   many groups x many genes.
#   color = mean expression, size = % of cells expressing (> 0 counts)
# =============================================================================
dot_summary <- function(df, group_col) {
  df %>%
    mutate(row_group = .data[[group_col]]) %>%
    group_by(row_group, gene) %>%
    summarise(mean_expr = mean(expr), pct_expr = mean(expr > 0) * 100,
             n_cells = n_distinct(cell), .groups = "drop")
}

plot_dots <- function(dd, group_levels, title_text, subtitle_text = NULL, col_limits = NULL) {
  dd <- dd %>% mutate(row_group = factor(row_group, levels = group_levels))
  if (is.null(col_limits)) col_limits <- c(0, max(dd$mean_expr))
  ggplot(dd, aes(x = row_group, y = gene, size = pct_expr, color = mean_expr)) +
    geom_point() +
    scale_color_gradient(low = "grey88", high = "#B2182B", limits = col_limits,
                         name = "Mean log-norm\nexpression") +
    scale_size(range = c(0.5, 10), limits = c(0, 100), name = "% cells\nexpressing") +
    scale_y_discrete(limits = rev(levels(dd$gene))) +
    theme_bw(base_size = 13) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid.minor = element_blank()) +
    labs(title = title_text, subtitle = subtitle_text, x = NULL, y = NULL)
}

# shared colour scale across every part below, so dot colour is comparable
# figure to figure (computed once all group dataframes exist, see bottom of
# Part 6 prep)

# =============================================================================
# PART 2 -- Niche-metastasis TUMOR vs IMMUNE -- dotplot
# =============================================================================
d2 <- expr_long %>% filter(niche_status == "Niche - metastasis")
message("PART 2 -- Niche-metastasis: tumor n=", n_distinct(d2$cell[d2$compartment == "Tumor"]),
        ", immune n=", n_distinct(d2$cell[d2$compartment == "Immune"]))

dot2 <- dot_summary(d2, "compartment")
write.csv(dot2, "TABLE_marker_expression_part2_dotplot.csv", row.names = FALSE)

# =============================================================================
# PART 3 -- TUMOR across the 4 niche x status groups -- dotplot
# =============================================================================
d3 <- expr_long %>% filter(compartment == "Tumor")
message("PART 3 -- Tumor cells per niche x status:")
print(d3 %>% distinct(cell, niche_status) %>% count(niche_status))

dot3 <- dot_summary(d3, "niche_status")
write.csv(dot3, "TABLE_marker_expression_part3_dotplot.csv", row.names = FALSE)

# =============================================================================
# PART 4 -- TUMOR + IMMUNE across the 4 niche x status groups -- dotplot
# =============================================================================
d4 <- expr_long %>% mutate(group8 = paste0(niche_status, " - ", compartment))
group8_levels <- paste0(rep(niche_status_levels, each = 2), " - ", c("Tumor", "Immune"))

dot4 <- dot_summary(d4, "group8")
write.csv(dot4, "TABLE_marker_expression_part4_dotplot.csv", row.names = FALSE)

# =============================================================================
# PART 5 -- TUMOR cells by fine ATLAS REGION overlap
# =============================================================================
atlas_meta_path <- "reference_atlas/atlas_metadata_light.rds"
atlas_umap_path <- "reference_atlas/atlas_umap_light.rds"
if (!file.exists(atlas_meta_path) || !file.exists(atlas_umap_path)) {
  message("Light atlas files not found -- creating them now from the full atlas (slow, ONLY this once)...")
  atlas_full <- readRDS("reference_atlas/atlas_with_umap_model.rds")
  saveRDS(atlas_full@meta.data, atlas_meta_path)
  saveRDS(as.data.frame(Embeddings(atlas_full, "umap")), atlas_umap_path)
  rm(atlas_full); gc()
}
atlas_meta <- readRDS(atlas_meta_path)
atlas_umap <- readRDS(atlas_umap_path)
atlas_umap <- as.data.frame(atlas_umap[rownames(atlas_meta), 1:2]); colnames(atlas_umap) <- c("UMAP_1", "UMAP_2")

# same grouping as script 68's fine_display_map, but Mono/Macro+cDC+pDC pooled
# into one category as requested here
region_map <- c(
  "Naive" = "T cells", "CD8T" = "T cells", "Tcm" = "T cells", "Treg" = "T cells", "Tfh" = "T cells",
  "Dysfunctional" = "T cells", "CytotoxicT/NK" = "T cells", "Proliferating" = "T cells",
  "Macrophages" = "Mono/Macro/cDC/pDC", "Mac/Mono/Neut" = "Mono/Macro/cDC/pDC",
  "CD14+ Mono" = "Mono/Macro/cDC/pDC", "CD16+ Mono" = "Mono/Macro/cDC/pDC",
  "cDC" = "Mono/Macro/cDC/pDC", "pDC" = "Mono/Macro/cDC/pDC",
  "B cells" = "B cells", "Plasma" = "Plasma", "Mast" = "Mast"
)
coarse_map <- c("T cells" = "T cells", "Immune/Myeloid" = "Mono/Macro/cDC/pDC")
immune_fine <- as.character(atlas_meta$Immune_Classification)
coarse      <- as.character(atlas_meta$atlas_classification)
disp        <- unname(region_map[immune_fine])
fallback    <- ifelse(coarse %in% names(coarse_map), unname(coarse_map[coarse]), coarse)
atlas_region <- ifelse(is.na(disp), fallback, disp)

knn_region <- function(query_mapped, niche_label) {
  meta  <- query_mapped@meta.data
  keep  <- which(meta$compartment == "Tumor")
  embed <- Embeddings(query_mapped, "ref.umap")[keep, 1:2, drop = FALSE]
  nn    <- RANN::nn2(data = as.matrix(atlas_umap), query = embed, k = K_NEIGHBORS)
  lab_mat <- matrix(atlas_region[nn$nn.idx], nrow = nrow(nn$nn.idx))
  region  <- apply(lab_mat, 1, function(v) names(which.max(table(v))))
  purity  <- apply(lab_mat, 1, function(v) max(table(v)) / length(v))
  data.frame(cell = rownames(embed), niche = niche_label, atlas_region = region, purity = purity,
             stringsAsFactors = FALSE)
}

tumor_region <- bind_rows(knn_region(niche_mapped, "Niche"), knn_region(nonniche_mapped, "Nonniche"))
write.csv(tumor_region, "TABLE_marker_expression_tumor_atlas_region_knn.csv", row.names = FALSE)

message("\nTumor cells by fine atlas region (all, before filtering to the 5 requested categories):")
print(sort(table(tumor_region$atlas_region), decreasing = TRUE))

REGIONS_TO_SHOW <- c("T cells", "Plasma", "Epithelial", "Fibroblasts", "Mono/Macro/cDC/pDC")
d5_meta <- tumor_region %>% filter(atlas_region %in% REGIONS_TO_SHOW)
message("\nTumor cells in the 5 requested regions (used in parts 5-6):")
print(table(d5_meta$atlas_region, d5_meta$niche))

d5 <- expr_long %>% filter(compartment == "Tumor") %>%
  inner_join(d5_meta %>% select(cell, atlas_region), by = "cell")

dot5 <- dot_summary(d5, "atlas_region")
write.csv(dot5, "TABLE_marker_expression_part5_dotplot.csv", row.names = FALSE)

# =============================================================================
# PART 6 -- parts 3, 4 and 5 again, splitting tumor by MALIGNANT / NORMAL
# =============================================================================
# 6a: tumor, 8 groups (niche x status x malignancy)
d6a <- d3 %>% mutate(group_malig = paste0(niche_status, " - ", malignancy))
group8_malig_levels <- paste0(rep(niche_status_levels, each = 2), " - ", c("Malignant", "Normal"))
dot6a <- dot_summary(d6a, "group_malig")
write.csv(dot6a, "TABLE_marker_expression_part6a_dotplot.csv", row.names = FALSE)

# 6b: tumor (split Malignant/Normal) + immune, per niche x status -- one combined
# column per niche_status x group, e.g. "Niche - metastasis: Tumor - Malignant"
d6b <- expr_long %>%
  mutate(group_label = ifelse(compartment == "Tumor", paste0("Tumor - ", malignancy), "Immune"),
         group12 = paste0(niche_status, ": ", group_label))
group_label_levels <- c("Tumor - Malignant", "Tumor - Normal", "Immune")
group12_levels <- paste0(rep(niche_status_levels, each = 3), ": ", rep(group_label_levels, 4))
dot6b <- dot_summary(d6b, "group12")
write.csv(dot6b, "TABLE_marker_expression_part6b_dotplot.csv", row.names = FALSE)

# 6c: tumor by fine atlas region, split Malignant/Normal
d6c <- d5 %>% mutate(group_region_malig = paste0(atlas_region, " - ", malignancy))
region_malig_levels <- paste0(rep(REGIONS_TO_SHOW, each = 2), " - ", c("Malignant", "Normal"))
dot6c <- dot_summary(d6c, "group_region_malig")
write.csv(dot6c, "TABLE_marker_expression_part6c_dotplot.csv", row.names = FALSE)

# =============================================================================
# shared colour scale (0 to the max mean expression seen across ALL dotplots)
# so dot colour means the same thing in every figure
# =============================================================================
shared_max <- max(dot2$mean_expr, dot3$mean_expr, dot4$mean_expr, dot5$mean_expr,
                  dot6a$mean_expr, dot6b$mean_expr, dot6c$mean_expr)
col_limits <- c(0, shared_max)

p2  <- plot_dots(dot2,  c("Tumor", "Immune"),
                "Niche-metastasis: tumor vs immune marker expression", col_limits = col_limits)
p3  <- plot_dots(dot3,  niche_status_levels,
                "Tumor cells -- marker expression across niche x metastatic status", col_limits = col_limits)
p4  <- plot_dots(dot4,  group8_levels,
                "Tumor and immune cells -- marker expression across niche x metastatic status", col_limits = col_limits)
p5  <- plot_dots(dot5,  REGIONS_TO_SHOW,
                "Tumor cells -- marker expression by fine atlas-region overlap",
                subtitle_text = paste0("Region assigned by majority vote of the ", K_NEIGHBORS, " nearest atlas cells in UMAP space"),
                col_limits = col_limits)
p6a <- plot_dots(dot6a, group8_malig_levels,
                "Tumor cells -- marker expression, niche x status x malignancy", col_limits = col_limits)
p6b <- plot_dots(dot6b, group12_levels,
                "Tumor (Malignant/Normal) and immune cells, by niche x metastatic status", col_limits = col_limits) +
  theme(axis.text.x = element_text(size = 7))
p6c <- plot_dots(dot6c, region_malig_levels,
                "Tumor cells by fine atlas-region overlap, split by malignancy", col_limits = col_limits)

save_plot_multi(p2,  "figures_marker_expression/PART2_niche_meta_tumor_vs_immune_dotplot",      width = 6,  height = 5)
save_plot_multi(p3,  "figures_marker_expression/PART3_tumor_4groups_dotplot",                   width = 8,  height = 5)
save_plot_multi(p4,  "figures_marker_expression/PART4_tumor_immune_8groups_dotplot",            width = 11, height = 5)
save_plot_multi(p5,  "figures_marker_expression/PART5_tumor_atlas_region_dotplot",               width = 9,  height = 5.5)
save_plot_multi(p6a, "figures_marker_expression/PART6a_tumor_8groups_malignancy_dotplot",        width = 11, height = 5)
save_plot_multi(p6b, "figures_marker_expression/PART6b_tumor_malignancy_immune_dotplot",         width = 16, height = 5.5)
save_plot_multi(p6c, "figures_marker_expression/PART6c_tumor_atlas_region_malignancy_dotplot",   width = 11, height = 5)

message("\n============================================================")
message("DONE (figures_marker_expression/ and CSV tables in the working directory):")
message("  PART1_niche_meta_tumor_mean_barplot")
message("  PART2_niche_meta_tumor_vs_immune_dotplot")
message("  PART3_tumor_4groups_dotplot")
message("  PART4_tumor_immune_8groups_dotplot")
message("  PART5_tumor_atlas_region_dotplot")
message("  PART6a_tumor_8groups_malignancy_dotplot")
message("  PART6b_tumor_malignancy_immune_dotplot")
message("  PART6c_tumor_atlas_region_malignancy_dotplot")
message("  All dotplots share the same colour scale (0 to ", round(shared_max, 2), ") so they are comparable figure to figure.")
message("============================================================")
