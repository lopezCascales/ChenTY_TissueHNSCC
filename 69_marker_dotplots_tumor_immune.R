# =============================================================================
# Marker dotplots -- tumor (Malignant / Normal) and immune cells
# =============================================================================
# Same B / plasma / pDC / cDC marker panel as script 67, applied to ALL own cells:
#   Figure 1: Tumor - Malignant, Tumor - Normal and every immune consensus_celltype
#             (immune rows ordered by mean expression of the plasma markers)
#   Figure 2: the 8 tumor groups (niche x status x malignancy) next to immune Bcell
#             (own label) as a reference row
#
# Purpose: check whether B / plasma / dendritic signal is present in tumor cells
# (JCHAIN and IGHA2 were among the top genes of Niche-metastasis Malignant vs
# Normal, script 29) and how it compares with the immune Bcell category.
# Reference genes (EPCAM, KRT5, KRT19, PTPRC) show that tumor rows look epithelial
# and immune rows look immune.
#
# Expression = log1p(counts / library size * 1e4), computed from the RNA counts of
# the mapped objects (script 60). Library size uses ALL genes.
#
# Caveat: this dotplot cannot tell ambient RNA, doublets and true plasma-like cells
# apart. Low % expressing at low level in tumor rows fits ambient RNA; a subset with
# high levels would need a per-cell look.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_reference_mapping", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 13, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

MIN_CELLS_GROUP <- 5   # groups with fewer cells are not shown

B_MARKERS       <- c("MS4A1", "CD79A", "CD19", "CD37")
PLASMA_MARKERS  <- c("JCHAIN", "MZB1", "SDC1", "XBP1", "PRDM1", "IGKC", "IGHA1", "IGHG1")
PDC_MARKERS     <- c("LILRA4", "IL3RA", "CLEC4C", "TCF4")
CDC_MARKERS     <- c("CD1C", "FCER1A", "CLEC10A", "CLEC9A")
REF_MARKERS     <- c("EPCAM", "KRT5", "KRT19", "PTPRC")
marker_genes    <- c(B_MARKERS, PLASMA_MARKERS, PDC_MARKERS, CDC_MARKERS, REF_MARKERS)

# =============================================================================
# STEP 1: per-cell normalised expression of the marker genes, all own cells
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

get_marker_long <- function(obj, niche_label) {
  counts   <- GetAssayData(obj, assay = "RNA", layer = "counts")
  lib      <- Matrix::colSums(counts)
  genes_ok <- intersect(marker_genes, rownames(counts))
  mat      <- as.matrix(counts[genes_ok, , drop = FALSE])
  norm     <- log1p(t(t(mat) / lib * 1e4))

  meta <- obj@meta.data
  out  <- as.data.frame(t(norm))
  out$cell <- rownames(out)
  out <- pivot_longer(out, -cell, names_to = "gene", values_to = "expr")
  idx <- match(out$cell, rownames(meta))
  out$niche        <- niche_label
  out$status       <- meta$status[idx]
  out$compartment  <- meta$compartment[idx]
  out$celltype_own <- as.character(meta$celltype_own[idx])
  out
}

expr_long <- bind_rows(get_marker_long(niche_mapped, "Niche"),
                       get_marker_long(nonniche_mapped, "Nonniche")) %>%
  mutate(group = ifelse(compartment == "Tumor",
                        paste0("Tumor - ", celltype_own),
                        paste0("Immune - ", celltype_own)))

missing_genes <- setdiff(marker_genes, unique(expr_long$gene))
if (length(missing_genes) > 0) message("Markers absent from the gene panel: ", paste(missing_genes, collapse = ", "))

message("Cells per group:")
print(sort(table(expr_long$group[!duplicated(expr_long$cell)]), decreasing = TRUE))

# =============================================================================
# STEP 2: dot summaries (mean expression and % of cells expressing)
# =============================================================================
dot_summary <- function(df, group_col) {
  df %>%
    mutate(row_group = .data[[group_col]]) %>%
    group_by(row_group) %>% mutate(n_cells = n_distinct(cell)) %>% ungroup() %>%
    filter(n_cells >= MIN_CELLS_GROUP) %>%
    group_by(row_group, n_cells, gene) %>%
    summarise(mean_expr = mean(expr), pct_expr = mean(expr > 0) * 100, .groups = "drop") %>%
    mutate(marker_type = factor(case_when(gene %in% B_MARKERS      ~ "B cell",
                                          gene %in% PLASMA_MARKERS ~ "Plasma cell",
                                          gene %in% PDC_MARKERS    ~ "pDC",
                                          gene %in% CDC_MARKERS    ~ "cDC",
                                          TRUE                     ~ "Reference"),
                                levels = c("B cell", "Plasma cell", "pDC", "cDC", "Reference")),
           gene = factor(gene, levels = marker_genes[marker_genes %in% unique(gene)]))
}

# Figure 1: tumor Malignant / Normal + every immune consensus_celltype
dot1 <- dot_summary(expr_long, "group")
plasma_score <- dot1 %>%
  filter(gene %in% PLASMA_MARKERS) %>%
  group_by(row_group) %>% summarise(score = mean(mean_expr), .groups = "drop")
tumor_rows   <- c("Tumor - Malignant", "Tumor - Normal")
immune_rows  <- plasma_score %>% filter(!row_group %in% tumor_rows) %>% arrange(desc(score)) %>% pull(row_group)
row_levels1  <- c(tumor_rows, immune_rows)

# Figure 2: 8 tumor groups + immune Bcell (own label) as reference
niche_status_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
expr_fig2 <- expr_long %>%
  filter(compartment == "Tumor" | (compartment == "Immune" & celltype_own == "Bcell")) %>%
  mutate(group8 = ifelse(compartment == "Tumor",
                         paste0(niche, " - ", status, " - ", celltype_own),
                         "Immune - Bcell (own label)"))
dot2 <- dot_summary(expr_fig2, "group8")
row_levels2 <- c(paste0(rep(niche_status_levels, each = 2), " - ", c("Malignant", "Normal")),
                 "Immune - Bcell (own label)")

write.csv(dot1, "TABLE_marker_dotplot_tumor_immune_all_groups.csv", row.names = FALSE)
write.csv(dot2, "TABLE_marker_dotplot_tumor_8groups_vs_Bcell.csv", row.names = FALSE)

# common colour scale so both figures can be compared
col_limits <- c(0, max(dot1$mean_expr, dot2$mean_expr))

# =============================================================================
# STEP 3: plots
# =============================================================================
plot_dots <- function(dd, row_levels, title_text) {
  dd <- dd %>% mutate(row_label = paste0(row_group, " (n=", n_cells, ")"))
  lab_map <- dd %>% distinct(row_group, row_label)
  keep    <- row_levels[row_levels %in% lab_map$row_group]
  lev     <- lab_map$row_label[match(keep, lab_map$row_group)]
  dd$row_label <- factor(dd$row_label, levels = rev(lev))   # first row at the top

  ggplot(dd, aes(x = gene, y = row_label, size = pct_expr, color = mean_expr)) +
    geom_point() +
    facet_grid(. ~ marker_type, scales = "free_x", space = "free_x") +
    scale_color_gradient(low = "grey85", high = "#B2182B", limits = col_limits,
                         name = "Mean\nlog-norm\nexpression") +
    scale_size(range = c(0.3, 7), limits = c(0, 100), name = "% cells\nexpressing") +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
    labs(title = title_text, x = NULL, y = NULL)
}

p1 <- plot_dots(dot1, row_levels1,
                "Marker expression in tumor (Malignant / Normal) and immune cells (consensus cell type)")
save_plot_multi(p1, "figures_reference_mapping/DOTPLOT_markers_tumor_immune",
                width = 14, height = max(5, 0.28 * length(row_levels1) + 2))

p2 <- plot_dots(dot2, row_levels2,
                "Marker expression in the 8 tumor groups, with immune Bcell (own label) as reference")
save_plot_multi(p2, "figures_reference_mapping/DOTPLOT_markers_tumor_8groups_vs_Bcell",
                width = 14, height = 5.5)

message("\n============================================================")
message("DONE:")
message("  figures_reference_mapping/DOTPLOT_markers_tumor_immune.*")
message("  figures_reference_mapping/DOTPLOT_markers_tumor_8groups_vs_Bcell.*")
message("  TABLE_marker_dotplot_tumor_immune_all_groups.csv")
message("  TABLE_marker_dotplot_tumor_8groups_vs_Bcell.csv")
message("============================================================")
