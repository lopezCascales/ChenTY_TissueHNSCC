
# Author script: Maria Teresa Lopez Cascales, Chien lab 2026
# =============================================================================
# Tumor cells -- CD3/CD4/CD8 contamination check
# =============================================================================
# From the raw RNA counts of cells already annotated as Tumor, classify each
# cell by presence (count > 0) of CD3 (CD3D/CD3E, either), CD4 (CD4) and CD8
# (CD8A/CD8B, either), into 3 main buckets:
#   "T cell-like (CD3+)"                any CD3+ cell -- conventional T-cell
#                                        identity requires CD3; subtype
#                                        (CD4 T / CD8 T / DNT / DPT) kept in
#                                        biological_label, see below
#   "Non-conventional (CD3-, marker+)"  CD3- but CD4+ and/or CD8+ -- NOT a
#                                        conventional T cell (CD3 is
#                                        required); low-level CD4 on
#                                        monocytes/myeloid cells, or CD8 on
#                                        NK/some myeloid subsets, ambient RNA
#                                        or doublets are all possible causes
#                                        -- kept separate, never folded into
#                                        either "T cell-like" or "Tumor cell"
#   "Tumor cell"                        CD3-CD4-CD8- (triple-negative)
#
# Within "T cell-like (CD3+)", biological_label gives the standard subtype:
#   CD3+CD4+CD8-  -> CD4 T cell
#   CD3+CD4-CD8+  -> CD8 T cell
#   CD3+CD4-CD8-  -> Double-negative T cell (DNT) -- a genuine peripheral
#                     population (~1-5%% of T cells), not contamination
#   CD3+CD4+CD8+  -> Double-positive T cell (DPT) -- atypical in periphery
#
# "Raw data": RNA counts from the mapped objects (query_niche_mapped.rds /
# query_nonniche_mapped.rds, script 60), which are the same per-cell counts as
# Tumor_6samples_multiAnnotated.rds, just merged with immune and split by
# niche -- no filtering or transformation applied here beyond count > 0.
#
# Detection threshold: count > 0 (any read), not a normalised-expression
# cutoff. For a binary "present/absent" classification, raw counts are the
# right choice: log/CPM normalisation is monotonic and does not change which
# cells have zero vs non-zero counts, so using raw counts is equivalent and
# more transparent.
#
# OUTPUTS
#   TABLE_CD3CD4CD8_per_cell.csv                one row per tumor cell
#   TABLE_CD3CD4CD8_counts_4groups.csv           niche x status
#   TABLE_CD3CD4CD8_counts_8groups.csv           niche x status x malignancy
#   TABLE_CD3CD4CD8_detail_4groups.csv           full biological_label breakdown
#   TABLE_CD3CD4CD8_Tcell_subtypes_4groups.csv   CD4 T / CD8 T / DNT / DPT, among CD3+ only
#   TABLE_CD3CD4CD8_vs_atlas_region.csv          cross-check against script 72's
#                                                 atlas-region assignment, if available
#   figures_marker_expression/BARPLOT_CD3CD4CD8_classification_4groups.*
#   figures_marker_expression/BARPLOT_CD3CD4CD8_classification_8groups.*
#   figures_marker_expression/BARPLOT_Tcell_subtypes_among_CD3pos_4groups.*
#   figures_marker_expression/DOTPLOT_CD3_CD4_CD8_genes_by_group.*

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)
library(patchwork)

count <- dplyr::count; select <- dplyr::select; filter <- dplyr::filter
mutate <- dplyr::mutate; summarise <- dplyr::summarise; arrange <- dplyr::arrange

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CD3_GENES <- c("CD3D", "CD3E")
CD4_GENES <- c("CD4")
CD8_GENES <- c("CD8A", "CD8B")

dir.create("figures_marker_expression", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 10, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# STEP 1: raw CD3/CD4/CD8 detection, tumor cells only -- full 8-way scheme
# =============================================================================
# CD3 is required for conventional T-cell identity. A cell negative for CD3 but
# positive for CD4 and/or CD8 is NOT a conventional T cell (CD4/CD8 alone can
# appear at low level in monocytes/myeloid cells, or reflect ambient RNA/
# doublets) and is flagged separately as "non-conventional", not folded into
# either "T cell-like" or "Tumor cell".
#   CD3+ CD4+ CD8-  -> CD4 T cell
#   CD3+ CD4- CD8+  -> CD8 T cell
#   CD3+ CD4- CD8-  -> Double-negative T cell (DNT) -- real peripheral
#                       population, ~1-5%% of T cells
#   CD3+ CD4+ CD8+  -> Double-positive T cell (DPT) -- atypical in periphery
#   CD3- CD4+ CD8-  -> CD4+ non-T (non-conventional)
#   CD3- CD4- CD8+  -> CD8+ non-T (non-conventional)
#   CD3- CD4+ CD8+  -> CD4+CD8+ non-T (non-conventional)
#   CD3- CD4- CD8-  -> Tumor cell (triple-negative)
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

classify_tumor <- function(obj, niche_label) {
  meta  <- obj@meta.data
  cells <- rownames(meta)[meta$compartment == "Tumor"]
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")

  genes_cd3 <- intersect(CD3_GENES, rownames(counts))
  genes_cd4 <- intersect(CD4_GENES, rownames(counts))
  genes_cd8 <- intersect(CD8_GENES, rownames(counts))
  if (length(genes_cd3) == 0) stop("None of ", paste(CD3_GENES, collapse = "/"), " found in the gene panel.")
  if (length(genes_cd4) == 0) stop("None of ", paste(CD4_GENES, collapse = "/"), " found in the gene panel.")
  if (length(genes_cd8) == 0) stop("None of ", paste(CD8_GENES, collapse = "/"), " found in the gene panel.")

  cd3_pos <- colSums(as.matrix(counts[genes_cd3, cells, drop = FALSE]) > 0) > 0
  cd4_pos <- as.matrix(counts[genes_cd4, cells, drop = FALSE])[1, ] > 0
  cd8_pos <- colSums(as.matrix(counts[genes_cd8, cells, drop = FALSE]) > 0) > 0

  triple_detail <- case_when(
    cd3_pos  & cd4_pos  & !cd8_pos ~ "CD3+CD4+CD8-",
    cd3_pos  & !cd4_pos & cd8_pos  ~ "CD3+CD4-CD8+",
    cd3_pos  & !cd4_pos & !cd8_pos ~ "CD3+CD4-CD8-",
    cd3_pos  & cd4_pos  & cd8_pos  ~ "CD3+CD4+CD8+",
    !cd3_pos & cd4_pos  & !cd8_pos ~ "CD3-CD4+CD8-",
    !cd3_pos & !cd4_pos & cd8_pos  ~ "CD3-CD4-CD8+",
    !cd3_pos & cd4_pos  & cd8_pos  ~ "CD3-CD4+CD8+",
    TRUE                           ~ "CD3-CD4-CD8-"
  )

  biological_label <- case_when(
    triple_detail == "CD3+CD4+CD8-" ~ "CD4 T cell",
    triple_detail == "CD3+CD4-CD8+" ~ "CD8 T cell",
    triple_detail == "CD3+CD4-CD8-" ~ "Double-negative T cell (DNT)",
    triple_detail == "CD3+CD4+CD8+" ~ "Double-positive T cell (DPT, atypical)",
    triple_detail == "CD3-CD4+CD8-" ~ "CD4+ non-T (non-conventional)",
    triple_detail == "CD3-CD4-CD8+" ~ "CD8+ non-T (non-conventional)",
    triple_detail == "CD3-CD4+CD8+" ~ "CD4+CD8+ non-T (non-conventional)",
    TRUE                            ~ "Tumor cell"
  )

  classification <- case_when(
    cd3_pos                      ~ "T cell-like (CD3+)",
    !cd3_pos & (cd4_pos | cd8_pos) ~ "Non-conventional (CD3-, marker+)",
    TRUE                          ~ "Tumor cell"
  )

  data.frame(
    cell = cells, niche = niche_label,
    status = meta[cells, "status"], malignancy = meta[cells, "celltype_own"],
    CD3_positive = cd3_pos, CD4_positive = cd4_pos, CD8_positive = cd8_pos,
    detail = triple_detail, biological_label = biological_label, classification = classification,
    stringsAsFactors = FALSE
  )
}

cls <- bind_rows(classify_tumor(niche_mapped, "Niche"), classify_tumor(nonniche_mapped, "Nonniche")) %>%
  mutate(niche_status      = paste0(niche, " - ", status),
         niche_status_malig = paste0(niche, " - ", status, " - ", malignancy))

write.csv(cls, "TABLE_CD3CD4CD8_per_cell.csv", row.names = FALSE)

niche_status_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_status_levels <- niche_status_levels[niche_status_levels %in% unique(cls$niche_status)]
group8_levels <- paste0(rep(niche_status_levels, each = 2), " - ", c("Malignant", "Normal"))
group8_levels <- group8_levels[group8_levels %in% unique(cls$niche_status_malig)]

# =============================================================================
# STEP 2: counts per group (4 and 8 groups), main classification (3 categories)
# =============================================================================
class_levels <- c("Tumor cell", "Non-conventional (CD3-, marker+)", "T cell-like (CD3+)")

counts4 <- cls %>%
  count(niche_status, classification) %>%
  pivot_wider(names_from = classification, values_from = n, values_fill = 0) %>%
  mutate(total = rowSums(across(any_of(class_levels))),
         pct_Tcell_like = round(100 * `T cell-like (CD3+)` / total, 1)) %>%
  arrange(factor(niche_status, levels = niche_status_levels))
write.csv(counts4, "TABLE_CD3CD4CD8_counts_4groups.csv", row.names = FALSE)

counts8 <- cls %>%
  count(niche_status_malig, classification) %>%
  pivot_wider(names_from = classification, values_from = n, values_fill = 0) %>%
  mutate(total = rowSums(across(any_of(class_levels))),
         pct_Tcell_like = round(100 * `T cell-like (CD3+)` / total, 1)) %>%
  arrange(factor(niche_status_malig, levels = group8_levels))
write.csv(counts8, "TABLE_CD3CD4CD8_counts_8groups.csv", row.names = FALSE)

# full 8-way detail (biological_label), 4 groups -- includes DNT/DPT counts
detail4 <- cls %>% count(niche_status, biological_label) %>%
  pivot_wider(names_from = biological_label, values_from = n, values_fill = 0)
write.csv(detail4, "TABLE_CD3CD4CD8_detail_4groups.csv", row.names = FALSE)

message("=== Tumor-annotated cells: CD3/CD4/CD8 classification, 4 groups ===")
print(as.data.frame(counts4))
message("\n=== Same, 8 groups (niche x status x malignancy) ===")
print(as.data.frame(counts8))
message("\n=== Overall ===")
print(cls %>% count(classification) %>% mutate(pct = round(100 * n / sum(n), 1)))
message("\n=== Full biological breakdown (DNT/DPT/non-conventional detail) ===")
print(cls %>% count(biological_label) %>% arrange(desc(n)))

# =============================================================================
# STEP 3: bar plots -- counts (stacked) and % (grouped), 4 and 8 groups
# =============================================================================
class_colors <- c("Tumor cell" = "#F2A9A0",
                  "Non-conventional (CD3-, marker+)" = "#F4C27A",
                  "T cell-like (CD3+)" = "#AAB8E8")

plot_classification_bars <- function(df_long, x_levels, title_text) {
  p_n <- ggplot(df_long, aes(x = group, y = n, fill = classification)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 2.8) +
    scale_x_discrete(limits = x_levels) +
    scale_fill_manual(values = class_colors, limits = class_levels, name = NULL) +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
    labs(title = title_text, x = NULL, y = "Number of cells")

  p_pct <- ggplot(df_long, aes(x = group, y = n, fill = classification)) +
    geom_col(position = "fill", width = 0.7) +
    scale_x_discrete(limits = x_levels) +
    scale_y_continuous(labels = scales::percent) +
    scale_fill_manual(values = class_colors, limits = class_levels, name = NULL) +
    theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
    labs(title = paste0(title_text, " (%%)"), x = NULL, y = "% of tumor-annotated cells")

  p_n / p_pct
}

long4 <- cls %>% count(niche_status, classification) %>% rename(group = niche_status)
fig4 <- plot_classification_bars(long4, niche_status_levels, "Tumor cells reclassified by CD3/CD4/CD8 detection -- niche x status")
save_plot_multi(fig4, "figures_marker_expression/BARPLOT_CD3CD4CD8_classification_4groups", width = 8, height = 9)

long8 <- cls %>% count(niche_status_malig, classification) %>% rename(group = niche_status_malig)
fig8 <- plot_classification_bars(long8, group8_levels, "Tumor cells reclassified by CD3/CD4/CD8 detection -- niche x status x malignancy")
save_plot_multi(fig8, "figures_marker_expression/BARPLOT_CD3CD4CD8_classification_8groups", width = 10, height = 9)

# =============================================================================
# STEP 3b: within CD3+ cells, the T-cell subtype breakdown (CD4 T / CD8 T /
# DNT / DPT) -- this is the detail the classification above collapses
# =============================================================================
tcell_sub_levels <- c("CD4 T cell", "CD8 T cell", "Double-negative T cell (DNT)",
                      "Double-positive T cell (DPT, atypical)")
tcell_sub_colors <- c("CD4 T cell" = "#6BAED6", "CD8 T cell" = "#3182BD",
                      "Double-negative T cell (DNT)" = "#9ECAE1",
                      "Double-positive T cell (DPT, atypical)" = "#08519C")

sub4 <- cls %>% filter(classification == "T cell-like (CD3+)") %>%
  count(niche_status, biological_label)
write.csv(sub4, "TABLE_CD3CD4CD8_Tcell_subtypes_4groups.csv", row.names = FALSE)
message("\n=== T-cell subtypes among CD3+ cells, 4 groups ===")
print(sub4 %>% pivot_wider(names_from = biological_label, values_from = n, values_fill = 0))

p_sub <- ggplot(sub4, aes(x = niche_status, y = n, fill = biological_label)) +
  geom_col(position = "fill", width = 0.7) +
  scale_x_discrete(limits = niche_status_levels) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = tcell_sub_colors, limits = tcell_sub_levels, name = NULL) +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
  labs(title = "T-cell subtype breakdown among CD3+ tumor-annotated cells",
       subtitle = "Double-negative T cells (DNT) are a genuine peripheral population, not contamination",
       x = NULL, y = "% of CD3+ cells")
save_plot_multi(p_sub, "figures_marker_expression/BARPLOT_Tcell_subtypes_among_CD3pos_4groups", width = 9, height = 6)

# =============================================================================
# STEP 4: dotplot of the raw CD3/CD4/CD8 genes themselves, by group (context)
# =============================================================================
MARKER_GENES <- c(CD3_GENES, CD4_GENES, CD8_GENES)
get_marker_expr <- function(obj, niche_label) {
  meta  <- obj@meta.data
  cells <- rownames(meta)[meta$compartment == "Tumor"]
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")[, cells, drop = FALSE]
  lib    <- Matrix::colSums(GetAssayData(obj, assay = "RNA", layer = "counts")[, cells, drop = FALSE])
  genes_ok <- intersect(MARKER_GENES, rownames(counts))
  mat <- as.matrix(counts[genes_ok, , drop = FALSE])
  norm <- log1p(t(t(mat) / lib * 1e4))
  out <- as.data.frame(t(norm)); out$cell <- rownames(out)
  out <- pivot_longer(out, -cell, names_to = "gene", values_to = "expr")
  out$niche_status_malig <- cls$niche_status_malig[match(out$cell, cls$cell)]
  out
}
marker_expr <- bind_rows(get_marker_expr(niche_mapped, "Niche"), get_marker_expr(nonniche_mapped, "Nonniche"))

dot_df <- marker_expr %>%
  group_by(niche_status_malig, gene) %>%
  summarise(mean_expr = mean(expr), pct_expr = mean(expr > 0) * 100, .groups = "drop") %>%
  mutate(gene = factor(gene, levels = MARKER_GENES))

p_dot <- ggplot(dot_df, aes(x = niche_status_malig, y = gene, size = pct_expr, color = mean_expr)) +
  geom_point() +
  scale_x_discrete(limits = group8_levels) +
  scale_color_gradient(low = "grey88", high = "#B2182B", name = "Mean log-norm\nexpression") +
  scale_size(range = c(0.5, 10), limits = c(0, 100), name = "% cells\nexpressing") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
  labs(title = "CD3D/CD3E/CD4/CD8A/CD8B expression in tumor-annotated cells", x = NULL, y = NULL)
save_plot_multi(p_dot, "figures_marker_expression/DOTPLOT_CD3_CD4_CD8_genes_by_group", width = 9, height = 4.5)

# =============================================================================
# STEP 5 (if available): cross-check against the fine atlas-region assignment
# from script 72 (TABLE_marker_expression_tumor_atlas_region_knn.csv)
# =============================================================================
atlas_region_path <- "TABLE_marker_expression_tumor_atlas_region_knn.csv"
if (file.exists(atlas_region_path)) {
  region <- read.csv(atlas_region_path, stringsAsFactors = FALSE)
  cross <- cls %>% left_join(region %>% select(cell, atlas_region), by = "cell") %>%
    filter(!is.na(atlas_region)) %>%
    count(atlas_region, classification) %>%
    pivot_wider(names_from = classification, values_from = n, values_fill = 0)
  write.csv(cross, "TABLE_CD3CD4CD8_vs_atlas_region.csv", row.names = FALSE)
  message("\n=== Cross-check: CD3/CD4/CD8 classification vs fine atlas region (script 72) ===")
  print(as.data.frame(cross))
  message("If 'T cell-like (CD3+)' concentrates in the 'T cells' atlas region, the two ",
          "independent checks (marker detection and reference-mapping position) agree. ",
          "'Non-conventional (CD3-, marker+)' cells are worth checking against their atlas region too: ",
          "if they fall in 'Mono/Macro/cDC/pDC', that fits low-level CD4 on myeloid cells rather than a T-cell signal.")
} else {
  message("\n(", atlas_region_path, " not found -- run script 72 first for the atlas-region cross-check.)")
}

message("\n============================================================")
message("DONE:")
message("  TABLE_CD3CD4CD8_per_cell.csv, _counts_4groups.csv, _counts_8groups.csv,")
message("  _detail_4groups.csv, _Tcell_subtypes_4groups.csv")
message("  figures_marker_expression/BARPLOT_CD3CD4CD8_classification_4groups.*")
message("  figures_marker_expression/BARPLOT_CD3CD4CD8_classification_8groups.*")
message("  figures_marker_expression/BARPLOT_Tcell_subtypes_among_CD3pos_4groups.*")
message("  figures_marker_expression/DOTPLOT_CD3_CD4_CD8_genes_by_group.*")
message("============================================================")
