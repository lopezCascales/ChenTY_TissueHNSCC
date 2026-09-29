# =============================================================================
# TUMOR CELLTYPING -- niche/nonniche x metastasis/nonmetastasis (4 grupos)
# =============================================================================
# Version analoga a 06_tumor_celltyping_general_and_status_comparison.R y
# 08_tumor_grouped_heatmap_4groups_by_method.R, pero sustituyendo el eje
# malignant/normal por niche/nonniche (columna "sample" en los metadatos,
# valores "Niche" / "Nonniche").
#
# Reutiliza Tumor_6samples_multiAnnotated.rds (que ya tiene singleR_hpca_new,
# singleR_blueprint_new, singleRlabels_main, scMalignantFinder_prediction
# calculados) -- NO se recalcula SingleR aqui, solo se anade el nuevo
# agrupamiento y las tablas/figuras de composicion.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)

# AJUSTA a tu ruta real (unidad de red, no ~/LABMEMBERS/TSAIYING/TUMOR)
setwd(".")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"   # "Niche" / "Nonniche"
STATUS_COL    <- "status"   # "metastasis" / "nonmetastasis"
CELLTYPE_COL  <- "singleRlabels_main"

print(table(tumor@meta.data[[NICHE_COL]], tumor@meta.data[[STATUS_COL]]))

tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data[[NICHE_COL]]), " - ",
                                       as.character(tumor@meta.data[[STATUS_COL]]))

niche_group_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_group_levels <- niche_group_levels[niche_group_levels %in% unique(tumor@meta.data$niche_group)]
tumor@meta.data$niche_group <- factor(tumor@meta.data$niche_group, levels = niche_group_levels)

niche_group_colors <- setNames(c("#E41A1C", "#FB9A99", "#377EB8", "#A6CEE3")[seq_along(niche_group_levels)],
                                niche_group_levels)

dir.create("figures_tumor_niche", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 8, height = 7, dpi = 300) {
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
# 1. COMPOSICION REAL por metodo, en los 4 grupos niche/nonniche x status
#    (cada grupo suma 100%, mismo criterio que los scripts 12/13)
# =============================================================================
methods_cols <- c("singleRlabels_main", "singleR_hpca_new", "singleR_blueprint_new")
methods_cols <- methods_cols[methods_cols %in% colnames(tumor@meta.data)]

group_order <- c("Total (todas las celulas)", niche_group_levels)

all_comp <- lapply(methods_cols, function(cc) {
  total_tab <- tumor@meta.data %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(.label_tmp) %>%
    mutate(pct = n / sum(n) * 100, group = "Total (todas las celulas)") %>%
    rename(label = .label_tmp)

  by_group_tab <- tumor@meta.data %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(niche_group, .label_tmp) %>%
    group_by(niche_group) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup() %>%
    rename(label = .label_tmp, group = niche_group)

  bind_rows(total_tab %>% dplyr::select(label, group, n, pct),
            by_group_tab %>% dplyr::select(label, group, n, pct)) %>%
    mutate(method = cc)
})
all_comp <- bind_rows(all_comp)

check <- all_comp %>% group_by(method, group) %>% summarise(total = sum(pct), .groups = "drop")
stopifnot(all(abs(check$total - 100) < 1e-6))
message("Verificado: todas las combinaciones metodo x grupo suman 100%.")

write.csv(all_comp, "TABLE_tumor_niche_composition_real.csv", row.names = FALSE)

for (cc in methods_cols) {
  df <- all_comp %>% filter(method == cc) %>% mutate(group = factor(group, levels = group_order))

  p_bar <- ggplot(df, aes(x = group, y = pct, fill = label)) +
    geom_col(position = "stack", width = 0.6, color = "white", linewidth = 0.2) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1),
          legend.position = "right", legend.text = element_text(size = 7)) +
    labs(title = paste0(cc, " -- composicion real, niche/nonniche x metastasis"),
         x = NULL, y = "% of cells", fill = "Cell type")
  save_ggplot_multi(p_bar, sprintf("figures_tumor_niche/BARPLOT_100pct_%s", cc), width = 9, height = 6)

  mat <- df %>% dplyr::select(label, group, pct) %>%
    pivot_wider(names_from = group, values_from = pct, values_fill = 0) %>%
    column_to_rownames("label") %>% as.matrix()
  col_order <- group_order[group_order %in% colnames(mat)]
  mat <- mat[, col_order, drop = FALSE]
  mat <- mat[order(-mat[, "Total (todas las celulas)"]), , drop = FALSE]

  # numero de celulas por grupo para el titulo de columna
  group_n <- c("Total (todas las celulas)" = ncol(tumor),
               table(tumor@meta.data$niche_group)[niche_group_levels])
  col_titles <- paste0(colnames(mat), "\n(n=", group_n[colnames(mat)], ")")

  draw_ht <- function() {
    draw(Heatmap(
      mat, name = "% real",
      col = colorRamp2(c(0, max(mat) / 2, max(mat)), c("white", "#FEE08B", "#E41A1C")),
      cluster_columns = FALSE, cluster_rows = FALSE,
      row_names_gp = gpar(fontsize = 8),
      column_labels = col_titles,
      column_names_gp = gpar(fontsize = 8, fontface = "bold"),
      column_names_rot = 20,
      column_title = paste0(cc, " -- composicion real (%)"),
      column_title_gp = gpar(fontsize = 11, fontface = "bold"),
      cell_fun = function(j, i, x, y, width, height, fill) {
        v <- mat[i, j]
        if (v > 0) grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 7))
      },
      rect_gp = gpar(col = "white", lwd = 0.5)
    ))
  }
  save_heatmap_multi(draw_ht, sprintf("figures_tumor_niche/HEATMAP_real_%s", cc),
                      width = 8, height = max(5, 0.22 * nrow(mat) + 2))
}

# =============================================================================
# 2. Tabla por celula (barcode <-> niche_group), igual que en el script 06
# =============================================================================
cells_by_group <- tumor@meta.data %>%
  dplyr::select(all_of(c(methods_cols, NICHE_COL, STATUS_COL))) %>%
  tibble::rownames_to_column("cell_barcode") %>%
  mutate(niche_group = paste0(as.character(.data[[NICHE_COL]]), " - ", as.character(.data[[STATUS_COL]])))
write.csv(cells_by_group, "TABLE_tumor_niche_cells_by_group.csv", row.names = FALSE)

saveRDS(tumor, "Tumor_6samples_withNicheGroup.rds")

message("\n============================================================")
message("LISTO:")
message("  TABLE_tumor_niche_composition_real.csv")
message("  TABLE_tumor_niche_cells_by_group.csv")
message("  Tumor_6samples_withNicheGroup.rds")
message("  figures_tumor_niche/BARPLOT_100pct_*.pdf/.svg/.tiff")
message("  figures_tumor_niche/HEATMAP_real_*.pdf/.svg/.tiff")
message("============================================================")
