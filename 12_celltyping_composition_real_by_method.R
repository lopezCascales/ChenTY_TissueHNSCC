# =============================================================================
# COMPOSICION REAL DE CELLTYPING POR METODO (cada grupo suma 100%)
# =============================================================================
# Para cada metodo de celltyping (celltype_new_15types, Azimuth, CellTypist,
# SingleR x3, Masopust), calcula la composicion celular REAL -- es decir,
# SIN normalizar por fila como en el heatmap de la seccion G del script 03.
# Aqui cada barra/columna (Overall, metastasis, nonmetastasis) suma
# exactamente 100%, asi que puedes leer directamente "cual es el celltype
# mayoritario segun este metodo", sin distorsion.
#
# Requiere haber corrido antes 03_immune_annotation_azimuth_celltypist_singleR.R
# (que genera Immune_6samples_multiAnnotated.rds).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

immune <- readRDS("Immune_6samples_multiAnnotated.rds")

GROUP_COL <- "status"   # metastasis / nonmetastasis

# Metodos a incluir -- ajusta si algun nombre de columna difiere
methods_cols <- c(
  "celltype_new_15types",   # tu anotacion de referencia
  "predicted.celltype.l2",  # Azimuth
  "celltypist_label",       # CellTypist
  "singleR_hpca",
  "singleR_monaco",
  "singleR_blueprint",
  "masopust_celltype"
)
methods_cols <- methods_cols[methods_cols %in% colnames(immune@meta.data)]
message("Metodos incluidos: ", paste(methods_cols, collapse = ", "))

dir.create("figures_celltyping_composition_real", showWarnings = FALSE)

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

# -----------------------------------------------------------------------
# PASO 1: para cada metodo, calcular composicion Overall + por status.
#         "Total (todas las celulas)" suma 100% sobre TODAS las celulas; "metastasis" suma
#         100% sobre las celulas de metastasis; "nonmetastasis" igual.
# -----------------------------------------------------------------------
all_comp <- lapply(methods_cols, function(cc) {

  overall_tab <- immune@meta.data %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(.label_tmp) %>%
    mutate(pct = n / sum(n) * 100, group = "Total (todas las celulas)") %>%
    rename(label = .label_tmp)

  by_status_tab <- immune@meta.data %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp),
           .status_tmp = as.character(.data[[GROUP_COL]])) %>%
    count(.status_tmp, .label_tmp) %>%
    group_by(.status_tmp) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup() %>%
    rename(label = .label_tmp, group = .status_tmp)

  bind_rows(overall_tab %>% dplyr::select(label, group, n, pct),
            by_status_tab %>% dplyr::select(label, group, n, pct)) %>%
    mutate(method = cc)
})
all_comp <- bind_rows(all_comp)

# Verificacion: cada (method, group) debe sumar 100
check <- all_comp %>% group_by(method, group) %>% summarise(total = sum(pct), .groups = "drop")
stopifnot(all(abs(check$total - 100) < 1e-6))
message("Verificado: todas las combinaciones metodo x grupo suman 100%.")

write.csv(all_comp, "TABLE_celltyping_composition_real_by_method.csv", row.names = FALSE)

# -----------------------------------------------------------------------
# PASO 2: figuras por metodo
# -----------------------------------------------------------------------
for (cc in methods_cols) {

  df <- all_comp %>% filter(method == cc) %>%
    mutate(group = factor(group, levels = c("Total (todas las celulas)", "metastasis", "nonmetastasis")))

  # --- 2a) Barplot 100% apilado: Overall / metastasis / nonmetastasis ------
  p_bar <- ggplot(df, aes(x = group, y = pct, fill = label)) +
    geom_col(position = "stack", width = 0.6, color = "white", linewidth = 0.2) +
    theme_classic(base_size = 11) +
    theme(legend.position = "right", legend.text = element_text(size = 7)) +
    labs(title = paste0(cc, " -- composicion real (cada barra suma 100%)"),
         x = NULL, y = "% of cells", fill = "Cell type")
  save_ggplot_multi(p_bar,
    sprintf("figures_celltyping_composition_real/BARPLOT_100pct_%s", cc),
    width = 7, height = 6)

  # --- 2b) Heatmap sin normalizar: celltype x grupo, % real -----------------
  mat <- df %>%
    dplyr::select(label, group, pct) %>%
    pivot_wider(names_from = group, values_from = pct, values_fill = 0) %>%
    column_to_rownames("label") %>%
    as.matrix()
  col_order <- c("Total (todas las celulas)", "metastasis", "nonmetastasis")
  col_order <- col_order[col_order %in% colnames(mat)]
  mat <- mat[, col_order, drop = FALSE]
  mat <- mat[order(-mat[, "Total (todas las celulas)"]), , drop = FALSE]  # mas abundante arriba, segun Overall

  draw_ht <- function() {
    draw(Heatmap(
      mat, name = "% real\n(sin normalizar)",
      col = colorRamp2(c(0, max(mat) / 2, max(mat)), c("white", "#FEE08B", "#E41A1C")),
      cluster_columns = FALSE,
      cluster_rows = FALSE,
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 10, fontface = "bold"),
      column_title = paste0(cc, " -- composicion real (% sin normalizar, ordenado por Overall)"),
      column_title_gp = gpar(fontsize = 11, fontface = "bold"),
      cell_fun = function(j, i, x, y, width, height, fill) {
        v <- mat[i, j]
        if (v > 0) grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 7))
      },
      rect_gp = gpar(col = "white", lwd = 0.5)
    ))
  }
  save_heatmap_multi(draw_ht,
    sprintf("figures_celltyping_composition_real/HEATMAP_real_%s", cc),
    width = 6, height = max(5, 0.22 * nrow(mat) + 2))

  # --- 2c) Top 10 celltypes segun Overall, para lectura rapida --------------
  top10 <- df %>% filter(group == "Total (todas las celulas)") %>% arrange(desc(pct)) %>% head(10)
  message("\n", cc, " -- Top 10 (Overall):")
  print(top10 %>% dplyr::select(label, n, pct))
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_celltyping_composition_real_by_method.csv")
message("  figures_celltyping_composition_real/BARPLOT_100pct_*.pdf/.svg/.tiff")
message("  figures_celltyping_composition_real/HEATMAP_real_*.pdf/.svg/.tiff")
message("============================================================")
