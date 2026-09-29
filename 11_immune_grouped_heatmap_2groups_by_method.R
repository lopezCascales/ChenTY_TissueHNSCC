# =============================================================================
# HEATMAP AGRUPADO (IMMUNE) -- cell types x [metastasis/nonmetastasis] x metodo
# =============================================================================
# Version analoga a 08_tumor_grouped_heatmap_4groups_by_method.R, pero para
# el objeto immune: solo 2 bloques de columnas (metastasis / nonmetastasis,
# no hay malignant/normal aqui), y 5 metodos por bloque: monaco, Azimuth
# (predicted.celltype.l2), blueprint, hpca, masopust.
#
# Requiere haber corrido antes 03_immune_annotation_azimuth_celltypist_singleR.R
# (que genera Immune_6samples_multiAnnotated.rds con predicted.celltype.l2,
# singleR_hpca, singleR_monaco, singleR_blueprint, masopust_celltype).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

immune <- readRDS("Immune_6samples_multiAnnotated.rds")

GROUP_COL <- "status"   # metastasis / nonmetastasis

# Metodos a incluir y su nombre corto para el eje, EN EL ORDEN en que
# apareceran dentro de cada bloque. Si tambien quieres celltypist_label,
# anadelo aqui (no lo pediste esta vez, asi que lo dejo fuera).
methods_map <- c(
  singleR_monaco         = "monaco",
  predicted.celltype.l2  = "celltype.l2",
  singleR_blueprint      = "blueprint",
  singleR_hpca           = "hpca",
  masopust_celltype      = "masopust"
)
# Si el nombre real de alguna columna difiere, ajusta aqui.
missing_cols <- setdiff(names(methods_map), colnames(immune@meta.data))
if (length(missing_cols) > 0) {
  stop("Estas columnas no existen en immune@meta.data: ", paste(missing_cols, collapse=", "),
       "\nColumnas disponibles: ", paste(colnames(immune@meta.data), collapse=", "))
}

# -----------------------------------------------------------------------
# 1. Construir la tabla larga: label, metodo, status, pct
# -----------------------------------------------------------------------
meta <- immune@meta.data %>%
  tibble::rownames_to_column("cell_barcode")

status_levels <- c("metastasis", "nonmetastasis")
status_levels <- status_levels[status_levels %in% unique(meta[[GROUP_COL]])]
meta[[GROUP_COL]] <- factor(meta[[GROUP_COL]], levels = status_levels)

long_list <- lapply(names(methods_map), function(col_name) {
  meta %>%
    mutate(.label_tmp = as.character(.data[[col_name]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(.data[[GROUP_COL]], .label_tmp) %>%
    rename(status = 1, label = .label_tmp) %>%
    group_by(status) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup() %>%
    mutate(method = methods_map[[col_name]])
})
long_df <- bind_rows(long_list)

write.csv(long_df, "TABLE_immune_grouped_heatmap_data.csv", row.names = FALSE)

# -----------------------------------------------------------------------
# 2. Matriz ancha: filas = celltype (union de labels), columnas = status|metodo
# -----------------------------------------------------------------------
long_df <- long_df %>%
  mutate(col_id = paste0(as.character(status), " | ", method))

mat <- long_df %>%
  dplyr::select(label, col_id, pct) %>%
  pivot_wider(names_from = col_id, values_from = pct, values_fill = 0) %>%
  column_to_rownames("label") %>%
  as.matrix()

method_order <- unname(methods_map)
col_order <- as.vector(outer(status_levels, method_order,
                              FUN = function(g, m) paste0(g, " | ", m)))
col_order <- col_order[col_order %in% colnames(mat)]
mat <- mat[, col_order, drop = FALSE]

# -----------------------------------------------------------------------
# 3. Anotaciones de columna: status (color) + metodo (texto) + n celulas
# -----------------------------------------------------------------------
col_status <- sub(" \\|.*$", "", colnames(mat))
col_method <- sub("^.*\\| ", "", colnames(mat))

status_n <- table(meta[[GROUP_COL]])[status_levels]
status_titles <- paste0(status_levels, "\n(n=", status_n, ")")

status_colors <- setNames(c("#E41A1C", "#377EB8")[seq_along(status_levels)], status_levels)

top_ann <- HeatmapAnnotation(
  Status = col_status,
  Method = anno_text(col_method, rot = 90, gp = gpar(fontsize = 8), just = "right"),
  col = list(Status = status_colors),
  annotation_name_side = "left",
  show_legend = TRUE
)

# -----------------------------------------------------------------------
# 4. Dibujar y exportar (pdf + svg + tiff)
# -----------------------------------------------------------------------
dir.create("figures_celltyping_comparison", showWarnings = FALSE)

save_heatmap_multi <- function(draw_fun, filename_base, width = 10, height = 8, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite::svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

draw_grouped_ht <- function() {
  draw(Heatmap(
    mat, name = "% of cells",
    col = colorRamp2(c(0, max(mat) / 2, max(mat)), c("white", "#FEE08B", "#E41A1C")),
    top_annotation    = top_ann,
    column_split      = factor(col_status, levels = status_levels),
    cluster_columns   = FALSE,
    cluster_rows      = TRUE,
    row_names_gp      = gpar(fontsize = 8),
    show_column_names = FALSE,
    column_title      = status_titles,
    column_title_gp   = gpar(fontsize = 10, fontface = "bold"),
    column_gap        = unit(2, "mm"),
    row_title         = "Cell types",
    rect_gp           = gpar(col = "white", lwd = 0.5),
    cell_fun = function(j, i, x, y, width, height, fill) {
      v <- mat[i, j]
      if (v > 0) {
        grid.text(sprintf("%.0f", v), x, y,
                  gp = gpar(fontsize = 6.5,
                            col = ifelse(v > max(mat) * 0.6, "white", "grey20")))
      }
    },
    heatmap_legend_param = list(title = "% of cells")
  ), merge_legend = TRUE)
}

save_heatmap_multi(draw_grouped_ht,
                    "figures_celltyping_comparison/HEATMAP_grouped_methods_immune_2groups",
                    width = 12, height = max(7, 0.22 * nrow(mat) + 3))

message("\nListo:")
message("  TABLE_immune_grouped_heatmap_data.csv")
message("  figures_celltyping_comparison/HEATMAP_grouped_methods_immune_2groups.pdf/.svg/.tiff")
