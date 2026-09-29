# =============================================================================
# HEATMAP AGRUPADO -- cell types x [4 grupos malignant/metastasis] x metodo
# =============================================================================
# Layout: columnas divididas en 4 bloques grandes (Malignant-metastasis,
# Malignant-nonmetastasis, Normal-metastasis, Normal-nonmetastasis); dentro
# de cada bloque, una sub-columna por metodo de celltyping (blueprint, hpca,
# others...). Filas = celltypes (union de labels de todos los metodos).
#
# Requiere haber corrido antes 06_tumor_celltyping_general_and_status_comparison.R
# (que genera Tumor_6samples_multiAnnotated.rds con singleR_hpca_new,
# singleR_blueprint_new, singleRlabels_main y scMalignantFinder_prediction).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

GROUP_COL     <- "status"                        # metastasis / nonmetastasis
MALIGNANT_COL <- "scMalignantFinder_prediction"  # Malignant / Normal
CELLTYPE_COL  <- "singleRlabels_main"            # tu anotacion de referencia
                                                  # (alternativa: "singleRlabels_fine")

# Metodos a incluir y su nombre corto para el eje, EN EL ORDEN en que
# apareceran dentro de cada bloque
methods_map <- c(
  singleR_blueprint_new = "blueprint",
  singleR_hpca_new      = "hpca"
)

# -----------------------------------------------------------------------
# 1. Construir la tabla larga: label, metodo, group4, pct
# -----------------------------------------------------------------------
meta <- tumor@meta.data %>%
  tibble::rownames_to_column("cell_barcode") %>%
  mutate(group4 = paste0(as.character(.data[[MALIGNANT_COL]]), " - ",
                          as.character(.data[[GROUP_COL]])))

group4_levels <- c("Malignant - metastasis", "Malignant - nonmetastasis",
                    "Normal - metastasis",    "Normal - nonmetastasis")
group4_levels <- group4_levels[group4_levels %in% unique(meta$group4)]
meta$group4 <- factor(meta$group4, levels = group4_levels)

long_list <- lapply(names(methods_map), function(col_name) {
  meta %>%
    mutate(.label_tmp = as.character(.data[[col_name]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(group4, .label_tmp) %>%
    group_by(group4) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup() %>%
    rename(label = .label_tmp) %>%
    mutate(method = methods_map[[col_name]])
})
long_df <- bind_rows(long_list)

write.csv(long_df, "TABLE_tumor_grouped_heatmap_data.csv", row.names = FALSE)

# -----------------------------------------------------------------------
# 2. Matriz ancha: filas = celltype (union de labels), columnas = group4|metodo
# -----------------------------------------------------------------------
long_df <- long_df %>%
  mutate(col_id = paste0(as.character(group4), " | ", method))

mat <- long_df %>%
  dplyr::select(label, col_id, pct) %>%
  pivot_wider(names_from = col_id, values_from = pct, values_fill = 0) %>%
  column_to_rownames("label") %>%
  as.matrix()

# Orden de columnas: por group4 (segun group4_levels), y dentro de cada
# grupo, por metodo (segun el orden de methods_map)
method_order <- unname(methods_map)
col_order <- as.vector(outer(group4_levels, method_order,
                              FUN = function(g, m) paste0(g, " | ", m)))
col_order <- col_order[col_order %in% colnames(mat)]
mat <- mat[, col_order, drop = FALSE]

# -----------------------------------------------------------------------
# 3. Anotaciones de columna: grupo (color, como en tu diagrama) + metodo (texto)
# -----------------------------------------------------------------------
col_group4 <- sub(" \\|.*$", "", colnames(mat))
col_method <- sub("^.*\\| ", "", colnames(mat))

# Numero de celulas por grupo, para mostrarlo en el titulo de cada bloque
group4_n <- table(meta$group4)[group4_levels]
group4_titles <- paste0(group4_levels, "\n(n=", group4_n, ")")

group4_colors <- setNames(
  c("#E41A1C", "#FB9A99", "#377EB8", "#A6CEE3")[seq_along(group4_levels)],
  group4_levels
)

top_ann <- HeatmapAnnotation(
  Group  = col_group4,
  Method = anno_text(col_method, rot = 90, gp = gpar(fontsize = 8), just = "right"),
  col = list(Group = group4_colors),
  annotation_name_side = "left",
  show_legend = TRUE
)

# -----------------------------------------------------------------------
# 4. Dibujar y exportar (pdf + svg + tiff)
# -----------------------------------------------------------------------
dir.create("figures_tumor_celltyping", showWarnings = FALSE)

save_heatmap_multi <- function(draw_fun, filename_base, width = 11, height = 8, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite::svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

draw_grouped_ht <- function() {
  draw(Heatmap(
    mat, name = "% of cells",
    col = colorRamp2(c(0, max(mat) / 2, max(mat)), c("white", "#FEE08B", "#E41A1C")),
    top_annotation   = top_ann,
    column_split     = factor(col_group4, levels = group4_levels),
    cluster_columns  = FALSE,
    cluster_rows     = TRUE,
    row_names_gp     = gpar(fontsize = 9),
    show_column_names = FALSE,
    column_title      = group4_titles,
    column_title_gp   = gpar(fontsize = 10, fontface = "bold"),
    column_gap        = unit(2, "mm"),
    row_title         = "Cell types",
    rect_gp           = gpar(col = "white", lwd = 0.5),
    cell_fun = function(j, i, x, y, width, height, fill) {
      v <- mat[i, j]
      if (v > 0) {
        grid.text(sprintf("%.0f", v), x, y,
                  gp = gpar(fontsize = 7,
                            col = ifelse(v > max(mat) * 0.6, "white", "grey20")))
      }
    },
    heatmap_legend_param = list(title = "% of cells")
  ), merge_legend = TRUE)
}

save_heatmap_multi(draw_grouped_ht,
                    "figures_tumor_celltyping/HEATMAP_grouped_methods_4groups",
                    width = 11, height = max(6, 0.25 * nrow(mat) + 3))

message("\nListo:")
message("  TABLE_tumor_grouped_heatmap_data.csv")
message("  figures_tumor_celltyping/HEATMAP_grouped_methods_4groups.pdf/.svg/.tiff")
