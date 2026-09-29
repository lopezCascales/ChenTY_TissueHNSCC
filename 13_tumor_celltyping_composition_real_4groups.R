# =============================================================================
# COMPOSICION REAL DE CELLTYPING POR METODO -- TUMOR, 4 GRUPOS
# (Malignant-metastasis, Malignant-nonmetastasis, Normal-metastasis,
#  Normal-nonmetastasis; cada grupo suma exactamente 100%)
# =============================================================================
# Version analoga a 12_celltyping_composition_real_by_method.R (que era para
# el objeto immune con 2 grupos), pero aqui para el objeto TUMOR con los 4
# grupos malignant/normal x metastasis/nonmetastasis.
#
# Requiere haber corrido antes 06_tumor_celltyping_general_and_status_comparison.R
# (que genera Tumor_6samples_multiAnnotated.rds con singleRlabels_main,
# singleR_hpca_new, singleR_blueprint_new, scMalignantFinder_prediction).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

MALIGNANT_COL <- "scMalignantFinder_prediction"  # Malignant / Normal
STATUS_COL    <- "status"                        # metastasis / nonmetastasis

tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                  as.character(tumor@meta.data[[STATUS_COL]]))

group4_levels <- c("Malignant - metastasis", "Malignant - nonmetastasis",
                    "Normal - metastasis",    "Normal - nonmetastasis")
group4_levels <- group4_levels[group4_levels %in% unique(tumor@meta.data$group4)]

# Metodos de celltyping a incluir -- ajusta si algun nombre de columna difiere
methods_cols <- c(
  "singleRlabels_main",     # tu anotacion de referencia (SingleR original)
  "singleR_hpca_new",
  "singleR_blueprint_new"
)
methods_cols <- methods_cols[methods_cols %in% colnames(tumor@meta.data)]
message("Metodos incluidos: ", paste(methods_cols, collapse = ", "))
message("Grupos: ", paste(group4_levels, collapse = " | "))
print(table(tumor@meta.data$group4))

dir.create("figures_tumor_celltyping_composition_real", showWarnings = FALSE)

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
# PASO 1: para cada metodo, calcular composicion "Total (todas las celulas)"
#         + una por cada uno de los 4 grupos. Cada uno suma 100%.
# -----------------------------------------------------------------------
all_comp <- lapply(methods_cols, function(cc) {

  total_tab <- tumor@meta.data %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(.label_tmp) %>%
    mutate(pct = n / sum(n) * 100, group = "Total (todas las celulas)") %>%
    rename(label = .label_tmp)

  by_group4_tab <- tumor@meta.data %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(group4, .label_tmp) %>%
    group_by(group4) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup() %>%
    rename(label = .label_tmp, group = group4)

  bind_rows(total_tab %>% dplyr::select(label, group, n, pct),
            by_group4_tab %>% dplyr::select(label, group, n, pct)) %>%
    mutate(method = cc)
})
all_comp <- bind_rows(all_comp)

# Verificacion: cada (method, group) debe sumar 100
check <- all_comp %>% group_by(method, group) %>% summarise(total = sum(pct), .groups = "drop")
stopifnot(all(abs(check$total - 100) < 1e-6))
message("Verificado: todas las combinaciones metodo x grupo suman 100%.")

write.csv(all_comp, "TABLE_tumor_celltyping_composition_real_4groups.csv", row.names = FALSE)

# -----------------------------------------------------------------------
# PASO 2: figuras por metodo
# -----------------------------------------------------------------------
group_order <- c("Total (todas las celulas)", group4_levels)

for (cc in methods_cols) {

  df <- all_comp %>% filter(method == cc) %>%
    mutate(group = factor(group, levels = group_order))

  # --- 2a) Barplot 100% apilado: Total + los 4 grupos -----------------------
  p_bar <- ggplot(df, aes(x = group, y = pct, fill = label)) +
    geom_col(position = "stack", width = 0.6, color = "white", linewidth = 0.2) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1),
          legend.position = "right", legend.text = element_text(size = 7)) +
    labs(title = paste0(cc, " -- composicion real (cada barra suma 100%)"),
         x = NULL, y = "% of cells", fill = "Cell type")
  save_ggplot_multi(p_bar,
    sprintf("figures_tumor_celltyping_composition_real/BARPLOT_100pct_%s", cc),
    width = 9, height = 6)

  # --- 2b) Heatmap sin normalizar: celltype x grupo, % real -----------------
  mat <- df %>%
    dplyr::select(label, group, pct) %>%
    pivot_wider(names_from = group, values_from = pct, values_fill = 0) %>%
    column_to_rownames("label") %>%
    as.matrix()
  col_order <- group_order[group_order %in% colnames(mat)]
  mat <- mat[, col_order, drop = FALSE]
  mat <- mat[order(-mat[, "Total (todas las celulas)"]), , drop = FALSE]  # mas abundante arriba

  draw_ht <- function() {
    draw(Heatmap(
      mat, name = "% real\n(sin normalizar)",
      col = colorRamp2(c(0, max(mat) / 2, max(mat)), c("white", "#FEE08B", "#E41A1C")),
      cluster_columns = FALSE,
      cluster_rows = FALSE,
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 9, fontface = "bold"),
      column_names_rot = 20,
      column_title = paste0(cc, " -- composicion real (% sin normalizar)"),
      column_title_gp = gpar(fontsize = 11, fontface = "bold"),
      cell_fun = function(j, i, x, y, width, height, fill) {
        v <- mat[i, j]
        if (v > 0) grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 7))
      },
      rect_gp = gpar(col = "white", lwd = 0.5)
    ))
  }
  save_heatmap_multi(draw_ht,
    sprintf("figures_tumor_celltyping_composition_real/HEATMAP_real_%s", cc),
    width = 8, height = max(5, 0.22 * nrow(mat) + 2))

  # --- 2c) Top 10 celltypes segun el Total, para lectura rapida -------------
  top10 <- df %>% filter(group == "Total (todas las celulas)") %>%
    arrange(desc(pct)) %>% head(10)
  message("\n", cc, " -- Top 10 (Total):")
  print(top10 %>% dplyr::select(label, n, pct))
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_tumor_celltyping_composition_real_4groups.csv")
message("  figures_tumor_celltyping_composition_real/BARPLOT_100pct_*.pdf/.svg/.tiff")
message("  figures_tumor_celltyping_composition_real/HEATMAP_real_*.pdf/.svg/.tiff")
message("============================================================")
