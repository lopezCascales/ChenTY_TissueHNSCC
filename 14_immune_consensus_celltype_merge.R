# =============================================================================
# CELLTYPE CONSENSO: mantener Monocyte14/Monocyte16/Bcell de la referencia,
# y usar Masopust para el RESTO de celulas (subtipos T/NK)
# =============================================================================
# LOGICA:
#   - celltype_new_15types es fiable para Monocyte14, Monocyte16 y Bcell
#     (categorias bien definidas, poco ambiguas).
#   - El resto de celltype_new_15types son sobre todo subtipos T (Th1, Th17,
#     Treg, nCD4, nCD8, Tfh, NKcell...) asignados por umbral de module
#     score -- Masopust tiene firmas especificamente disenadas para estos
#     subtipos finos de celulas T, asi que para ESTAS celulas usamos su
#     clasificacion en vez de la original.
#   - Resultado: una columna "consensus_celltype" que combina lo mejor de
#     ambas fuentes segun el tipo celular.
#
# Requiere haber corrido antes 03_immune_annotation_azimuth_celltypist_singleR.R
# (que genera Immune_6samples_multiAnnotated.rds con masopust_celltype).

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

KEEP_LABELS <- c("Monocyte14", "Monocyte16", "Bcell")  # <-- ajusta si quieres mantener otras

# -----------------------------------------------------------------------
# PASO 1: construir la columna combinada, celula por celula
# -----------------------------------------------------------------------
ref_label      <- as.character(immune$celltype_new_15types)
masopust_label <- as.character(immune$masopust_celltype)

keep_mask <- ref_label %in% KEEP_LABELS

consensus_celltype <- ifelse(keep_mask, ref_label, masopust_label)
consensus_celltype[is.na(consensus_celltype)] <- "Unassigned"

immune$consensus_celltype <- consensus_celltype

message("Celulas mantenidas de la referencia (", paste(KEEP_LABELS, collapse=", "), "): ",
        sum(keep_mask), " / ", length(keep_mask))
message("Celulas reclasificadas con Masopust: ", sum(!keep_mask), " / ", length(keep_mask))

# -----------------------------------------------------------------------
# PASO 2: tabla de transparencia -- que le paso a cada celula reclasificada
#         (de que celltype_new_15types original, a que masopust_celltype)
# -----------------------------------------------------------------------
reclass_tab <- table(
  original = ref_label[!keep_mask],
  masopust = masopust_label[!keep_mask]
)
write.csv(as.data.frame.matrix(reclass_tab), "TABLE_reclassification_original_vs_masopust.csv")
message("\nTabla de reclasificacion guardada: TABLE_reclassification_original_vs_masopust.csv")

saveRDS(immune, "Immune_6samples_consensusCelltype.rds")

# -----------------------------------------------------------------------
# PASO 3: composicion real del celltype consenso (Total + por status),
#         mismo estilo que 12_celltyping_composition_real_by_method.R
# -----------------------------------------------------------------------
GROUP_COL <- "status"

dir.create("figures_consensus_celltype", showWarnings = FALSE)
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

total_tab <- immune@meta.data %>%
  count(consensus_celltype) %>%
  mutate(pct = n / sum(n) * 100, group = "Total (todas las celulas)") %>%
  rename(label = consensus_celltype)

by_status_tab <- immune@meta.data %>%
  count(.data[[GROUP_COL]], consensus_celltype) %>%
  group_by(.data[[GROUP_COL]]) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  rename(group = 1, label = consensus_celltype)

df <- bind_rows(total_tab %>% dplyr::select(label, group, n, pct),
                 by_status_tab %>% dplyr::select(label, group, n, pct))

check <- df %>% group_by(group) %>% summarise(total = sum(pct), .groups = "drop")
stopifnot(all(abs(check$total - 100) < 1e-6))
message("Verificado: todos los grupos suman 100%.")

write.csv(df, "TABLE_consensus_celltype_composition.csv", row.names = FALSE)

group_order <- c("Total (todas las celulas)", "metastasis", "nonmetastasis")
df$group <- factor(df$group, levels = group_order[group_order %in% unique(df$group)])

# --- Barplot 100% apilado ---------------------------------------------------
p_bar <- ggplot(df, aes(x = group, y = pct, fill = label)) +
  geom_col(position = "stack", width = 0.6, color = "white", linewidth = 0.2) +
  theme_classic(base_size = 11) +
  theme(legend.position = "right", legend.text = element_text(size = 7)) +
  labs(title = "Consensus celltype (Monocyte14/16 + Bcell originales + resto via Masopust)",
       x = NULL, y = "% of cells", fill = "Cell type")
save_ggplot_multi(p_bar, "figures_consensus_celltype/BARPLOT_100pct_consensus_celltype",
                   width = 8, height = 6)

# --- Heatmap sin normalizar --------------------------------------------------
mat <- df %>%
  dplyr::select(label, group, pct) %>%
  pivot_wider(names_from = group, values_from = pct, values_fill = 0) %>%
  column_to_rownames("label") %>%
  as.matrix()
mat <- mat[, levels(df$group)[levels(df$group) %in% colnames(mat)], drop = FALSE]
mat <- mat[order(-mat[, "Total (todas las celulas)"]), , drop = FALSE]

draw_ht <- function() {
  draw(Heatmap(
    mat, name = "% real\n(sin normalizar)",
    col = colorRamp2(c(0, max(mat) / 2, max(mat)), c("white", "#FEE08B", "#E41A1C")),
    cluster_columns = FALSE, cluster_rows = FALSE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    column_title = "Consensus celltype -- composicion real (% sin normalizar)",
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      v <- mat[i, j]
      if (v > 0) grid.text(sprintf("%.1f", v), x, y, gp = gpar(fontsize = 8))
    },
    rect_gp = gpar(col = "white", lwd = 0.5)
  ))
}
save_heatmap_multi(draw_ht, "figures_consensus_celltype/HEATMAP_real_consensus_celltype",
                    width = 7, height = max(5, 0.25 * nrow(mat) + 2))

message("\n============================================================")
message("LISTO:")
message("  Immune_6samples_consensusCelltype.rds  (objeto con la columna consensus_celltype)")
message("  TABLE_reclassification_original_vs_masopust.csv")
message("  TABLE_consensus_celltype_composition.csv")
message("  figures_consensus_celltype/BARPLOT_100pct_consensus_celltype.pdf/.svg/.tiff")
message("  figures_consensus_celltype/HEATMAP_real_consensus_celltype.pdf/.svg/.tiff")
message("============================================================")
