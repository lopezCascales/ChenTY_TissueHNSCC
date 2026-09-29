# =============================================================================
# FIGURA FINAL: dotplot de composicion (metastasis vs nonmetastasis) +
# recopilacion de heatmaps sin normalizar
# =============================================================================
# Mismo estilo que el dotplot resumen del script 04 (seccion 8: direccion +
# significancia de cada firma Masopust), pero aqui aplicado a COMPOSICION
# CELULAR -- que celltypes cambian de proporcion entre metastasis y
# nonmetastasis, con test estadistico de verdad (no solo diferencia visual).
#
# LOGICA del test: para cada celltype, se compara "proporcion de ese
# celltype en metastasis" vs "proporcion en nonmetastasis" con un test de
# dos proporciones (prop.test): celltype vs todos los demas, dentro de cada
# grupo. Es el equivalente compositivo de un test de diferencia de medias,
# pero para datos de conteo/proporcion.
#
# Requiere haber corrido antes 14_immune_consensus_celltype_merge.R (o
# ajusta CELLTYPE_COL / el objeto de entrada a lo que quieras usar).

library(Seurat)
library(dplyr)
library(ggplot2)
library(svglite)
library(forcats)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

immune <- readRDS("Immune_6samples_consensusCelltype.rds")

CELLTYPE_COL <- "consensus_celltype"
GROUP_COL    <- "status"
GROUP1 <- "metastasis"
GROUP2 <- "nonmetastasis"

dir.create("figures_FINAL", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# -----------------------------------------------------------------------
# PASO 1: para cada celltype, comparar su proporcion en GROUP1 vs GROUP2
#         con un test de dos proporciones (celltype vs todos los demas)
# -----------------------------------------------------------------------
meta <- immune@meta.data
n_group1 <- sum(meta[[GROUP_COL]] == GROUP1)
n_group2 <- sum(meta[[GROUP_COL]] == GROUP2)

celltypes <- sort(unique(as.character(meta[[CELLTYPE_COL]])))

comp_test <- lapply(celltypes, function(ct) {
  n1_ct <- sum(meta[[CELLTYPE_COL]] == ct & meta[[GROUP_COL]] == GROUP1)
  n2_ct <- sum(meta[[CELLTYPE_COL]] == ct & meta[[GROUP_COL]] == GROUP2)

  pct1 <- n1_ct / n_group1 * 100
  pct2 <- n2_ct / n_group2 * 100
  diff <- pct1 - pct2

  pt <- tryCatch(
    prop.test(x = c(n1_ct, n2_ct), n = c(n_group1, n_group2)),
    error = function(e) list(p.value = NA_real_)
  )

  data.frame(
    celltype = ct,
    n_group1 = n1_ct, n_group2 = n2_ct,
    pct_group1 = pct1, pct_group2 = pct2,
    diff_group1_minus_group2 = diff,
    direction = ifelse(diff > 0, paste0("Higher_", GROUP1), paste0("Higher_", GROUP2)),
    p_value = pt$p.value
  )
})
comp_test <- bind_rows(comp_test)
comp_test$padj <- p.adjust(comp_test$p_value, method = "BH")
comp_test$sig_stars <- case_when(
  comp_test$padj < 0.001 ~ "***",
  comp_test$padj < 0.01  ~ "**",
  comp_test$padj < 0.05  ~ "*",
  TRUE ~ "ns"
)

write.csv(comp_test, "TABLE_composition_dotplot_stats.csv", row.names = FALSE)

message(sprintf("\nCelltypes con diferencia significativa (padj<0.05): %d / %d",
                 sum(comp_test$padj < 0.05, na.rm = TRUE), nrow(comp_test)))

# -----------------------------------------------------------------------
# PASO 2: dotplot resumen (mismo estilo que el script 04, seccion 8)
# -----------------------------------------------------------------------
p_summary <- comp_test %>%
  mutate(
    celltype = fct_reorder(celltype, diff_group1_minus_group2),
    sig = padj < 0.05
  ) %>%
  ggplot(aes(x = diff_group1_minus_group2, y = celltype,
             color = direction, size = -log10(padj + 1e-10), shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_point(alpha = 0.85) +
  geom_text(aes(label = sig_stars,
                x = diff_group1_minus_group2 +
                  ifelse(diff_group1_minus_group2 > 0, 0.3, -0.3)),
            size = 4, color = "grey20",
            hjust = ifelse(comp_test$diff_group1_minus_group2 > 0, 0, 1)) +
  scale_color_manual(
    values = setNames(c("#E41A1C", "#377EB8"), c(paste0("Higher_", GROUP1), paste0("Higher_", GROUP2))),
    name = "Higher in",
    labels = setNames(c(GROUP1, GROUP2), c(paste0("Higher_", GROUP1), paste0("Higher_", GROUP2)))
  ) +
  scale_size_continuous(range = c(2, 8), name = "-log10(padj)") +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), name = "padj<0.05",
                      labels = c("TRUE" = "Yes", "FALSE" = "No")) +
  labs(
    title    = paste0("Cell type composition -- ", GROUP1, " vs ", GROUP2),
    subtitle = "Test de 2 proporciones  |  Tamano = significancia  |  * padj<0.05",
    x = paste0("Diferencia de %% (", GROUP1, " - ", GROUP2, ")"),
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0, size = 9, color = "grey50"),
    axis.text.y   = element_text(size = 9),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3)
  )

save_ggplot_multi(p_summary, "figures_FINAL/DOTPLOT_composition_summary",
                   width = 9, height = max(6, 0.3 * length(celltypes) + 2))

message("Dotplot guardado: figures_FINAL/DOTPLOT_composition_summary.pdf/.svg/.tiff")

# =============================================================================
# PASO 3b: copiar tambien el dotplot de SCORES CONTINUOS (Masopust module
#          scores, generado por el script 04, seccion 8) a figures_FINAL/,
#          para tener los DOS tipos de dotplot juntos:
#            - DOTPLOT_module_score_summary  = expresion continua (AddModuleScore)
#            - DOTPLOT_composition_summary   = clasificacion discreta (% celulas)
# -----------------------------------------------------------------------
module_score_files <- list.files(".", pattern = "^TUMOR_immune_summary_dotplot\\.(pdf|svg|tiff)$",
                                  full.names = TRUE)
if (length(module_score_files) > 0) {
  for (f in module_score_files) {
    new_name <- sub("^TUMOR_immune_summary_dotplot", "DOTPLOT_module_score_summary", basename(f))
    file.copy(f, file.path("figures_FINAL", new_name), overwrite = TRUE)
  }
  message("Copiado dotplot de scores continuos (script 04) a figures_FINAL/ ",
          "como DOTPLOT_module_score_summary.*")
} else {
  message("\nNo se encontro TUMOR_immune_summary_dotplot.* -- corre primero ",
          "04_immune_markers_violins_overlap_ADAPTED.R (seccion 8) si quieres ",
          "el dotplot de scores continuos junto al de composicion.")
}

# =============================================================================
# PASO 4: recopilar los heatmaps SIN NORMALIZAR ya generados por otros
#         scripts en una unica carpeta figures_FINAL/, para tener todo junto
# =============================================================================
heatmap_sources <- c(
  "figures_celltyping_composition_real",         # script 12 (immune, por metodo)
  "figures_tumor_celltyping_composition_real",   # script 13 (tumor, 4 grupos)
  "figures_consensus_celltype"                   # script 14 (consensus celltype)
)

copied <- 0
for (src_dir in heatmap_sources) {
  if (!dir.exists(src_dir)) next
  raw_files <- list.files(src_dir, pattern = "^HEATMAP_real_.*\\.(pdf|svg|tiff)$", full.names = TRUE)
  for (f in raw_files) {
    file.copy(f, file.path("figures_FINAL", basename(f)), overwrite = TRUE)
    copied <- copied + 1
  }
}
message("\nCopiados ", copied, " heatmaps sin normalizar a ./figures_FINAL/")

message("\n============================================================")
message("figures_FINAL/ contiene ahora:")
message("  DOTPLOT_composition_summary.pdf/.svg/.tiff       (clasificacion discreta, % celulas)")
message("  DOTPLOT_module_score_summary.pdf/.svg/.tiff      (expresion continua, Masopust scores)")
message("  + todos los HEATMAP_real_*.pdf/.svg/.tiff de los scripts 12, 13 y 14")
message("============================================================")
