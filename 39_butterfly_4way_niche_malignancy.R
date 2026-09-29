# =============================================================================
# BUTTERFLY PLOTS -- las 4 comparaciones de malignidad (niche x status),
# las 6 combinaciones pairwise + matriz de correlacion resumen
# =============================================================================
# Las 4 comparaciones "Malignant vs Normal" ya calculadas:
#   niche_meta_malig_vs_normal        (scripts 28/33)
#   niche_nonmeta_malig_vs_normal     (script 34)
#   nonniche_meta_malig_vs_normal     (scripts 28/37)
#   nonniche_nonmeta_malig_vs_normal  (script 38)
#
# Con 4 ejes hay 6 pares posibles (combn(4,2)) -- se generan los 6
# butterfly plots individuales, MAS una matriz de correlacion de Pearson
# 4x4 (logFC de cada comparacion vs las demas, sobre TODOS los genes) para
# tener un resumen unico de que tan parecido es el efecto de malignidad
# entre las 4 condiciones.

library(dplyr)
library(ggplot2)
library(ggrepel)
library(svglite)
library(ComplexHeatmap)
library(circlize)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 10, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_heatmap_multi <- function(draw_fun, filename_base, width = 7, height = 6, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# PASO 1: cargar las 4 comparaciones
# =============================================================================
comparisons <- c(
  "niche_meta"       = "niche_meta_malig_vs_normal",
  "niche_nonmeta"    = "niche_nonmeta_malig_vs_normal",
  "nonniche_meta"    = "nonniche_meta_malig_vs_normal",
  "nonniche_nonmeta" = "nonniche_nonmeta_malig_vs_normal"
)

paths <- file.path("DE_results", paste0("scores_combined_", comparisons, ".rds"))
names(paths) <- names(comparisons)
missing <- paths[!file.exists(paths)]
if (length(missing) > 0) {
  stop("Faltan estos DE (corre los scripts 33/34/37/38 primero): ",
       paste(names(missing), collapse = ", "))
}

scores_list <- lapply(paths, readRDS)

caf_genes <- c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM",
               "ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2",
               "IL6","CXCL12","CFD","LMNA","FAP","FN1")

# =============================================================================
# PASO 2: funcion para un butterfly individual, dado un par de comparaciones
# =============================================================================
make_butterfly <- function(nameX, nameY) {
  scoresX <- scores_list[[nameX]]
  scoresY <- scores_list[[nameY]]

  df <- scoresX %>%
    dplyr::select(gene, logFC_X = limma_logFC, padj_X = limma_padj) %>%
    inner_join(scoresY %>% dplyr::select(gene, logFC_Y = limma_logFC, padj_Y = limma_padj), by = "gene") %>%
    mutate(
      is_caf = gene %in% caf_genes,
      quadrant = case_when(
        logFC_X > 0 & logFC_Y > 0 ~ "++ (sube en ambos)",
        logFC_X < 0 & logFC_Y < 0 ~ "-- (baja en ambos)",
        logFC_X > 0 & logFC_Y < 0 ~ "+- (discordante)",
        logFC_X < 0 & logFC_Y > 0 ~ "-+ (discordante)",
        TRUE ~ "0"
      )
    )

  cor_test_pearson  <- cor.test(df$logFC_X, df$logFC_Y, method = "pearson")
  cor_test_spearman <- cor.test(df$logFC_X, df$logFC_Y, method = "spearman")

  file_suffix <- paste0(nameX, "_vs_", nameY)
  write.csv(df, sprintf("TABLE_butterfly_%s.csv", file_suffix), row.names = FALSE)

  p <- ggplot(df, aes(x = logFC_X, y = logFC_Y)) +
    geom_point(data = ~filter(.x, !is_caf), color = "grey80", size = 0.5, alpha = 0.5) +
    geom_point(data = ~filter(.x, is_caf), aes(color = quadrant), size = 2) +
    geom_text_repel(data = ~filter(.x, is_caf), aes(label = gene), size = 2.8,
                     max.overlaps = 15, segment.size = 0.2) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.4, linetype = "dotted") +
    scale_color_brewer(palette = "Set1", name = "Cuadrante\n(CAF)") +
    theme_classic(base_size = 10) +
    labs(
      title = paste0(nameX, " vs ", nameY),
      subtitle = paste0("Pearson r = ", signif(cor_test_pearson$estimate, 3),
                         "  |  Spearman rho = ", signif(cor_test_spearman$estimate, 3)),
      x = paste0("logFC -- ", nameX), y = paste0("logFC -- ", nameY)
    )

  save_ggplot_multi(p, sprintf("figures_fibroblast_CAF/BUTTERFLY_%s", file_suffix), width = 9, height = 7.5)

  message(nameX, " vs ", nameY, ":  Pearson r = ", signif(cor_test_pearson$estimate, 3),
          " (p = ", signif(cor_test_pearson$p.value, 3), "),  Spearman rho = ",
          signif(cor_test_spearman$estimate, 3), " (p = ", signif(cor_test_spearman$p.value, 3), ")")

  data.frame(comparison_X = nameX, comparison_Y = nameY,
             pearson_r = unname(cor_test_pearson$estimate), pearson_p = cor_test_pearson$p.value,
             spearman_rho = unname(cor_test_spearman$estimate), spearman_p = cor_test_spearman$p.value)
}

# =============================================================================
# PASO 3: las 6 combinaciones pairwise
# =============================================================================
pairs <- combn(names(comparisons), 2, simplify = FALSE)

message("Generando ", length(pairs), " butterfly plots...")
cor_summary <- bind_rows(lapply(pairs, function(p) make_butterfly(p[1], p[2])))
write.csv(cor_summary, "TABLE_butterfly_correlation_summary.csv", row.names = FALSE)

# =============================================================================
# PASO 4: matrices de correlacion 4x4 resumen (Pearson + Spearman)
# =============================================================================
comp_names <- names(comparisons)

build_cor_mat <- function(value_col) {
  m <- matrix(1, nrow = 4, ncol = 4, dimnames = list(comp_names, comp_names))
  for (i in seq_len(nrow(cor_summary))) {
    a <- cor_summary$comparison_X[i]; b <- cor_summary$comparison_Y[i]
    m[a, b] <- cor_summary[[value_col]][i]
    m[b, a] <- cor_summary[[value_col]][i]
  }
  m
}
cor_mat_pearson  <- build_cor_mat("pearson_r")
cor_mat_spearman <- build_cor_mat("spearman_rho")

draw_cor_ht <- function(cor_mat, method_label) {
  function() {
    draw(Heatmap(
      cor_mat, name = paste0(method_label, "\n(logFC)"),
      col = colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B")),
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(sprintf("%.2f", cor_mat[i, j]), x, y, gp = gpar(fontsize = 10))
      },
      cluster_rows = TRUE, cluster_columns = TRUE,
      column_title = paste0("Correlacion (", method_label, ") de logFC entre las 4 comparaciones\n(efecto de malignidad, niche x status)"),
      column_title_gp = gpar(fontsize = 10, fontface = "bold")
    ))
  }
}
save_heatmap_multi(draw_cor_ht(cor_mat_pearson, "Pearson"),
                    "figures_fibroblast_CAF/HEATMAP_butterfly_correlation_matrix_pearson",
                    width = 7, height = 6)
save_heatmap_multi(draw_cor_ht(cor_mat_spearman, "Spearman"),
                    "figures_fibroblast_CAF/HEATMAP_butterfly_correlation_matrix_spearman",
                    width = 7, height = 6)

message("\n============================================================")
message("LISTO:")
message("  TABLE_butterfly_<par>.csv  (", length(pairs), " archivos, uno por par)")
message("  TABLE_butterfly_correlation_summary.csv  (Pearson + Spearman)")
message("  figures_fibroblast_CAF/BUTTERFLY_<par>.*  (", length(pairs), " figuras, subtitulo con ambos coef.)")
message("  figures_fibroblast_CAF/HEATMAP_butterfly_correlation_matrix_pearson.*")
message("  figures_fibroblast_CAF/HEATMAP_butterfly_correlation_matrix_spearman.*")
message("============================================================")
