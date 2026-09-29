# =============================================================================
# BUTTERFLY PLOT ESTILIZADO -- Niche / Non Niche, con regiones sombreadas,
# cabeceras de color, y TOP 5 genes por region (mas alla de solo CAF)
# =============================================================================
# LOGICA de la seleccion "top 5 en la nube":
#   Para cada gen se calcula d = logFC_Y - logFC_X (distancia a la
#   diagonal). d > 0 = el gen responde MAS en el eje Y (Non Metastasis) --
#   region verde. d < 0 = el gen responde MAS en el eje X (Metastasis) --
#   region rosa. El top 5 de cada region (entre TODOS los genes, no solo
#   CAF) es simplemente los 5 valores mas extremos de d en cada direccion.
#   Se muestran en gris oscuro/azul, para distinguirlos de los genes CAF
#   (rojo, ya destacados de antes).
#
# X = logFC Malignant vs Normal, DENTRO de metastasis
# Y = logFC Malignant vs Normal, DENTRO de nonmetastasis
# (mismo par de comparaciones que los scripts 35/40, un panel por Niche y
# otro por Non Niche)

library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(grid)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 14, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

caf_genes <- c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM",
               "ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2",
               "IL6","CXCL12","CFD","LMNA","FAP","FN1")

N_TOP_GENERAL <- 5   # top N genes generales por region (fuera de CAF)

# =============================================================================
# FUNCION: construir UN panel (Niche o Non Niche)
# =============================================================================
prepare_butterfly_data <- function(path_meta, path_nonmeta, panel_label) {

  scoresX <- readRDS(path_meta)      # X: dentro de metastasis
  scoresY <- readRDS(path_nonmeta)   # Y: dentro de nonmetastasis

  df <- scoresX %>%
    dplyr::select(gene, logFC_X = limma_logFC, padj_X = limma_padj) %>%
    inner_join(scoresY %>% dplyr::select(gene, logFC_Y = limma_logFC, padj_Y = limma_padj), by = "gene") %>%
    mutate(
      is_caf = gene %in% caf_genes,
      d = logFC_Y - logFC_X   # >0 = "Non Metastasis"-leaning (verde) | <0 = "Metastasis"-leaning (rosa)
    )

  cor_test <- cor.test(df$logFC_X, df$logFC_Y, method = "pearson")

  # --- Top 5 generales por region (excluyendo genes ya CAF, para no duplicar
  #     etiquetas) -----------------------------------------------------------
  non_caf <- df %>% filter(!is_caf)
  top5_nonmeta <- non_caf %>% arrange(desc(d)) %>% head(N_TOP_GENERAL) %>% mutate(region = "Non Metastasis (top5)")
  top5_meta    <- non_caf %>% arrange(d)       %>% head(N_TOP_GENERAL) %>% mutate(region = "Metastasis (top5)")
  top5_general <- bind_rows(top5_nonmeta, top5_meta)

  write.csv(df, sprintf("TABLE_butterfly_styled_%s_all_genes.csv", panel_label), row.names = FALSE)
  write.csv(top5_general, sprintf("TABLE_butterfly_styled_%s_top5_general.csv", panel_label), row.names = FALSE)

  list(df = df, top5_general = top5_general, cor_test = cor_test, panel_label = panel_label)
}

draw_butterfly_panel <- function(prepared, lim) {
  df <- prepared$df
  top5_general <- prepared$top5_general
  cor_test <- prepared$cor_test

  # Triangulos sombreados: verde por encima de la diagonal (Non Metastasis),
  # rosa por debajo (Metastasis), dentro del cuadrante I y III
  triangle_green <- data.frame(x = c(0, lim, 0), y = c(0, lim, lim))
  triangle_pink  <- data.frame(x = c(0, lim, lim), y = c(0, lim, 0))
  triangle_green3 <- data.frame(x = c(0, -lim, 0), y = c(0, -lim, -lim))
  triangle_pink3  <- data.frame(x = c(0, -lim, -lim), y = c(0, -lim, 0))

  p <- ggplot(df, aes(x = logFC_X, y = logFC_Y)) +
    geom_polygon(data = triangle_green,  aes(x, y), fill = "#8FD9C4", alpha = 0.35, inherit.aes = FALSE) +
    geom_polygon(data = triangle_pink,   aes(x, y), fill = "#F4B3C2", alpha = 0.35, inherit.aes = FALSE) +
    geom_polygon(data = triangle_green3, aes(x, y), fill = "#8FD9C4", alpha = 0.35, inherit.aes = FALSE) +
    geom_polygon(data = triangle_pink3,  aes(x, y), fill = "#F4B3C2", alpha = 0.35, inherit.aes = FALSE) +
    geom_point(color = "grey85", size = 0.5, alpha = 0.6) +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey30", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black", linewidth = 0.6) +
    geom_point(data = top5_general, color = "#2C3E50", size = 2.2) +
    ggrepel::geom_text_repel(data = top5_general, aes(label = gene), color = "#2C3E50",
                              size = 3, fontface = "bold", max.overlaps = 20, segment.size = 0.3) +
    geom_point(data = df %>% filter(is_caf), color = "#E41A1C", size = 2.2) +
    ggrepel::geom_text_repel(data = df %>% filter(is_caf), aes(label = gene), color = "#E41A1C",
                              size = 3, max.overlaps = 20, segment.size = 0.3) +
    annotate("text", x = -lim * 0.75, y = -lim * 0.75, label = paste0("r = ", signif(cor_test$estimate, 3), "\n(Pearson)"),
              size = 3.2, hjust = 0.5) +
    coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    theme_classic(base_size = 11) +
    theme(plot.margin = margin(5, 5, 5, 5)) +
    labs(x = "logFC - Malignant vs Normal (metastasis)",
         y = "logFC - Malignant vs Normal (nonmetastasis)")

  list(plot = p, panel_label = prepared$panel_label, cor = cor_test$estimate)
}

# =============================================================================
# CONSTRUIR LOS 2 PANELES -- primero se preparan los datos de AMBOS, se
# calcula un limite de eje COMPARTIDO entre los dos, y luego se dibujan con
# ese mismo limite -- asi los dos paneles quedan en la MISMA escala y son
# directamente comparables visualmente
# =============================================================================
niche_data <- prepare_butterfly_data(
  "DE_results/scores_combined_niche_meta_malig_vs_normal.rds",
  "DE_results/scores_combined_niche_nonmeta_malig_vs_normal.rds",
  "Niche"
)
nonniche_data <- prepare_butterfly_data(
  "DE_results/scores_combined_nonniche_meta_malig_vs_normal.rds",
  "DE_results/scores_combined_nonniche_nonmeta_malig_vs_normal.rds",
  "NonNiche"
)

shared_lim <- max(
  abs(c(niche_data$df$logFC_X, niche_data$df$logFC_Y)),
  abs(c(nonniche_data$df$logFC_X, nonniche_data$df$logFC_Y)),
  na.rm = TRUE
) * 1.1
message("Limite de eje compartido (Niche y Non Niche): +/- ", round(shared_lim, 3))

niche_panel <- draw_butterfly_panel(niche_data, shared_lim)
nonniche_panel <- draw_butterfly_panel(nonniche_data, shared_lim)

# =============================================================================
# COMBINAR EN UNA FIGURA, con cabeceras de color (Niche / Non Niche arriba)
# via patchwork + plot_annotation
# =============================================================================
header_niche <- ggplot() + theme_void() +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "#E8A6A6") +
  annotate("text", x = 0.5, y = 0.5, label = "Niche", size = 5, fontface = "bold")
header_nonniche <- ggplot() + theme_void() +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "#B8C9E8") +
  annotate("text", x = 0.5, y = 0.5, label = "Non Niche", size = 5, fontface = "bold")

combined <- (header_niche + header_nonniche + plot_layout(widths = c(1, 1))) /
            (niche_panel$plot + nonniche_panel$plot + plot_layout(widths = c(1, 1))) +
  plot_layout(heights = c(0.08, 1)) +
  plot_annotation(
    title = "Butterfly plot: efecto de malignidad, metastasis vs nonmetastasis, por niche",
    caption = "Verde = genes que responden mas dentro de nonmetastasis | Rosa = mas dentro de metastasis | Rojo = genes CAF | Gris oscuro = top 5 general por region"
  )

save_plot_multi(combined, "figures_fibroblast_CAF/BUTTERFLY_styled_niche_nonniche_panel",
                 width = 14, height = 8)

message("\n============================================================")
message("LISTO:")
message("  TABLE_butterfly_styled_Niche_all_genes.csv / top5_general.csv")
message("  TABLE_butterfly_styled_NonNiche_all_genes.csv / top5_general.csv")
message("  figures_fibroblast_CAF/BUTTERFLY_styled_niche_nonniche_panel.pdf/.svg/.tiff")
message("============================================================")
