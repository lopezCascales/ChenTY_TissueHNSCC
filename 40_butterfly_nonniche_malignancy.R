# =============================================================================
# BUTTERFLY PLOT -- efecto de malignidad DENTRO DE NONNICHE, metastasis vs
# nonmetastasis
# =============================================================================
# Version de 35_butterfly_niche_malignancy.R, pero para Nonniche en vez de
# Niche:
#   X = nonniche_meta_malig_vs_normal      (Malignant vs Normal, DENTRO de
#                                            Nonniche + metastasis) -- script 37
#   Y = nonniche_nonmeta_malig_vs_normal   (Malignant vs Normal, DENTRO de
#                                            Nonniche + nonmetastasis) -- script 38

library(dplyr)
library(ggplot2)
library(ggrepel)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 10, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: cargar los 2 DE ya calculados (scripts 37 y 38)
# =============================================================================
path_meta    <- "DE_results/scores_combined_nonniche_meta_malig_vs_normal.rds"
path_nonmeta <- "DE_results/scores_combined_nonniche_nonmeta_malig_vs_normal.rds"

stopifnot("No se encuentra nonniche_meta_malig_vs_normal -- corre el script 37 primero" = file.exists(path_meta))
stopifnot("No se encuentra nonniche_nonmeta_malig_vs_normal -- corre el script 38 primero" = file.exists(path_nonmeta))

scoresX <- readRDS(path_meta)      # eje X: dentro de metastasis
scoresY <- readRDS(path_nonmeta)   # eje Y: dentro de nonmetastasis

# =============================================================================
# PASO 2: genes CAF a resaltar (mismos de siempre)
# =============================================================================
caf_genes <- c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM",
               "ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2",
               "IL6","CXCL12","CFD","LMNA","FAP","FN1")

# =============================================================================
# PASO 3: cruzar los 2 sets de resultados por gen
# =============================================================================
butterfly_df <- scoresX %>%
  dplyr::select(gene, logFC_X = limma_logFC, padj_X = limma_padj) %>%
  inner_join(scoresY %>% dplyr::select(gene, logFC_Y = limma_logFC, padj_Y = limma_padj), by = "gene") %>%
  mutate(
    is_caf = gene %in% caf_genes,
    sig_X = padj_X < 0.05,
    sig_Y = padj_Y < 0.05,
    quadrant = case_when(
      logFC_X > 0 & logFC_Y > 0 ~ "++ (sube en ambos: metastasis y nonmetastasis)",
      logFC_X < 0 & logFC_Y < 0 ~ "-- (baja en ambos: metastasis y nonmetastasis)",
      logFC_X > 0 & logFC_Y < 0 ~ "+- (discordante)",
      logFC_X < 0 & logFC_Y > 0 ~ "-+ (discordante)",
      TRUE ~ "0"
    )
  )
write.csv(butterfly_df, "TABLE_butterfly_nonniche_malignancy_meta_vs_nonmeta.csv", row.names = FALSE)

n_concordant  <- sum(butterfly_df$quadrant %in% c("++ (sube en ambos: metastasis y nonmetastasis)",
                                                    "-- (baja en ambos: metastasis y nonmetastasis)"))
n_discordant  <- sum(butterfly_df$quadrant %in% c("+- (discordante)", "-+ (discordante)"))
message("Genes concordantes (mismo efecto de malignidad en metastasis y nonmetastasis): ", n_concordant)
message("Genes discordantes (efecto de malignidad depende del estado metastasico): ", n_discordant)

cor_test <- cor.test(butterfly_df$logFC_X, butterfly_df$logFC_Y, method = "pearson")
message("Correlacion Pearson entre logFC (metastasis) y logFC (nonmetastasis): r = ",
        signif(cor_test$estimate, 3), ", p = ", signif(cor_test$p.value, 3))

# =============================================================================
# PASO 4: figura
# =============================================================================
p_butterfly <- ggplot(butterfly_df, aes(x = logFC_X, y = logFC_Y)) +
  geom_point(data = ~filter(.x, !is_caf), color = "grey80", size = 0.6, alpha = 0.5) +
  geom_point(data = ~filter(.x, is_caf), aes(color = quadrant), size = 2.2) +
  geom_text_repel(data = ~filter(.x, is_caf), aes(label = gene), size = 3,
                   max.overlaps = 20, segment.size = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.4, linetype = "dotted") +
  scale_color_brewer(palette = "Set1", name = "Cuadrante\n(genes CAF)") +
  theme_classic(base_size = 11) +
  labs(
    title = "Butterfly plot: efecto de malignidad DENTRO de Nonniche",
    subtitle = paste0("Genes CAF resaltados  |  r = ", signif(cor_test$estimate, 3),
                       " (Pearson, todos los genes)  |  Gris = resto de genes"),
    x = "logFC -- Malignant vs Normal (Nonniche + metastasis)",
    y = "logFC -- Malignant vs Normal (Nonniche + nonmetastasis)"
  )

save_ggplot_multi(p_butterfly, "figures_fibroblast_CAF/BUTTERFLY_nonniche_malignancy_meta_vs_nonmeta",
                   width = 10, height = 8)

message("\nDistribucion de genes CAF por cuadrante:")
print(table(butterfly_df$quadrant[butterfly_df$is_caf]))

message("\n============================================================")
message("LISTO:")
message("  TABLE_butterfly_nonniche_malignancy_meta_vs_nonmeta.csv")
message("  figures_fibroblast_CAF/BUTTERFLY_nonniche_malignancy_meta_vs_nonmeta.pdf/.svg/.tiff")
message("============================================================")
