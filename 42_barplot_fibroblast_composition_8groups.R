# =============================================================================
# BARPLOT -- %% Fibroblastos, LOS 8 GRUPOS JUNTOS (niche x status x malignancy)
# =============================================================================
# Version de los barplots de composicion de fibroblastos de los scripts
# 33/34/37/38 (que mostraban solo 2 grupos cada uno), aqui con los 8 juntos
# en una sola figura para comparar de un vistazo.
#
# Estadistica: test de Fisher exacto GLOBAL sobre la tabla 2x8 completa
# (fibroblasto si/no x los 8 grupos) para significancia global, MAS un
# test de Fisher exacto pairwise de cada grupo contra una referencia fija
# (Nonniche - nonmetastasis - Normal, el grupo mas "basal"), BH-corregido.

library(Seurat)
library(dplyr)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"
REF_GROUP     <- "Nonniche - nonmetastasis - Normal"

tumor@meta.data$niche_status_malig <- paste0(
  as.character(tumor@meta.data[[NICHE_COL]]), " - ",
  as.character(tumor@meta.data[[STATUS_COL]]), " - ",
  as.character(tumor@meta.data[[MALIGNANT_COL]])
)

group8_levels <- c(
  "Niche - metastasis - Malignant",    "Niche - metastasis - Normal",
  "Niche - nonmetastasis - Malignant", "Niche - nonmetastasis - Normal",
  "Nonniche - metastasis - Malignant", "Nonniche - metastasis - Normal",
  "Nonniche - nonmetastasis - Malignant", "Nonniche - nonmetastasis - Normal"
)
group8_levels <- group8_levels[group8_levels %in% unique(tumor@meta.data$niche_status_malig)]
tumor@meta.data$niche_status_malig <- factor(tumor@meta.data$niche_status_malig, levels = group8_levels)

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 10, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: composicion de Fibroblastos por grupo
# =============================================================================
comp_tab <- tumor@meta.data %>%
  count(niche_status_malig, .data[[CELLTYPE_COL]]) %>%
  group_by(niche_status_malig) %>%
  mutate(pct = n / sum(n) * 100, n_total = sum(n)) %>%
  ungroup() %>%
  rename(celltype = 2)

fibro_comp <- comp_tab %>% filter(celltype == "Fibroblasts") %>%
  right_join(data.frame(niche_status_malig = factor(group8_levels, levels = group8_levels)),
             by = "niche_status_malig") %>%
  mutate(n = ifelse(is.na(n), 0, n), pct = ifelse(is.na(pct), 0, pct))
fibro_comp$n_total[is.na(fibro_comp$n_total)] <- table(tumor@meta.data$niche_status_malig)[
  as.character(fibro_comp$niche_status_malig[is.na(fibro_comp$n_total)])]

write.csv(fibro_comp, "TABLE_fibroblast_composition_8groups.csv", row.names = FALSE)
message("%% de Fibroblastos por grupo:")
print(fibro_comp %>% dplyr::select(niche_status_malig, n, n_total, pct))

# =============================================================================
# PASO 2: test global (Fisher exacto sobre tabla 2x8) + pairwise vs REF_GROUP
# =============================================================================
tab_2x8 <- rbind(fibroblast = fibro_comp$n, other = fibro_comp$n_total - fibro_comp$n)
colnames(tab_2x8) <- as.character(fibro_comp$niche_status_malig)

ft_global <- fisher.test(tab_2x8, simulate.p.value = TRUE, B = 10000)
message("\nFisher exacto GLOBAL (8 grupos, simulado): p = ", signif(ft_global$p.value, 4))

pairwise_res <- lapply(setdiff(group8_levels, REF_GROUP), function(g) {
  n_g   <- fibro_comp$n[fibro_comp$niche_status_malig == g]
  tot_g <- fibro_comp$n_total[fibro_comp$niche_status_malig == g]
  n_ref   <- fibro_comp$n[fibro_comp$niche_status_malig == REF_GROUP]
  tot_ref <- fibro_comp$n_total[fibro_comp$niche_status_malig == REF_GROUP]
  tab <- matrix(c(n_g, tot_g - n_g, n_ref, tot_ref - n_ref), nrow = 2, byrow = TRUE)
  ft <- fisher.test(tab)
  data.frame(group = g, p_value = ft$p.value)
})
pairwise_res <- bind_rows(pairwise_res)
pairwise_res$padj <- p.adjust(pairwise_res$p_value, method = "BH")
pairwise_res$sig_stars <- case_when(
  pairwise_res$padj < 0.001 ~ "***", pairwise_res$padj < 0.01 ~ "**",
  pairwise_res$padj < 0.05  ~ "*",   TRUE ~ "ns"
)
write.csv(pairwise_res, "TABLE_fibroblast_composition_8groups_pairwise_vs_reference.csv", row.names = FALSE)
message("\nFisher exacto pairwise vs referencia (", REF_GROUP, "):")
print(pairwise_res)

fibro_comp <- fibro_comp %>%
  left_join(pairwise_res %>% dplyr::select(group, sig_stars),
            by = c("niche_status_malig" = "group")) %>%
  mutate(sig_stars = ifelse(is.na(sig_stars), "ref", sig_stars))

# =============================================================================
# PASO 3: figura -- 8 barras, coloreadas por malignidad, con niche/status
#         indicados en el eje
# =============================================================================
fibro_comp <- fibro_comp %>%
  mutate(malignancy = ifelse(grepl("Malignant$", niche_status_malig), "Malignant", "Normal"))

p_comp <- ggplot(fibro_comp, aes(x = niche_status_malig, y = pct, fill = malignancy)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d/%d)\n%s", pct, n, n_total, sig_stars)),
             vjust = -0.15, size = 2.6) +
  scale_fill_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#377EB8")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
  labs(title = "%% de Fibroblastos -- los 8 grupos (niche x status x malignancy)",
       subtitle = paste0("Fisher exacto global (8 grupos, simulado) p = ", signif(ft_global$p.value, 3),
                          "  |  asteriscos = vs ", REF_GROUP, " (Fisher, BH)"),
       x = NULL, y = "% of cells", fill = NULL) +
  ylim(0, max(fibro_comp$pct) * 1.35)

save_ggplot_multi(p_comp, "figures_fibroblast_CAF/BARPLOT_fibroblast_composition_8groups",
                   width = 11, height = 7)

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_composition_8groups.csv")
message("  TABLE_fibroblast_composition_8groups_pairwise_vs_reference.csv")
message("  figures_fibroblast_CAF/BARPLOT_fibroblast_composition_8groups.pdf/.svg/.tiff")
message("============================================================")
