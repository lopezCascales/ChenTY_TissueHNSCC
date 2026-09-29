# =============================================================================
# COMPARACION CRUZADA: composicion TUMOR vs IMMUNE, por muestra y por status
# =============================================================================
# Requiere haber corrido antes:
#   06_tumor_celltyping_general_and_status_comparison.R  -> Tumor_6samples_multiAnnotated.rds
#   03_immune_annotation_azimuth_celltypist_singleR.R    -> Immune_6samples_multiAnnotated.rds

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

tumor  <- readRDS("Tumor_6samples_multiAnnotated.rds")
immune <- readRDS("Immune_6samples_multiAnnotated.rds")

SAMPLE_COL <- "orig.ident"      # columna de muestra/paciente (X167, etc.) -- ajusta si difiere
GROUP_COL  <- "status"

dir.create("figures_tumor_vs_immune", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 8, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# -----------------------------------------------------------------------
# 1. Fraccion de celulas malignas por muestra (tumor) -- si tienes
#    scMalignantFinder ya incorporado
# -----------------------------------------------------------------------
if ("scMalignantFinder_prediction" %in% colnames(tumor@meta.data)) {
  malignant_frac <- tumor@meta.data %>%
    group_by(.data[[SAMPLE_COL]], .data[[GROUP_COL]]) %>%
    summarise(pct_malignant = mean(scMalignantFinder_prediction == "Malignant") * 100,
              n_cells_tumor = n(), .groups = "drop") %>%
    rename(sample = 1, status = 2)

  write.csv(malignant_frac, "TABLE_malignant_fraction_by_sample.csv", row.names = FALSE)

  p_mal <- ggplot(malignant_frac, aes(x = reorder(sample, pct_malignant), y = pct_malignant,
                                       fill = status)) +
    geom_col() +
    scale_fill_manual(values = c("metastasis" = "#E41A1C", "nonmetastasis" = "#377EB8")) +
    coord_flip() +
    theme_classic(base_size = 11) +
    labs(title = "% celulas malignas por muestra (scMalignantFinder)",
         x = NULL, y = "% Malignant")
  save_ggplot_multi(p_mal, "figures_tumor_vs_immune/BARPLOT_malignant_fraction_by_sample",
                     width = 7, height = 5)
} else {
  message("scMalignantFinder_prediction no esta en tumor@meta.data -- salto ese bloque.")
}

# -----------------------------------------------------------------------
# 2. Composicion inmune (15 celltypes) por muestra
# -----------------------------------------------------------------------
IMMUNE_CELLTYPE_COL <- "celltype_new_15types"

immune_comp <- immune@meta.data %>%
  count(.data[[SAMPLE_COL]], .data[[GROUP_COL]], .data[[IMMUNE_CELLTYPE_COL]]) %>%
  rename(sample = 1, status = 2, celltype = 3) %>%
  group_by(sample) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

write.csv(immune_comp, "TABLE_immune_composition_by_sample.csv", row.names = FALSE)

p_immune_comp <- ggplot(immune_comp, aes(x = sample, y = pct, fill = celltype)) +
  geom_col(position = "stack", width = 0.7) +
  facet_grid(~status, scales = "free_x", space = "free_x") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.text = element_text(size = 7)) +
  labs(title = "Immune cell composition by sample", x = NULL, y = "% of immune cells",
       fill = "Cell type")
save_ggplot_multi(p_immune_comp, "figures_tumor_vs_immune/BARPLOT_immune_composition_by_sample",
                   width = 11, height = 6)

# -----------------------------------------------------------------------
# 3. Correlacion: fraccion de celulas malignas (tumor) vs proporcion de
#    cada celltype inmune, a nivel de muestra
# -----------------------------------------------------------------------
if (exists("malignant_frac")) {
  immune_wide <- immune_comp %>%
    dplyr::select(sample, celltype, pct) %>%
    pivot_wider(names_from = celltype, values_from = pct, values_fill = 0)

  merged_corr <- malignant_frac %>%
    dplyr::select(sample, status, pct_malignant) %>%
    inner_join(immune_wide, by = "sample")

  write.csv(merged_corr, "TABLE_malignant_vs_immune_composition_by_sample.csv",
            row.names = FALSE)

  celltype_cols <- setdiff(colnames(immune_wide), "sample")
  cor_results <- lapply(celltype_cols, function(ct) {
    if (sd(merged_corr[[ct]], na.rm = TRUE) == 0) return(NULL)
    ct_test <- suppressWarnings(cor.test(merged_corr$pct_malignant, merged_corr[[ct]],
                                          method = "spearman"))
    data.frame(celltype = ct, rho = unname(ct_test$estimate), p_value = ct_test$p.value)
  }) %>% bind_rows() %>% arrange(p_value)

  write.csv(cor_results, "TABLE_malignant_vs_immune_correlation.csv", row.names = FALSE)

  p_cor <- ggplot(cor_results, aes(x = reorder(celltype, rho), y = rho,
                                    fill = p_value < 0.05)) +
    geom_col() +
    scale_fill_manual(values = c("TRUE" = "#D94801", "FALSE" = "grey70"),
                       name = "p < 0.05") +
    coord_flip() +
    theme_classic(base_size = 11) +
    labs(title = "Correlacion (Spearman): %% celulas malignas vs %% cada celltype inmune",
         subtitle = "A nivel de muestra (n = 6)",
         x = NULL, y = "rho")
  save_ggplot_multi(p_cor, "figures_tumor_vs_immune/BARPLOT_malignant_immune_correlation",
                     width = 8, height = 7)

  message("\nCorrelaciones mas fuertes (top 5 por p-valor):")
  print(head(cor_results, 5))
}

message("\nListo. Archivos generados en ./ y ./figures_tumor_vs_immune/ ",
        "(.pdf + .svg + .tiff)")
