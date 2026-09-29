# =============================================================================
# DOTPLOT DE COMPOSICION -- Niche-metastasis vs Nonniche-metastasis
# =============================================================================
# Misma metodologia que los scripts 31/51 (Fisher exacto, excluyendo
# celltypes con <5 celulas en AMBOS grupos). Esta comparacion en concreto
# ("efecto niche, dentro de metastasis") ya la genera el script 31 original
# como su segundo dotplot -- este script la aisla por separado, por si la
# necesitas suelta sin correr todo el 31.
#
# Requiere Immune_6samples_consensusCelltype.rds (del script 14).

library(Seurat)
library(dplyr)
library(ggplot2)
library(svglite)
library(forcats)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

immune <- readRDS("Immune_6samples_consensusCelltype.rds")   # ajusta ruta si hace falta

NICHE_COL    <- "sample"
STATUS_COL   <- "status"
CELLTYPE_COL <- "consensus_celltype"
MIN_CELLS    <- 5

EXCLUDE_CELLTYPES <- c("Monocyte14", "Monocyte16", "Bcell")
n_before <- ncol(immune)
immune <- subset(immune, cells = colnames(immune)[!(immune@meta.data[[CELLTYPE_COL]] %in% EXCLUDE_CELLTYPES)])
message("Celulas excluidas (", paste(EXCLUDE_CELLTYPES, collapse = ", "), "): ",
        n_before - ncol(immune), " / ", n_before)
message("Celulas restantes: ", ncol(immune), "\n")

immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))

dir.create("figures_immune_niche", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# FUNCION: dotplot de composicion, identica a los scripts 31/51
# =============================================================================
make_composition_dotplot <- function(meta, group1, group2, title_suffix, file_suffix) {

  meta_sub <- meta %>% filter(niche_group %in% c(group1, group2))

  n_group1 <- sum(meta_sub$niche_group == group1)
  n_group2 <- sum(meta_sub$niche_group == group2)

  celltype_counts <- meta_sub %>%
    count(.data[[CELLTYPE_COL]], niche_group) %>%
    tidyr::pivot_wider(names_from = niche_group, values_from = n, values_fill = 0)

  celltype_counts$keep <- celltype_counts[[group1]] >= MIN_CELLS & celltype_counts[[group2]] >= MIN_CELLS
  excluded <- celltype_counts %>% filter(!keep)
  included <- celltype_counts %>% filter(keep)

  message("\n=== ", title_suffix, " ===")
  message("Celltypes EXCLUIDOS (<", MIN_CELLS, " celulas en algun grupo):")
  print(excluded %>% dplyr::select(1, all_of(c(group1, group2))))
  message("Celltypes incluidos: ", nrow(included), " / ", nrow(celltype_counts))

  celltypes_keep <- included[[CELLTYPE_COL]]

  comp_test <- lapply(celltypes_keep, function(ct) {
    n1_ct <- celltype_counts[[group1]][celltype_counts[[CELLTYPE_COL]] == ct]
    n2_ct <- celltype_counts[[group2]][celltype_counts[[CELLTYPE_COL]] == ct]

    pct1 <- n1_ct / n_group1 * 100
    pct2 <- n2_ct / n_group2 * 100
    diff <- pct1 - pct2

    tab_2x2 <- matrix(c(n1_ct, n_group1 - n1_ct,
                         n2_ct, n_group2 - n2_ct),
                       nrow = 2, byrow = TRUE)
    ft <- tryCatch(fisher.test(tab_2x2), error = function(e) list(p.value = NA_real_))

    data.frame(celltype = ct, n_group1 = n1_ct, n_group2 = n2_ct,
               pct_group1 = pct1, pct_group2 = pct2,
               diff_group1_minus_group2 = diff,
               direction = ifelse(diff > 0, paste0("Higher_", group1), paste0("Higher_", group2)),
               p_value = ft$p.value)
  })
  comp_test <- bind_rows(comp_test)
  comp_test$padj <- p.adjust(comp_test$p_value, method = "BH")
  comp_test$sig_stars <- case_when(
    comp_test$padj < 0.001 ~ "***", comp_test$padj < 0.01 ~ "**",
    comp_test$padj < 0.05  ~ "*",   TRUE ~ "ns"
  )

  write.csv(comp_test, paste0("TABLE_composition_dotplot_", file_suffix, ".csv"), row.names = FALSE)

  df_plot <- comp_test %>%
    mutate(celltype = fct_reorder(celltype, diff_group1_minus_group2),
           sig = padj < 0.05)

  p <- ggplot(df_plot, aes(x = diff_group1_minus_group2, y = celltype,
                            color = direction, size = -log10(padj + 1e-10), shape = sig)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_point(alpha = 0.85) +
    geom_text(aes(label = sig_stars,
                  x = diff_group1_minus_group2 + ifelse(diff_group1_minus_group2 > 0, 0.5, -0.5)),
              size = 3.5, color = "grey20",
              hjust = ifelse(df_plot$diff_group1_minus_group2 > 0, 0, 1)) +
    scale_size_continuous(range = c(2, 8), name = "-log10(padj)") +
    scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), name = "padj<0.05") +
    theme_classic(base_size = 11) +
    labs(title = paste0("Cell type composition -- ", title_suffix),
         subtitle = paste0("Test exacto de Fisher (con conteos reales completos)  |  Celltypes con <", MIN_CELLS,
                            " celulas en algun grupo EXCLUIDOS  |  n=",
                            nrow(included), " celltypes mostrados"),
         x = paste0("Diferencia de %% (", group1, " - ", group2, ")"), y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 12))

  save_ggplot_multi(p, paste0("figures_immune_niche/DOTPLOT_composition_", file_suffix),
                     width = 9, height = max(5, 0.3 * nrow(included) + 2))

  comp_test
}

# =============================================================================
# LA COMPARACION: Niche-metastasis vs Nonniche-metastasis (efecto niche,
# DENTRO de metastasis)
# =============================================================================
meta <- immune@meta.data

res_niche_vs_nonniche_meta <- make_composition_dotplot(
  meta, "Niche - metastasis", "Nonniche - metastasis",
  "efecto niche, dentro de metastasis",
  "niche_meta_vs_nonniche_meta"
)

message("\n============================================================")
message("LISTO:")
message("  TABLE_composition_dotplot_niche_meta_vs_nonniche_meta.csv")
message("  figures_immune_niche/DOTPLOT_composition_niche_meta_vs_nonniche_meta.pdf/.svg/.tiff")
message("============================================================")
