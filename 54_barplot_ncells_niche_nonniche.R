# =============================================================================
# BARPLOT -- NUMERO de celulas (no %%) por celltype, metastasis vs
# nonmetastasis, Niche y Non Niche por separado
# =============================================================================
# Mismo criterio de exclusion que los scripts 31/51/52/53: un celltype se
# excluye si tiene <5 celulas en CUALQUIERA de los 2 grupos comparados
# (metastasis / nonmetastasis), DENTRO del niche correspondiente.
#
# Diferencia clave con los dotplots anteriores: aqui NO se calcula ningun
# test estadistico ni porcentaje -- es simplemente el conteo crudo de
# celulas por celltype, una barra para metastasis y otra para
# nonmetastasis, para ver de un vistazo el tamano real de cada grupo.
#
# Requiere Immune_6samples_consensusCelltype.rds (del script 14).

library(Seurat)
library(dplyr)
library(tidyr)
library(forcats)
library(ggplot2)
library(svglite)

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

dir.create("figures_immune_niche", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

status_colors <- c("metastasis" = "#E41A1C", "nonmetastasis" = "#377EB8")

# =============================================================================
# FUNCION: barplot de N celulas por celltype, metastasis vs nonmetastasis,
#          DENTRO de un niche concreto (Niche o Nonniche)
# =============================================================================
make_ncells_barplot <- function(meta, niche_value, file_suffix) {

  meta_sub <- meta %>% filter(.data[[NICHE_COL]] == niche_value)

  counts_tab <- meta_sub %>%
    count(.data[[CELLTYPE_COL]], .data[[STATUS_COL]]) %>%
    rename(celltype = 1, status = 2) %>%
    pivot_wider(names_from = status, values_from = n, values_fill = 0)

  status_cols <- setdiff(colnames(counts_tab), "celltype")

  # --- FILTRO: excluir celltypes con <MIN_CELLS en cualquiera de los 2 grupos
  counts_tab$keep <- apply(counts_tab[, status_cols, drop = FALSE], 1, function(x) all(x >= MIN_CELLS))
  excluded <- counts_tab %>% filter(!keep)
  included <- counts_tab %>% filter(keep)

  message("\n=== ", niche_value, " ===")
  message("Celltypes EXCLUIDOS (<", MIN_CELLS, " celulas en algun grupo):")
  print(excluded %>% dplyr::select(celltype, all_of(status_cols)))
  message("Celltypes incluidos: ", nrow(included), " / ", nrow(counts_tab))

  write.csv(counts_tab %>% dplyr::select(-keep), paste0("TABLE_ncells_", file_suffix, "_all.csv"), row.names = FALSE)
  write.csv(included %>% dplyr::select(-keep), paste0("TABLE_ncells_", file_suffix, "_included.csv"), row.names = FALSE)

  plot_df <- included %>%
    dplyr::select(-keep) %>%
    pivot_longer(all_of(status_cols), names_to = "status", values_to = "n_cells") %>%
    mutate(celltype = fct_reorder(celltype, n_cells, .fun = max, .desc = TRUE))

  p <- ggplot(plot_df, aes(x = celltype, y = n_cells, fill = status)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    geom_text(aes(label = n_cells), position = position_dodge(0.8), vjust = -0.3, size = 3) +
    scale_fill_manual(values = status_colors, name = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "top") +
    labs(title = paste0("Numero de celulas por celltype -- ", niche_value),
         subtitle = paste0("Celltypes con <", MIN_CELLS, " celulas en algun grupo EXCLUIDOS  |  n=",
                            nrow(included), " celltypes mostrados"),
         x = NULL, y = "N cells")

  save_ggplot_multi(p, paste0("figures_immune_niche/BARPLOT_ncells_", file_suffix),
                     width = max(9, 0.5 * nrow(included) + 2), height = 6)

  included
}

# =============================================================================
# LOS 2 PLOTS: Niche y Non Niche por separado
# =============================================================================
meta <- immune@meta.data

res_niche    <- make_ncells_barplot(meta, "Niche",    "niche_metastasis_vs_nonmetastasis")
res_nonniche <- make_ncells_barplot(meta, "Nonniche", "nonniche_metastasis_vs_nonmetastasis")

message("\n============================================================")
message("LISTO:")
message("  TABLE_ncells_niche_metastasis_vs_nonmetastasis_all.csv / _included.csv")
message("  TABLE_ncells_nonniche_metastasis_vs_nonmetastasis_all.csv / _included.csv")
message("  figures_immune_niche/BARPLOT_ncells_niche_metastasis_vs_nonmetastasis.pdf/.svg/.tiff")
message("  figures_immune_niche/BARPLOT_ncells_nonniche_metastasis_vs_nonmetastasis.pdf/.svg/.tiff")
message("============================================================")
