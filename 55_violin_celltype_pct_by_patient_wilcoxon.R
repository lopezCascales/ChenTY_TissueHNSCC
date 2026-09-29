# =============================================================================
# VIOLIN + WILCOXON -- %% de cada celltype POR PACIENTE, metastasis vs
# nonmetastasis, Niche y Nonniche por separado
# =============================================================================
# LOGICA: en vez del conteo crudo de celulas (script 54) o el test a nivel
# de celula (scripts 31/51/52/53), aqui la unidad de analisis es el
# PACIENTE -- se calcula, para cada paciente y cada celltype, el %% de sus
# celulas (dentro de ese niche) que son de ese celltype. Cada punto del
# violin es UN paciente, no una celula. El test (Wilcoxon) compara esos
# porcentajes por paciente entre metastasis y nonmetastasis -- mismo
# principio que usamos para fibroblastos en los scripts 45/46 (la unidad
# de replicacion real es el paciente).
#
# Un celltype se incluye solo si tiene datos de al menos 2 pacientes en
# CADA grupo (metastasis y nonmetastasis) -- si no, Wilcoxon no se puede
# calcular de forma fiable.
#
# Requiere Immune_6samples_consensusCelltype.rds (del script 14).

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

immune <- readRDS("Immune_6samples_consensusCelltype.rds")   # ajusta ruta si hace falta

NICHE_COL    <- "sample"
STATUS_COL   <- "status"
CELLTYPE_COL <- "consensus_celltype"
SAMPLE_COL   <- "orig.ident"   # <-- CAMBIA a "batch" si es el identificador real de paciente
MIN_CELLS_PATIENT_NICHE <- 10  # minimo de celulas totales del paciente en ese niche, para que su %% sea fiable
MIN_PATIENTS_PER_GROUP  <- 2   # minimo de pacientes por grupo (metastasis/nonmetastasis) para incluir el celltype

EXCLUDE_CELLTYPES <- c("Monocyte14", "Monocyte16", "Bcell")
n_before <- ncol(immune)
immune <- subset(immune, cells = colnames(immune)[!(immune@meta.data[[CELLTYPE_COL]] %in% EXCLUDE_CELLTYPES)])
message("Celulas excluidas (", paste(EXCLUDE_CELLTYPES, collapse = ", "), "): ",
        n_before - ncol(immune), " / ", n_before)
message("Celulas restantes: ", ncol(immune), "\n")

dir.create("figures_immune_niche", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 14, height = 10, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

status_colors <- c("metastasis" = "#E41A1C", "nonmetastasis" = "#377EB8")

# =============================================================================
# FUNCION: violin + Wilcoxon, para UN niche (Niche o Nonniche), todos los
#          celltypes a la vez (facetado)
# =============================================================================
make_celltype_violin_panel <- function(meta, niche_value, file_suffix) {

  meta_sub <- meta %>% filter(.data[[NICHE_COL]] == niche_value)

  # --- %% de cada celltype, por paciente ------------------------------------
  patient_totals <- meta_sub %>% count(.data[[SAMPLE_COL]], name = "n_total_patient") %>%
    rename(sample_id = 1)

  pct_by_patient <- meta_sub %>%
    count(.data[[SAMPLE_COL]], .data[[STATUS_COL]], .data[[CELLTYPE_COL]]) %>%
    rename(sample_id = 1, status = 2, celltype = 3) %>%
    left_join(patient_totals, by = "sample_id") %>%
    filter(n_total_patient >= MIN_CELLS_PATIENT_NICHE) %>%
    mutate(pct = n / n_total_patient * 100)

  # --- Filtrar celltypes con muy pocos pacientes por grupo ------------------
  celltype_coverage <- pct_by_patient %>%
    group_by(celltype, status) %>%
    summarise(n_patients = n_distinct(sample_id), .groups = "drop") %>%
    pivot_wider(names_from = status, values_from = n_patients, values_fill = 0)

  status_cols <- setdiff(colnames(celltype_coverage), "celltype")
  celltype_coverage$keep <- apply(celltype_coverage[, status_cols, drop = FALSE], 1,
                                    function(x) all(x >= MIN_PATIENTS_PER_GROUP))

  message("\n=== ", niche_value, " -- cobertura de pacientes por celltype x status ===")
  print(celltype_coverage)

  celltypes_keep <- celltype_coverage$celltype[celltype_coverage$keep]
  message("Celltypes incluidos (>=", MIN_PATIENTS_PER_GROUP, " pacientes en cada grupo): ",
          length(celltypes_keep), " / ", nrow(celltype_coverage))

  plot_df <- pct_by_patient %>% filter(celltype %in% celltypes_keep)

  # --- Wilcoxon por celltype -------------------------------------------------
  wilcox_res <- lapply(celltypes_keep, function(ct) {
    x <- plot_df$pct[plot_df$celltype == ct & plot_df$status == "metastasis"]
    y <- plot_df$pct[plot_df$celltype == ct & plot_df$status == "nonmetastasis"]
    wt <- tryCatch(wilcox.test(x, y), error = function(e) list(p.value = NA_real_))
    data.frame(celltype = ct, n_metastasis = length(x), n_nonmetastasis = length(y), p_value = wt$p.value)
  })
  wilcox_res <- bind_rows(wilcox_res)
  wilcox_res$padj <- p.adjust(wilcox_res$p_value, method = "BH")
  wilcox_res$sig_stars <- case_when(
    is.na(wilcox_res$padj)  ~ "n/a",
    wilcox_res$padj < 0.001 ~ "***",
    wilcox_res$padj < 0.01  ~ "**",
    wilcox_res$padj < 0.05  ~ "*",
    TRUE ~ "ns"
  )
  write.csv(wilcox_res, paste0("TABLE_celltype_pct_by_patient_wilcoxon_", file_suffix, ".csv"), row.names = FALSE)
  write.csv(plot_df, paste0("TABLE_celltype_pct_by_patient_", file_suffix, ".csv"), row.names = FALSE)

  message("\nWilcoxon metastasis vs nonmetastasis, por celltype (", niche_value, "):")
  print(wilcox_res)

  # --- Figura facetada: un panel por celltype -------------------------------
  p <- ggplot(plot_df, aes(x = status, y = pct, fill = status)) +
    geom_violin(alpha = 0.6, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.25, outlier.shape = NA, fill = "white", alpha = 0.85,
                 linewidth = 0.3, fatten = 2) +
    geom_jitter(width = 0.1, size = 0.8, alpha = 0.6, color = "black") +
    facet_wrap(~celltype, scales = "free_y") +
    scale_fill_manual(values = status_colors) +
    stat_compare_means(method = "wilcox.test", label = "p.format", size = 3) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 9),
      strip.text = element_text(size = 9, face = "bold"),
      panel.grid.minor = element_blank()
    ) +
    labs(title = paste0("%% por paciente, por celltype -- ", niche_value),
         subtitle = paste0("Wilcoxon metastasis vs nonmetastasis  |  celltypes con <", MIN_PATIENTS_PER_GROUP,
                            " pacientes en algun grupo EXCLUIDOS"),
         x = NULL, y = "% of cells (por paciente)")

  n_facets <- length(celltypes_keep)
  n_col <- ceiling(sqrt(n_facets))
  n_row <- ceiling(n_facets / n_col)
  save_ggplot_multi(p, paste0("figures_immune_niche/VIOLIN_celltype_pct_by_patient_", file_suffix),
                     width = max(10, n_col * 3), height = max(8, n_row * 3))

  wilcox_res
}

# =============================================================================
# LOS 2 PANELES: Niche y Nonniche
# =============================================================================
meta <- immune@meta.data

res_niche    <- make_celltype_violin_panel(meta, "Niche",    "niche")
res_nonniche <- make_celltype_violin_panel(meta, "Nonniche", "nonniche")

message("\n============================================================")
message("LISTO:")
message("  TABLE_celltype_pct_by_patient_niche.csv / _wilcoxon_niche.csv")
message("  TABLE_celltype_pct_by_patient_nonniche.csv / _wilcoxon_nonniche.csv")
message("  figures_immune_niche/VIOLIN_celltype_pct_by_patient_niche.pdf/.svg/.tiff")
message("  figures_immune_niche/VIOLIN_celltype_pct_by_patient_nonniche.pdf/.svg/.tiff")
message("============================================================")
