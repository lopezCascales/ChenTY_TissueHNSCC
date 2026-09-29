# =============================================================================
# TUMOR CELLTYPING -- SingleR (HPCA + Blueprint) + scMalignantFinder
# + comparacion metastasis vs nonmetastasis
# =============================================================================
# NOTA IMPORTANTE: a diferencia del objeto immune, aqui NO se usan
# Azimuth/CellTypist porque ninguno de los dos tiene actualmente una
# referencia/modelo dedicado a mucosa escamosa de cabeza y cuello / HNSCC
# en su catalogo oficial (Azimuth: pbmcref, bonemarrowref, fetusref,
# heartref, humancortexref, kidneyref, lungref, pancreasref, tonsilref,
# adiposeref -- nada de HNSCC; CellTypist: modelos inmunes, pulmon,
# intestino, fetal -- tampoco). Forzarlos con una referencia no
# relacionada (p.ej. pbmcref) daria etiquetas de baja confianza sin
# sentido biologico. Por eso aqui el "trio" de metodos para el tumor es:
# SingleR+HPCA, SingleR+Blueprint (ambas referencias generales que si
# incluyen tipos epiteliales), y scMalignantFinder (que es pan-cancer,
# entrenado across multiples tipos de tumor, y por tanto aplica bien a
# HNSCC sin ajustes especificos de tejido).

library(Seurat)
library(SingleR)
library(celldex)
library(SingleCellExperiment)
library(dplyr)
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(tidyr)
library(tibble)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

tumor <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
DefaultAssay(tumor) <- "RNA"

CELLTYPE_COL <- "singleRlabels_main"   # tu anotacion de referencia real
                                        # (alternativa: "singleRlabels_fine";
                                        # "CelltypeBEDB" NO existe como columna --
                                        # ese nombre solo estaba en el nombre del
                                        # archivo .rds, no en los metadatos)
GROUP_COL    <- "status"         # metastasis / nonmetastasis

# Si ya corriste 02_run_scMalignantFinder.py, trae de vuelta el resultado:
if (file.exists("scMalignantFinder_results.csv")) {
  mal <- read.csv("scMalignantFinder_results.csv", row.names = 1)
  tumor <- AddMetaData(tumor, mal)
} else {
  message("scMalignantFinder_results.csv no encontrado -- corre 01+02 primero ",
          "si quieres incluir esa prediccion en la comparacion.")
}

# -----------------------------------------------------------------------
# A) SingleR + HPCA
# -----------------------------------------------------------------------
sce <- as.SingleCellExperiment(tumor)

ref_hpca      <- celldex::HumanPrimaryCellAtlasData()
ref_blueprint <- celldex::BlueprintEncodeData()

pred_hpca      <- SingleR(test = sce, ref = ref_hpca,      labels = ref_hpca$label.main)
pred_blueprint <- SingleR(test = sce, ref = ref_blueprint, labels = ref_blueprint$label.main)

tumor$singleR_hpca_new      <- pred_hpca$labels
tumor$singleR_blueprint_new <- pred_blueprint$labels

# -----------------------------------------------------------------------
# B) Tabla comparativa: referencia + SingleR (HPCA/Blueprint) + scMalignantFinder
# -----------------------------------------------------------------------
comp_cols <- c(CELLTYPE_COL, "singleR_hpca_new", "singleR_blueprint_new",
               "scMalignantFinder_prediction")
comp_cols <- comp_cols[comp_cols %in% colnames(tumor@meta.data)]

comp <- tumor@meta.data[, c(comp_cols, GROUP_COL)]
write.csv(comp, "TABLE_tumor_celltyping_comparison.csv")

dir.create("annotation_agreement_tables_tumor", showWarnings = FALSE)
pairs <- combn(comp_cols, 2, simplify = FALSE)
for (pair in pairs) {
  tab <- table(comp[[pair[1]]], comp[[pair[2]]])
  fn  <- sprintf("annotation_agreement_tables_tumor/TABLE_agreement_%s_vs_%s.csv",
                 pair[1], pair[2])
  write.csv(tab, fn)
}

# -----------------------------------------------------------------------
# C) Composicion celular: metastasis vs nonmetastasis, para cada metodo
# -----------------------------------------------------------------------
dir.create("figures_tumor_celltyping", showWarnings = FALSE)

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

comp_status_prop <- lapply(comp_cols, function(cc) {
  comp %>%
    mutate(.status_tmp = as.character(.data[[GROUP_COL]]),
           .label_tmp  = as.character(.data[[cc]])) %>%
    count(.status_tmp, .label_tmp) %>%
    group_by(.status_tmp) %>%
    mutate(pct = n / sum(n) * 100, method = cc) %>%
    rename(status = .status_tmp, label = .label_tmp)
}) %>% bind_rows()

write.csv(comp_status_prop, "TABLE_tumor_composition_by_status.csv", row.names = FALSE)

for (cc in comp_cols) {
  df <- comp_status_prop %>% filter(method == cc)
  p_comp <- ggplot(df, aes(x = status, y = pct, fill = label)) +
    geom_col(position = "stack", width = 0.6, color = "white", linewidth = 0.2) +
    theme_classic(base_size = 11) +
    theme(legend.position = "right", legend.text = element_text(size = 7)) +
    labs(title = paste0("Tumor composition -- ", cc, " -- metastasis vs nonmetastasis"),
         x = NULL, y = "% of cells", fill = "Cell type / class")
  save_ggplot_multi(p_comp,
    sprintf("figures_tumor_celltyping/BARPLOT_composition_%s_by_status", cc),
    width = 6, height = 6)
}

# -----------------------------------------------------------------------
# D) Heatmap de acuerdo por pares entre metodos (tumor)
# -----------------------------------------------------------------------
all_methods <- comp_cols
agree_mat <- matrix(NA_real_, nrow = length(all_methods), ncol = length(all_methods),
                     dimnames = list(all_methods, all_methods))
for (i in all_methods) for (j in all_methods) {
  agree_mat[i, j] <- mean(as.character(comp[[i]]) == as.character(comp[[j]]),
                           na.rm = TRUE) * 100
}
draw_agree_ht <- function() {
  draw(Heatmap(agree_mat, name = "% agreement",
               col = colorRamp2(c(0, 50, 100), c("#377EB8", "white", "#E41A1C")),
               cell_fun = function(j, i, x, y, width, height, fill)
                 grid.text(sprintf("%.0f", agree_mat[i, j]), x, y, gp = gpar(fontsize = 9)),
               column_title = "Pairwise %% agreement -- tumor celltyping methods",
               column_title_gp = gpar(fontsize = 12, fontface = "bold")))
}
save_heatmap_multi(draw_agree_ht,
                    "figures_tumor_celltyping/HEATMAP_pairwise_agreement_tumor",
                    width = 8, height = 7)

saveRDS(tumor, "Tumor_6samples_multiAnnotated.rds")
message("\nListo. Archivos generados:")
message("  TABLE_tumor_celltyping_comparison.csv")
message("  TABLE_tumor_composition_by_status.csv")
message("  annotation_agreement_tables_tumor/")
message("  figures_tumor_celltyping/  (.pdf + .svg + .tiff)")
message("  Tumor_6samples_multiAnnotated.rds")

# =============================================================================
# E) DESGLOSE MALIGNANT vs NON-MALIGNANT (scMalignantFinder)
# =============================================================================
MALIGNANT_COL <- "scMalignantFinder_prediction"   # "Malignant" / "Normal"

if (MALIGNANT_COL %in% colnames(tumor@meta.data)) {

  comp_mal <- tumor@meta.data[, c(comp_cols, GROUP_COL, MALIGNANT_COL)]

  # --- E1) Composicion de cada metodo por malignant/normal -----------------
  comp_malignancy_prop <- lapply(comp_cols, function(cc) {
    comp_mal %>%
      mutate(.mal_tmp   = as.character(.data[[MALIGNANT_COL]]),
             .label_tmp = as.character(.data[[cc]])) %>%
      count(.mal_tmp, .label_tmp) %>%
      group_by(.mal_tmp) %>%
      mutate(pct = n / sum(n) * 100, method = cc) %>%
      rename(malignancy = .mal_tmp, label = .label_tmp)
  }) %>% bind_rows()

  write.csv(comp_malignancy_prop, "TABLE_tumor_composition_by_malignancy.csv",
            row.names = FALSE)

  for (cc in comp_cols) {
    if (cc == MALIGNANT_COL) next
    df <- comp_malignancy_prop %>% filter(method == cc)
    p_mal_comp <- ggplot(df, aes(x = malignancy, y = pct, fill = label)) +
      geom_col(position = "stack", width = 0.6, color = "white", linewidth = 0.2) +
      theme_classic(base_size = 11) +
      theme(legend.position = "right", legend.text = element_text(size = 7)) +
      labs(title = paste0("Tumor composition -- ", cc, " -- Malignant vs Normal"),
           x = NULL, y = "% of cells", fill = "Cell type / class")
    save_ggplot_multi(p_mal_comp,
      sprintf("figures_tumor_celltyping/BARPLOT_composition_%s_by_malignancy", cc),
      width = 6, height = 6)
  }

  # --- E1b) Tabla POR CELULA (no agregada): que celula esta en que grupo ---
  cells_by_group <- tumor@meta.data %>%
    dplyr::select(all_of(unique(c(comp_cols, GROUP_COL, MALIGNANT_COL)))) %>%
    tibble::rownames_to_column("cell_barcode") %>%
    mutate(group4 = paste0(as.character(.data[[MALIGNANT_COL]]), " - ",
                            as.character(.data[[GROUP_COL]])))

  write.csv(cells_by_group, "TABLE_tumor_cells_by_group.csv", row.names = FALSE)
  message("\nTabla por celula (que celula esta en que grupo) guardada:")
  message("  TABLE_tumor_cells_by_group.csv  (", nrow(cells_by_group), " celulas)")

  # --- E1c) Un CSV separado por cada uno de los 4 grupos, solo barcodes ---
  dir.create("cell_lists_by_group", showWarnings = FALSE)
  for (g in unique(cells_by_group$group4)) {
    barcodes_g <- cells_by_group %>% filter(group4 == g) %>% pull(cell_barcode)
    fn <- file.path("cell_lists_by_group",
                     paste0("barcodes_", gsub("[^A-Za-z0-9]", "_", g), ".txt"))
    writeLines(barcodes_g, fn)
  }
  message("  cell_lists_by_group/  (un .txt de barcodes por cada uno de los 4 grupos)")

  # --- E2) Las 4 combinaciones explicitas: Malignant-metastasis,
  #         Malignant-nonmetastasis, Normal-metastasis, Normal-nonmetastasis
  # ---------------------------------------------------------------------
  comp_mal <- comp_mal %>%
    mutate(group4 = paste0(as.character(.data[[MALIGNANT_COL]]), " - ",
                            as.character(.data[[GROUP_COL]])))

  group4_levels <- c("Malignant - metastasis", "Malignant - nonmetastasis",
                      "Normal - metastasis",    "Normal - nonmetastasis")
  group4_levels <- group4_levels[group4_levels %in% unique(comp_mal$group4)]
  comp_mal$group4 <- factor(comp_mal$group4, levels = group4_levels)

  comp_group4_prop <- lapply(setdiff(comp_cols, MALIGNANT_COL), function(cc) {
    comp_mal %>%
      mutate(.label_tmp = as.character(.data[[cc]])) %>%
      count(group4, .label_tmp) %>%
      group_by(group4) %>%
      mutate(pct = n / sum(n) * 100, method = cc) %>%
      rename(label = .label_tmp)
  }) %>% bind_rows()

  write.csv(comp_group4_prop, "TABLE_tumor_composition_4groups.csv", row.names = FALSE)

  # -- E2a) Barplot apilado, las 4 combinaciones lado a lado, por metodo --
  for (cc in setdiff(comp_cols, MALIGNANT_COL)) {
    df <- comp_group4_prop %>% filter(method == cc)
    p_g4 <- ggplot(df, aes(x = group4, y = pct, fill = label)) +
      geom_col(position = "stack", width = 0.65, color = "white", linewidth = 0.2) +
      theme_classic(base_size = 10) +
      theme(axis.text.x = element_text(angle = 20, hjust = 1),
            legend.position = "right", legend.text = element_text(size = 6.5)) +
      labs(title = paste0(cc, " -- Malignant/Normal x metastasis/nonmetastasis"),
           x = NULL, y = "% of cells", fill = "Cell type / class")
    save_ggplot_multi(p_g4,
      sprintf("figures_tumor_celltyping/BARPLOT_composition_%s_4groups", cc),
      width = 8, height = 6)
  }

  # -- E2b) Heatmap de composicion: celltype (filas) x las 4 combinaciones
  #         (columnas), uno por metodo -----------------------------------
  for (cc in setdiff(comp_cols, MALIGNANT_COL)) {
    df <- comp_group4_prop %>% filter(method == cc)
    mat_g4 <- df %>%
      dplyr::select(group4, label, pct) %>%
      pivot_wider(names_from = group4, values_from = pct, values_fill = 0) %>%
      column_to_rownames("label") %>%
      as.matrix()
    mat_g4 <- mat_g4[, group4_levels[group4_levels %in% colnames(mat_g4)], drop = FALSE]

    draw_ht_g4 <- function() {
      draw(Heatmap(
        mat_g4, name = "% of cells",
        col = colorRamp2(c(0, max(mat_g4)/2, max(mat_g4)),
                          c("white", "#FEE08B", "#E41A1C")),
        cell_fun = function(j, i, x, y, width, height, fill) {
          v <- mat_g4[i, j]
          if (v > 0) grid.text(sprintf("%.0f", v), x, y, gp = gpar(fontsize = 8))
        },
        cluster_columns = FALSE,
        row_names_gp = gpar(fontsize = 9),
        column_names_gp = gpar(fontsize = 9, fontface = "bold"),
        column_names_rot = 20,
        rect_gp = gpar(col = "white", lwd = 1),
        column_title = paste0(cc, " -- composicion (%) por grupo"),
        column_title_gp = gpar(fontsize = 12, fontface = "bold")
      ))
    }
    save_heatmap_multi(draw_ht_g4,
      sprintf("figures_tumor_celltyping/HEATMAP_composition_%s_4groups", cc),
      width = 8, height = max(6, 0.3 * nrow(mat_g4) + 2))
  }

  # --- E3) Heatmap de acuerdo entre metodos, POR SEPARADO en malignant ------
  #         y en non-malignant (misma logica que la seccion D, pero
  #         subseteado)
  agree_methods <- setdiff(comp_cols, MALIGNANT_COL)

  build_agree_mat <- function(df) {
    m <- matrix(NA_real_, nrow = length(agree_methods), ncol = length(agree_methods),
                dimnames = list(agree_methods, agree_methods))
    for (i in agree_methods) for (j in agree_methods) {
      m[i, j] <- mean(as.character(df[[i]]) == as.character(df[[j]]), na.rm = TRUE) * 100
    }
    m
  }

  for (mal_level in unique(na.omit(comp_mal[[MALIGNANT_COL]]))) {
    df_sub <- comp_mal %>% filter(.data[[MALIGNANT_COL]] == mal_level)
    if (nrow(df_sub) < 10) next   # muy pocas celulas para que el heatmap tenga sentido

    agree_mat_sub <- build_agree_mat(df_sub)
    draw_ht_sub <- function() {
      draw(Heatmap(agree_mat_sub, name = "% agreement",
                   col = colorRamp2(c(0, 50, 100), c("#377EB8", "white", "#E41A1C")),
                   cell_fun = function(j, i, x, y, width, height, fill)
                     grid.text(sprintf("%.0f", agree_mat_sub[i, j]), x, y,
                               gp = gpar(fontsize = 9)),
                   column_title = sprintf("Pairwise %%%% agreement -- %s cells (n=%d)",
                                           mal_level, nrow(df_sub)),
                   column_title_gp = gpar(fontsize = 12, fontface = "bold")))
    }
    save_heatmap_multi(draw_ht_sub,
      sprintf("figures_tumor_celltyping/HEATMAP_pairwise_agreement_%s", mal_level),
      width = 8, height = 7)
  }

  message("\nDesglose malignant/non-malignant guardado:")
  message("  TABLE_tumor_composition_by_malignancy.csv")
  message("  TABLE_tumor_composition_4groups.csv")
  message("  figures_tumor_celltyping/BARPLOT_composition_*_by_malignancy.*")
  message("  figures_tumor_celltyping/BARPLOT_composition_*_4groups.*")
  message("  figures_tumor_celltyping/HEATMAP_composition_*_4groups.*")
  message("  figures_tumor_celltyping/HEATMAP_pairwise_agreement_Malignant.* / _Normal.*")

} else {
  message("\n", MALIGNANT_COL, " no esta en tumor@meta.data -- corre 01+02 ",
          "(scMalignantFinder) primero si quieres el desglose malignant/non-malignant.")
}
