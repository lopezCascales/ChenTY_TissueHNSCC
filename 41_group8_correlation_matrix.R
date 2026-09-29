# =============================================================================
# CORRELACION 8x8 -- perfil de expresion de los 8 GRUPOS crudos
# (niche x status x malignancy), no de los 4 contrastes
# =============================================================================
# Distinto del heatmap de correlacion del script 39 (que correlaciona logFC
# de 4 COMPARACIONES/contrastes). Aqui se correlaciona la expresion media
# de cada uno de los 8 GRUPOS individuales:
#   Niche - metastasis - Malignant       Niche - metastasis - Normal
#   Niche - nonmetastasis - Malignant    Niche - nonmetastasis - Normal
#   Nonniche - metastasis - Malignant    Nonniche - metastasis - Normal
#   Nonniche - nonmetastasis - Malignant Nonniche - nonmetastasis - Normal
#
# Esto responde a una pregunta distinta: "¿que tan parecido es el
# TRANSCRIPTOMA COMPLETO de cada uno de estos 8 grupos entre si?" (util
# para ver si el clustering natural es primero por malignidad, o primero
# por niche/status) -- en vez de "¿el EFECTO de malignidad es el mismo en
# distintos contextos?" (que es lo que responde el script 39).

library(Seurat)
library(dplyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 7, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# PASO 1: cargar tumor + construir los 8 grupos
# =============================================================================
tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"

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

message("Celulas por grupo:")
print(table(tumor@meta.data$niche_status_malig)[group8_levels])

# =============================================================================
# PASO 2: gen set -- union de DETs de las 4 comparaciones de malignidad
#         (mismo criterio que el heatmap DETs, scripts 18/19), para que la
#         correlacion se base en genes biologicamente relevantes, no en
#         los ~20000 genes del genoma (que estarian dominados por ruido/
#         genes no informativos)
# =============================================================================
CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)

comparisons <- c("niche_meta_malig_vs_normal", "niche_nonmeta_malig_vs_normal",
                  "nonniche_meta_malig_vs_normal", "nonniche_nonmeta_malig_vs_normal")
paths <- file.path("DE_results", paste0("scores_combined_", comparisons, ".rds"))
missing <- paths[!file.exists(paths)]
if (length(missing) > 0) {
  stop("Faltan estos DE (corre los scripts 33/34/37/38 primero): ", paste(missing, collapse = ", "))
}

DE_genes <- unique(unlist(lapply(paths, function(p) {
  df <- readRDS(p)
  df %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc) %>% pull(gene)
})))
DE_genes <- DE_genes[DE_genes %in% rownames(tumor)]
message("\nGenes usados para la correlacion (union de DETs, 4 comparaciones): ", length(DE_genes))

# =============================================================================
# PASO 3: expresion media por gen y grupo, correlacion 8x8
# =============================================================================
expr_df <- FetchData(tumor, vars = c(DE_genes, "niche_status_malig"))
expr_df <- expr_df %>% filter(niche_status_malig %in% group8_levels)

mean_expr <- expr_df %>%
  group_by(niche_status_malig) %>%
  summarise(across(all_of(DE_genes), mean), .groups = "drop") %>%
  column_to_rownames("niche_status_malig") %>%
  t()
mean_expr <- mean_expr[, group8_levels, drop = FALSE]

write.csv(as.data.frame(mean_expr), "TABLE_group8_mean_expression_DEgenes.csv")

cor_mat_pearson <- cor(mean_expr, method = "pearson")
write.csv(as.data.frame(cor_mat_pearson), "TABLE_group8_correlation_matrix_pearson.csv")

cor_mat_spearman <- cor(mean_expr, method = "spearman")
write.csv(as.data.frame(cor_mat_spearman), "TABLE_group8_correlation_matrix_spearman.csv")

# =============================================================================
# PASO 4: heatmaps (Pearson + Spearman), con anotacion de malignidad/
#         niche/status por columna
# =============================================================================
col_malig  <- ifelse(grepl("Malignant$", group8_levels), "Malignant", "Normal")
col_niche  <- ifelse(grepl("^Niche", group8_levels), "Niche", "Nonniche")
col_status <- ifelse(grepl("nonmetastasis", group8_levels), "nonmetastasis", "metastasis")

top_ann <- HeatmapAnnotation(
  Malignancy = col_malig, Niche = col_niche, Status = col_status,
  col = list(
    Malignancy = c("Malignant" = "#E41A1C", "Normal" = "#377EB8"),
    Niche      = c("Niche" = "#66C2A5", "Nonniche" = "#FC8D62"),
    Status     = c("metastasis" = "#7B2D8B", "nonmetastasis" = "#FDAE6B")
  ),
  simple_anno_size = unit(3, "mm")
)

make_cor8_heatmap <- function(cor_mat, method_label) {
  function() {
    draw(Heatmap(
      cor_mat, name = paste0(method_label, " r"),
      col = colorRamp2(c(min(cor_mat), (min(cor_mat) + 1) / 2, 1), c("#2166AC", "white", "#B2182B")),
      top_annotation = top_ann,
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(sprintf("%.2f", cor_mat[i, j]), x, y, gp = gpar(fontsize = 7))
      },
      cluster_rows = TRUE, cluster_columns = TRUE,
      row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
      column_title = paste0("Correlacion (", method_label, ") de expresion entre los 8 grupos\n(",
                             length(DE_genes), " genes, union de DETs)"),
      column_title_gp = gpar(fontsize = 10, fontface = "bold")
    ))
  }
}

save_heatmap_multi(make_cor8_heatmap(cor_mat_pearson, "Pearson"),
                    "figures_fibroblast_CAF/HEATMAP_group8_correlation_matrix_pearson",
                    width = 9, height = 8)
save_heatmap_multi(make_cor8_heatmap(cor_mat_spearman, "Spearman"),
                    "figures_fibroblast_CAF/HEATMAP_group8_correlation_matrix_spearman",
                    width = 9, height = 8)

message("\n============================================================")
message("LISTO:")
message("  TABLE_group8_mean_expression_DEgenes.csv")
message("  TABLE_group8_correlation_matrix_pearson.csv")
message("  TABLE_group8_correlation_matrix_spearman.csv")
message("  figures_fibroblast_CAF/HEATMAP_group8_correlation_matrix_pearson.pdf/.svg/.tiff")
message("  figures_fibroblast_CAF/HEATMAP_group8_correlation_matrix_spearman.pdf/.svg/.tiff")
message("============================================================")
