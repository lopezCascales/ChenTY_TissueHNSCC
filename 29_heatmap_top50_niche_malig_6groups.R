# =============================================================================
# HEATMAP -- TOP 50 genes de niche_meta_malig_vs_normal, en 6 grupos
# =============================================================================
# Columnas (6):
#   1. Niche - metastasis - Malignant
#   2. Niche - metastasis - Normal
#   3. Niche - nonmetastasis - Malignant
#   4. Niche - nonmetastasis - Normal
#   5. Nonniche - metastasis        (SIN dividir por malignidad)
#   6. Nonniche - nonmetastasis     (SIN dividir por malignidad)
#
# Genes: top 50 de DE_results/scores_combined_niche_meta_malig_vs_normal.rds
# (del script 28), ordenados por padj y luego por |logFC|.
#
# Valores: expresion media por gen en cada grupo (celula-a-celula, sin
# pseudobulk), z-score por fila. Fila = gen, con anotacion del logFC
# original (de la comparacion Niche-meta: Malignant vs Normal) para dar
# contexto de por que ese gen esta en el top 50.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd(".")   # AJUSTA a tu ruta real

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
N_TOP_GENES   <- 50

dir.create("figures_immune_niche", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 12, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# PASO 1: DOS versiones del top 50 -- por padj (significancia) y por logFC
#         (magnitud del efecto), de la comparacion niche_meta_malig_vs_normal
# =============================================================================
scores <- readRDS("DE_results/scores_combined_niche_meta_malig_vs_normal.rds")

top50_by_padj <- scores %>%
  filter(!is.na(limma_padj)) %>%
  arrange(limma_padj, desc(abs(limma_logFC))) %>%
  head(N_TOP_GENES)

top50_by_logfc <- scores %>%
  filter(!is.na(limma_logFC)) %>%
  arrange(desc(abs(limma_logFC))) %>%
  head(N_TOP_GENES)

message("Top ", N_TOP_GENES, " por padj (significancia):")
print(top50_by_padj %>% dplyr::select(gene, limma_logFC, limma_padj))
message("\nTop ", N_TOP_GENES, " por |logFC| (magnitud del efecto):")
print(top50_by_logfc %>% dplyr::select(gene, limma_logFC, limma_padj))

n_shared <- length(intersect(top50_by_padj$gene, top50_by_logfc$gene))
message("\nGenes compartidos entre ambos top50: ", n_shared, " / ", N_TOP_GENES)

# =============================================================================
# PASO 2: construir el grupo de 6 categorias (los 4 de Niche completos +
#         los 2 de Nonniche sin dividir por malignidad) -- una sola vez,
#         se reusa para las dos versiones del heatmap
# =============================================================================
niche_val  <- as.character(tumor@meta.data[[NICHE_COL]])
status_val <- as.character(tumor@meta.data[[STATUS_COL]])
malig_val  <- as.character(tumor@meta.data[[MALIGNANT_COL]])

group6 <- ifelse(
  niche_val == "Niche",
  paste0("Niche - ", status_val, " - ", malig_val),
  paste0(niche_val, " - ", status_val)
)

group6_levels <- c(
  "Niche - metastasis - Malignant", "Niche - metastasis - Normal",
  "Niche - nonmetastasis - Malignant", "Niche - nonmetastasis - Normal",
  "Nonniche - metastasis", "Nonniche - nonmetastasis"
)
group6_levels <- group6_levels[group6_levels %in% unique(group6)]
tumor@meta.data$group6 <- factor(group6, levels = group6_levels)

message("\nCelulas por grupo:")
print(table(tumor@meta.data$group6))

# =============================================================================
# PASO 3: funcion reutilizable -- expresion media + z-score + heatmap,
#         para UNA lista de genes (se llama dos veces: padj y logFC)
# =============================================================================
build_and_draw_heatmap <- function(top50_df, ranking_label, file_suffix) {

  top50_genes <- top50_df$gene[top50_df$gene %in% rownames(tumor)]

  expr_df <- FetchData(tumor, vars = c(top50_genes, "group6"))

  mean_expr <- expr_df %>%
    group_by(group6) %>%
    summarise(across(all_of(top50_genes), mean), .groups = "drop") %>%
    column_to_rownames("group6") %>%
    t()
  mean_expr <- mean_expr[, group6_levels, drop = FALSE]

  mean_expr_z <- t(scale(t(mean_expr)))
  mean_expr_z[is.na(mean_expr_z)] <- 0

  write.csv(as.data.frame(mean_expr),
            paste0("TABLE_top50_niche_malig_mean_expression_raw_", file_suffix, ".csv"))
  write.csv(as.data.frame(mean_expr_z),
            paste0("TABLE_top50_niche_malig_mean_expression_zscore_", file_suffix, ".csv"))

  # Reordenar filas segun el orden del top50 (de mas a menos relevante segun el ranking)
  mean_expr_z <- mean_expr_z[top50_genes, , drop = FALSE]

  logfc_ann_values <- top50_df$limma_logFC[match(top50_genes, top50_df$gene)]
  row_ann <- rowAnnotation(
    "logFC original\n(Niche-meta,\nMalig vs Normal)" = anno_barplot(
      logfc_ann_values, gp = gpar(fill = ifelse(logfc_ann_values > 0, "#E41A1C", "#377EB8")),
      width = unit(2, "cm")
    )
  )

  draw_ht <- function() {
    draw(Heatmap(
      mean_expr_z, name = "Z-score\n(expr. media)",
      col = colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C")),
      left_annotation = row_ann,
      cluster_columns = FALSE,
      cluster_rows = TRUE,
      row_names_gp = gpar(fontsize = 7),
      column_names_gp = gpar(fontsize = 9, fontface = "bold"),
      column_names_rot = 30,
      column_title = paste0("Top ", length(top50_genes), " DEGs (ranking: ", ranking_label,
                             ")\nniche_meta_malig_vs_normal, 6 grupos"),
      column_title_gp = gpar(fontsize = 11, fontface = "bold"),
      rect_gp = gpar(col = "white", lwd = 0.5)
    ))
  }

  save_heatmap_multi(draw_ht,
    paste0("figures_immune_niche/HEATMAP_top50_niche_malig_6groups_", file_suffix),
    width = 9, height = max(8, 0.2 * length(top50_genes) + 2))
}

# =============================================================================
# PASO 4: generar las DOS versiones
# =============================================================================
build_and_draw_heatmap(top50_by_padj,  "por padj (significancia)", "by_padj")
build_and_draw_heatmap(top50_by_logfc, "por |logFC| (magnitud)",   "by_logFC")

message("\n============================================================")
message("LISTO -- DOS versiones generadas:")
message("  TABLE_top50_niche_malig_mean_expression_raw_by_padj.csv / by_logFC.csv")
message("  TABLE_top50_niche_malig_mean_expression_zscore_by_padj.csv / by_logFC.csv")
message("  figures_immune_niche/HEATMAP_top50_niche_malig_6groups_by_padj.pdf/.svg/.tiff")
message("  figures_immune_niche/HEATMAP_top50_niche_malig_6groups_by_logFC.pdf/.svg/.tiff")
message("  (", n_shared, " genes compartidos entre ambos rankings)")
message("============================================================")
