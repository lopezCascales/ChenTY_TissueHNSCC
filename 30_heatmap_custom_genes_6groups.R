# =============================================================================
# HEATMAP -- GENES PERSONALIZADOS, en los mismos 6 grupos niche/status/malig
# =============================================================================
# Version de 29_heatmap_top50_niche_malig_6groups.R, pero en vez de coger el
# top 50 automaticamente, usa CUALQUIER lista de genes que le pases en
# CUSTOM_GENES. La anotacion de logFC (barra lateral) se rellena desde
# niche_meta_malig_vs_normal SOLO para los genes que aparezcan ahi -- si un
# gen no formaba parte de esa comparacion, su barra queda en 0/vacia (no es
# un error, simplemente no hay logFC de esa comparacion concreta para ese gen).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd(".")   # AJUSTA a tu ruta real

# =============================================================================
# >>> PON AQUI TU LISTA DE GENES <<<
# =============================================================================
CUSTOM_GENES <- c(
  "COL1A1", "COL1A2", "COL3A1", "FN1", "ACTA2", "TAGLN"   # <-- sustituye por los tuyos
)

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"

dir.create("figures_immune_niche", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 10, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# -----------------------------------------------------------------------
# Comprobar que genes existen en el objeto
# -----------------------------------------------------------------------
genes_present <- CUSTOM_GENES[CUSTOM_GENES %in% rownames(tumor)]
genes_missing <- setdiff(CUSTOM_GENES, genes_present)
if (length(genes_missing) > 0) {
  message("AVISO -- genes no encontrados en el objeto (se omiten): ",
          paste(genes_missing, collapse = ", "))
}
message("Genes incluidos: ", length(genes_present), " / ", length(CUSTOM_GENES))

# -----------------------------------------------------------------------
# logFC de referencia (si esta disponible), de niche_meta_malig_vs_normal,
# solo para anotar la barra lateral -- no afecta que genes se muestran
# -----------------------------------------------------------------------
logfc_ref <- setNames(rep(NA_real_, length(genes_present)), genes_present)
scores_path <- "DE_results/scores_combined_niche_meta_malig_vs_normal.rds"
if (file.exists(scores_path)) {
  scores <- readRDS(scores_path)
  matched <- scores$limma_logFC[match(genes_present, scores$gene)]
  logfc_ref[!is.na(matched)] <- matched[!is.na(matched)]
} else {
  message("(No se encontro ", scores_path, " -- la barra de logFC quedara vacia)")
}

# =============================================================================
# Grupo de 6 categorias (igual que en el script 29)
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
# Expresion media por gen y grupo + z-score
# =============================================================================
expr_df <- FetchData(tumor, vars = c(genes_present, "group6"))

mean_expr <- expr_df %>%
  group_by(group6) %>%
  summarise(across(all_of(genes_present), mean), .groups = "drop") %>%
  column_to_rownames("group6") %>%
  t()
mean_expr <- mean_expr[, group6_levels, drop = FALSE]

mean_expr_z <- t(scale(t(mean_expr)))
mean_expr_z[is.na(mean_expr_z)] <- 0
mean_expr_z <- mean_expr_z[genes_present, , drop = FALSE]   # mantener el orden que diste

write.csv(as.data.frame(mean_expr), "TABLE_custom_genes_mean_expression_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_custom_genes_mean_expression_zscore.csv")

# =============================================================================
# Heatmap
# =============================================================================
logfc_ann_values <- logfc_ref[genes_present]
logfc_ann_values[is.na(logfc_ann_values)] <- 0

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
    cluster_rows = FALSE,   # respeta el orden de tu lista; pon TRUE si prefieres clustering
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    column_names_rot = 30,
    column_title = paste0(length(genes_present), " genes personalizados -- 6 grupos"),
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    rect_gp = gpar(col = "white", lwd = 0.5)
  ))
}

save_heatmap_multi(draw_ht, "figures_immune_niche/HEATMAP_custom_genes_6groups",
                    width = 8, height = max(5, 0.25 * length(genes_present) + 2))

message("\n============================================================")
message("LISTO:")
message("  TABLE_custom_genes_mean_expression_raw.csv")
message("  TABLE_custom_genes_mean_expression_zscore.csv")
message("  figures_immune_niche/HEATMAP_custom_genes_6groups.pdf/.svg/.tiff")
message("============================================================")
