# =============================================================================
# HEATMAP -- COLLAGENOS + FGF SIGNALING -- IMMUNE, niche/nonniche x metastasis
# =============================================================================
# Version analoga a 23_tumor_collagen_FGF_heatmap.R, pero para el objeto
# immune (util para ver si celulas inmunes tambien expresan/responden a
# estos programas -- p.ej. fibroblastos asociados a inflamacion, o
# receptores FGF en celulas inmunes).
#
# Requiere haber corrido 22_immune_masopust_niche_analysis.R (para tener
# niche_group ya calculado) -- o ajusta para recalcularlo aqui si prefieres
# correr este script de forma independiente.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)

setwd(".")   # AJUSTA a tu ruta real

CUTOFFpadj <- 0.05
REF_GROUP  <- "Niche - metastasis"

immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")
DefaultAssay(immune) <- "RNA"

NICHE_COL  <- "sample"
STATUS_COL <- "status"
immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))
niche_group_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_group_levels <- niche_group_levels[niche_group_levels %in% unique(immune@meta.data$niche_group)]
immune@meta.data$niche_group <- factor(immune@meta.data$niche_group, levels = niche_group_levels)

dir.create("figures_collagen_FGF", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 10, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# GENES DE INTERES -- MISMA LISTA que en tumor, para poder comparar directo
# =============================================================================
gene_families <- list(
  "Collagens" = c("COL1A1","COL1A2","COL3A1","COL4A1","COL4A2","COL5A1","COL5A2",
                   "COL6A1","COL6A2","COL6A3","COL7A1","COL11A1","COL12A1"),
  "FGF signaling" = c("FGF1","FGF2","FGF7","FGF9","FGF10",
                       "FGFR1","FGFR2","FGFR3","FGFR4","FRS2","FGFBP1")
)

all_genes <- unique(unlist(gene_families))
present_genes <- all_genes[all_genes %in% rownames(immune)]
missing_genes <- setdiff(all_genes, present_genes)
if (length(missing_genes) > 0) {
  message("AVISO -- genes no encontrados en el objeto immune (se omiten): ",
          paste(missing_genes, collapse = ", "))
}
message("Genes incluidos en el heatmap: ", length(present_genes), " / ", length(all_genes))

gene_family_map <- sapply(present_genes, function(g) {
  names(gene_families)[sapply(gene_families, function(s) g %in% s)][1]
})

# =============================================================================
# EXPRESION MEDIA POR GRUPO + z-score
# =============================================================================
expr_df <- FetchData(immune, vars = c(present_genes, "niche_group"))

mean_expr <- expr_df %>%
  group_by(niche_group) %>%
  summarise(across(all_of(present_genes), mean), .groups = "drop") %>%
  column_to_rownames("niche_group") %>%
  t()
mean_expr <- mean_expr[, niche_group_levels, drop = FALSE]

mean_expr_z <- t(scale(t(mean_expr)))
mean_expr_z[is.na(mean_expr_z)] <- 0

write.csv(as.data.frame(mean_expr), "TABLE_immune_collagen_FGF_mean_expression_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_immune_collagen_FGF_mean_expression_zscore.csv")

# =============================================================================
# SIGNIFICANCIA vs REF_GROUP
# =============================================================================
other_groups <- setdiff(niche_group_levels, REF_GROUP)

pvals <- sapply(other_groups, function(g) {
  sapply(present_genes, function(gene) {
    x <- expr_df[[gene]][expr_df$niche_group == g]
    y <- expr_df[[gene]][expr_df$niche_group == REF_GROUP]
    if (length(x) < 2 || length(y) < 2 || sd(c(x, y)) == 0) return(NA_real_)
    wilcox.test(x, y)$p.value
  })
})
rownames(pvals) <- present_genes
padj <- apply(pvals, 2, p.adjust, method = "BH")

write.csv(as.data.frame(pvals), "TABLE_immune_collagen_FGF_pvalues_vs_reference.csv")
write.csv(as.data.frame(padj),  "TABLE_immune_collagen_FGF_padj_vs_reference.csv")

padj_for_heatmap <- matrix(NA_real_, nrow = nrow(mean_expr_z), ncol = ncol(mean_expr_z),
                            dimnames = dimnames(mean_expr_z))
padj_for_heatmap[rownames(padj), colnames(padj)] <- padj

# =============================================================================
# HEATMAP
# =============================================================================
family_colors <- setNames(RColorBrewer::brewer.pal(max(3, length(gene_families)), "Set2")[seq_along(gene_families)],
                           names(gene_families))
row_ann <- rowAnnotation(Family = gene_family_map, col = list(Family = family_colors))

draw_ht <- function() {
  draw(Heatmap(
    mean_expr_z, name = "Z-score\n(expr. media)",
    col = colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C")),
    left_annotation = row_ann,
    cluster_columns = FALSE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    column_names_rot = 20,
    column_title = paste0("Immune -- Colagenos + FGF signaling\n* = padj<0.05 vs ", REF_GROUP),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      p <- padj_for_heatmap[i, j]
      if (!is.na(p) && p < CUTOFFpadj) {
        grid.text("*", x, y, gp = gpar(fontsize = 13, fontface = "bold",
                                        col = ifelse(abs(mean_expr_z[i, j]) > 1, "white", "black")))
      }
    },
    rect_gp = gpar(col = "white", lwd = 0.5)
  ))
}
save_heatmap_multi(draw_ht, "figures_collagen_FGF/HEATMAP_immune_collagen_FGF",
                    width = 7, height = max(6, 0.3 * length(present_genes) + 2))

message("\n============================================================")
message("LISTO:")
message("  TABLE_immune_collagen_FGF_mean_expression_raw.csv")
message("  TABLE_immune_collagen_FGF_mean_expression_zscore.csv")
message("  TABLE_immune_collagen_FGF_pvalues_vs_reference.csv / padj_vs_reference.csv")
message("  figures_collagen_FGF/HEATMAP_immune_collagen_FGF.pdf/.svg/.tiff")
message("============================================================")
