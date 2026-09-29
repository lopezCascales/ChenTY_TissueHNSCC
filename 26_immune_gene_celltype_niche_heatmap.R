# =============================================================================
# HEATMAP GENES x CELLTYPE x NICHE_GROUP -- 4 sub-columnas por celltype
# =============================================================================
# Version de 25_immune_gene_celltype_heatmap.R, pero en vez de mostrar
# celulas individuales, cada bloque de celltype se divide en 4 sub-columnas
# (una por niche_group), mostrando la expresion MEDIA por gen en cada
# combinacion celltype x grupo. Esto permite comparar directamente, gen
# por gen, como cambia la expresion entre los 4 grupos DENTRO de cada
# celltype -- que es lo que pediste ver.
#
# Requiere Immune_6samples_consensusCelltype.rds (del script 14).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd(".")   # AJUSTA a tu ruta real

immune <- readRDS("Immune_6samples_consensusCelltype.rds")   # ajusta ruta si hace falta
DefaultAssay(immune) <- "RNA"

NICHE_COL  <- "sample"
STATUS_COL <- "status"
MIN_CELLS_PER_CELL_GROUP <- 5   # minimo de celulas por combinacion celltype x niche_group

immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))
niche_group_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_group_levels <- niche_group_levels[niche_group_levels %in% unique(immune@meta.data$niche_group)]
immune@meta.data$niche_group <- factor(immune@meta.data$niche_group, levels = niche_group_levels)

dir.create("figures_immune_niche", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 16, height = 12, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# FIRMAS MASOPUST (mismas de siempre)
# =============================================================================
immune_sigs <- list(
  "T naive"          = c("CCR7","SELL","CD27","CD28","IL7R","ITGAL"),
  "T effector"       = c("GZMB","PRF1","IFNG","CD40LG"),
  "T activated"      = c("CD69","IL2RA","MKI67","HLA-DRA","CD38"),
  "T memory"         = c("ITGAL","FAS","CD58","ITGA4"),
  "CD8 SLEC"         = c("KLRG1","IL7R","TCF7","TBX21","CX3CR1","CD27","CD57"),
  "CD8 MPEC"         = c("IL7R","CD27","KLRG1","TCF7","TBX21","CXCR3"),
  "CD8 LLEC"         = c("KLRG1","IL7R","CX3CR1","GZMB"),
  "CD4 TH1"          = c("CXCR3","TBX21","IFNG"),
  "CD4 TH2"          = c("GATA3","IL4","IL5","IL13","PTGDR2"),
  "CD4 TH17"         = c("RORC","IL17A","CCR6"),
  "CD4 Treg"         = c("FOXP3","IL2RA","IL7R","CTLA4","TNFRSF18"),
  "CD4 TFH"          = c("CXCR5","BCL6","PDCD1","ICOS"),
  "TCM"              = c("SELL","CCR7","CD27","IL7R","TCF7"),
  "TEM"              = c("CX3CR1","GZMB","PRF1"),
  "TRM"              = c("CD69","ITGAE","ITGA1","CXCR6","KLF2"),
  "TSCM"             = c("FAS","CCR7","CD27","CD28","IL7R","SELL"),
  "TPEX"             = c("PDCD1","TOX","TCF7","BCL6","SLAMF6","CXCR3",
                          "LEF1","CD28","ENTPD1","XCL1","CXCR5"),
  "TEX-int"          = c("PDCD1","TOX","HAVCR2","TBX21","GZMB","PRF1",
                          "IFNG","CX3CR1"),
  "TEX-term"         = c("PDCD1","TOX","HAVCR2","GZMB","ENTPD1","CD101",
                          "TCF7","SLAMF6"),
  "MAIT"             = c("CD161","KLRB1","SLC4A10"),
  "gamma-delta T"    = c("TRDC","TRGC1","TRGC2","KLRD1"),
  "NKT"              = c("CD3E","NCAM1","KLRB1","NKG7"),
  "NK cells"         = c("NCAM1","FCGR3A","GNLY","NKG7","KLRD1",
                          "KLRB1","PRF1","GZMB")
)

# =============================================================================
# PASO 1: celltypes con firma definida y suficientes celulas
# =============================================================================
celltype_counts <- table(immune$consensus_celltype)
celltypes_with_sig <- intersect(names(celltype_counts), names(immune_sigs))
celltypes_with_sig <- celltypes_with_sig[celltype_counts[celltypes_with_sig] >= 5]
message("Celltypes incluidos: ", paste(celltypes_with_sig, collapse = ", "))

# =============================================================================
# PASO 2: cada gen a un unico bloque (primer celltype en que aparece)
# =============================================================================
gene_to_block <- list()
for (ct in names(immune_sigs)) {
  if (!(ct %in% celltypes_with_sig)) next
  genes_ct <- immune_sigs[[ct]][immune_sigs[[ct]] %in% rownames(immune)]
  for (g in genes_ct) {
    if (is.null(gene_to_block[[g]])) gene_to_block[[g]] <- ct
  }
}
gene_block_df <- data.frame(gene = names(gene_to_block), block = unlist(gene_to_block))
gene_block_df$block <- factor(gene_block_df$block, levels = celltypes_with_sig)
gene_block_df <- gene_block_df[order(gene_block_df$block), ]
all_genes <- gene_block_df$gene

message("Total genes: ", length(all_genes))

# =============================================================================
# PASO 3: expresion media por gen, en cada combinacion celltype x niche_group
#         (solo se calculan combinaciones con >= MIN_CELLS_PER_CELL_GROUP)
# =============================================================================
expr_df <- FetchData(immune, vars = c(all_genes, "consensus_celltype", "niche_group"))

combo_counts <- expr_df %>% count(consensus_celltype, niche_group)
combo_counts <- combo_counts %>% filter(consensus_celltype %in% celltypes_with_sig)

message("\nCelulas por combinacion celltype x niche_group (se excluyen las con <",
        MIN_CELLS_PER_CELL_GROUP, "):")
print(combo_counts)

valid_combos <- combo_counts %>% filter(n >= MIN_CELLS_PER_CELL_GROUP)

mean_expr_list <- lapply(seq_len(nrow(valid_combos)), function(i) {
  ct <- valid_combos$consensus_celltype[i]
  ng <- valid_combos$niche_group[i]
  sub <- expr_df %>% filter(consensus_celltype == ct, niche_group == ng)
  colMeans(sub[, all_genes, drop = FALSE])
})
mean_expr_mat <- do.call(cbind, mean_expr_list)
colnames(mean_expr_mat) <- paste0(valid_combos$consensus_celltype, " | ", valid_combos$niche_group)
rownames(mean_expr_mat) <- all_genes

# z-score por gen, a traves de TODAS las combinaciones (comparacion global)
mean_expr_z <- t(scale(t(mean_expr_mat)))
mean_expr_z[is.na(mean_expr_z)] <- 0
mean_expr_z[mean_expr_z > 2.5] <- 2.5
mean_expr_z[mean_expr_z < -2.5] <- -2.5

write.csv(as.data.frame(mean_expr_mat), "TABLE_immune_gene_celltype_niche_mean_expression_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_immune_gene_celltype_niche_mean_expression_zscore.csv")

# =============================================================================
# PASO 4: ordenar columnas -- celltype (nivel externo) x niche_group
#         (nivel interno, mismo orden en cada bloque)
# =============================================================================
col_celltype <- sub(" \\|.*$", "", colnames(mean_expr_z))
col_nichegroup <- sub("^.*\\| ", "", colnames(mean_expr_z))

col_order <- order(factor(col_celltype, levels = celltypes_with_sig),
                    factor(col_nichegroup, levels = niche_group_levels))
mat <- mean_expr_z[, col_order, drop = FALSE]
col_celltype_ordered <- factor(col_celltype[col_order], levels = celltypes_with_sig)
col_nichegroup_ordered <- col_nichegroup[col_order]

top_ann <- HeatmapAnnotation(
  Grupo = col_nichegroup_ordered,
  col = list(Grupo = setNames(c("#E41A1C", "#FB9A99", "#377EB8", "#A6CEE3"), niche_group_levels)),
  annotation_name_side = "left",
  simple_anno_size = unit(3, "mm")
)

# =============================================================================
# PASO 5: dibujar
# =============================================================================
draw_ht <- function() {
  draw(Heatmap(
    mat, name = "Z-score\n(expr. media)",
    col = colorRamp2(c(-2.5, 0, 2.5), c("#4D9221", "white", "#C51B7D")),
    column_split = col_celltype_ordered,
    row_split = gene_block_df$block,
    top_annotation = top_ann,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    cluster_column_slices = FALSE,
    cluster_row_slices = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 6, fontface = "italic"),
    column_title_gp = gpar(fontsize = 8, fontface = "bold"),
    column_title_rot = 45,
    row_title_gp = gpar(fontsize = 0),
    row_gap = unit(1.5, "mm"),
    column_gap = unit(1, "mm"),
    border = TRUE
  ))
}

save_heatmap_multi(draw_ht, "figures_immune_niche/HEATMAP_genes_x_celltype_x_nichegroup",
                    width = max(14, length(celltypes_with_sig) * 2.2),
                    height = max(10, 0.13 * length(all_genes) + 3))

message("\n============================================================")
message("LISTO:")
message("  TABLE_immune_gene_celltype_niche_mean_expression_raw.csv")
message("  TABLE_immune_gene_celltype_niche_mean_expression_zscore.csv")
message("  figures_immune_niche/HEATMAP_genes_x_celltype_x_nichegroup.pdf/.svg/.tiff")
message("============================================================")
