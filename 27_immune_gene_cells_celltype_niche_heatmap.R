# =============================================================================
# HEATMAP GENES x CELULAS INDIVIDUALES -- bloques anidados celltype x niche_group
# =============================================================================
# Combina 25 (celulas individuales como columnas) con 26 (separacion por
# niche_group): aqui cada columna sigue siendo UNA celula (no una media),
# pero los bloques de columnas estan anidados -- primero por celltype,
# y DENTRO de cada celltype, sub-bloques por niche_group.
#
# Requiere Immune_6samples_consensusCelltype.rds (del script 14).

library(Seurat)
library(dplyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd(".")   # AJUSTA a tu ruta real

immune <- readRDS("Immune_6samples_consensusCelltype.rds")   # ajusta ruta si hace falta
DefaultAssay(immune) <- "RNA"

NICHE_COL  <- "sample"
STATUS_COL <- "status"
MAX_CELLS_PER_COMBO <- 20   # celulas maximas por CADA combinacion celltype x niche_group
MIN_CELLS_PER_COMBO <- 5    # combinaciones con menos celulas que esto se excluyen

immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))
niche_group_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_group_levels <- niche_group_levels[niche_group_levels %in% unique(immune@meta.data$niche_group)]
immune@meta.data$niche_group <- factor(immune@meta.data$niche_group, levels = niche_group_levels)

dir.create("figures_immune_niche", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 20, height = 12, dpi = 300) {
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
# PASO 1: celltypes con firma definida
# =============================================================================
celltype_counts <- table(immune$consensus_celltype)
celltypes_with_sig <- intersect(names(celltype_counts), names(immune_sigs))
celltypes_with_sig <- celltypes_with_sig[celltype_counts[celltypes_with_sig] >= 5]
message("Celltypes incluidos: ", paste(celltypes_with_sig, collapse = ", "))

# =============================================================================
# PASO 2: un bloque de fila por gen (primer celltype en que aparece)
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
# PASO 3: para cada combinacion celltype x niche_group, downsample celulas
#         (se excluyen combinaciones con < MIN_CELLS_PER_COMBO)
# =============================================================================
meta_df <- immune@meta.data %>%
  tibble::rownames_to_column("cell_barcode") %>%
  filter(consensus_celltype %in% celltypes_with_sig) %>%
  dplyr::select(cell_barcode, consensus_celltype, niche_group)

combo_counts <- meta_df %>% count(consensus_celltype, niche_group)
message("\nCelulas por combinacion celltype x niche_group:")
print(combo_counts)

valid_combos <- combo_counts %>% filter(n >= MIN_CELLS_PER_COMBO)
excluded_combos <- combo_counts %>% filter(n < MIN_CELLS_PER_COMBO)
if (nrow(excluded_combos) > 0) {
  message("\nExcluidas por tener <", MIN_CELLS_PER_COMBO, " celulas:")
  print(excluded_combos)
}

set.seed(1234)
cells_selected <- unlist(lapply(seq_len(nrow(valid_combos)), function(i) {
  ct <- valid_combos$consensus_celltype[i]; ng <- valid_combos$niche_group[i]
  cells_combo <- meta_df$cell_barcode[meta_df$consensus_celltype == ct & meta_df$niche_group == ng]
  if (length(cells_combo) > MAX_CELLS_PER_COMBO) sample(cells_combo, MAX_CELLS_PER_COMBO) else cells_combo
}))

# =============================================================================
# PASO 4: escalar expresion (z-score por gen, estilo DoHeatmap) y ordenar
#         columnas -- celltype (nivel externo) x niche_group (nivel interno)
# =============================================================================
sub_immune <- subset(immune, cells = cells_selected)
sub_immune <- ScaleData(sub_immune, features = all_genes, verbose = FALSE)
mat <- GetAssayData(sub_immune, layer = "scale.data")[all_genes, cells_selected, drop = FALSE]
mat[mat > 2.5] <- 2.5
mat[mat < -2.5] <- -2.5
mat <- mat[gene_block_df$gene, , drop = FALSE]   # reordenar filas segun bloques

col_celltype   <- factor(sub_immune$consensus_celltype[cells_selected], levels = celltypes_with_sig)
col_nichegroup <- factor(sub_immune$niche_group[cells_selected], levels = niche_group_levels)

col_order <- order(col_celltype, col_nichegroup)
mat <- mat[, col_order, drop = FALSE]
col_celltype_ordered   <- col_celltype[col_order]
col_nichegroup_ordered <- col_nichegroup[col_order]

top_ann <- HeatmapAnnotation(
  Grupo = col_nichegroup_ordered,
  col = list(Grupo = setNames(c("#E41A1C", "#FB9A99", "#377EB8", "#A6CEE3"), niche_group_levels)),
  annotation_name_side = "left",
  simple_anno_size = unit(3, "mm")
)

# =============================================================================
# PASO 5: dibujar -- column_split ANIDADO (celltype, niche_group)
# =============================================================================
column_split_df <- data.frame(Celltype = col_celltype_ordered, Grupo = col_nichegroup_ordered)

draw_ht <- function() {
  draw(Heatmap(
    mat, name = "Z-score\n(expresion)",
    col = colorRamp2(c(-2.5, 0, 2.5), c("#4D9221", "white", "#C51B7D")),
    column_split = column_split_df,
    row_split = gene_block_df$block,
    top_annotation = top_ann,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    cluster_column_slices = FALSE,
    cluster_row_slices = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 6, fontface = "italic"),
    column_title_gp = gpar(fontsize = 6, fontface = "bold"),
    column_title_rot = 90,
    row_title_gp = gpar(fontsize = 0),
    row_gap = unit(1.5, "mm"),
    column_gap = unit(0.5, "mm"),
    border = TRUE
  ))
}

save_heatmap_multi(draw_ht, "figures_immune_niche/HEATMAP_genes_x_cells_x_celltype_x_nichegroup",
                    width = max(18, length(unique(column_split_df$Celltype)) *
                                 length(niche_group_levels) * 0.6),
                    height = max(10, 0.13 * length(all_genes) + 3))

write.csv(combo_counts, "TABLE_immune_cells_per_celltype_nichegroup_combo.csv", row.names = FALSE)

message("\n============================================================")
message("LISTO:")
message("  TABLE_immune_cells_per_celltype_nichegroup_combo.csv")
message("  figures_immune_niche/HEATMAP_genes_x_cells_x_celltype_x_nichegroup.pdf/.svg/.tiff")
message("============================================================")
