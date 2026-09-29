# =============================================================================
# HEATMAP GENES x CELULAS -- bloques por celltype (estilo figura de referencia)
# =============================================================================
# Columnas = celulas individuales, agrupadas en bloques por su
# consensus_celltype (del script 14: Masopust para T/NK + Monocyte14/16/
# Bcell mantenidos de la referencia).
# Filas = genes marcadores de Masopust, agrupados en bloques por a que
# celltype pertenecen (mismo criterio de bloques que la figura de
# referencia, con lineas discontinuas entre bloques).
#
# NOTA sobre asignacion de genes a bloques: varias firmas de Masopust
# comparten genes (p.ej. IL7R aparece en "T naive", "CD8 SLEC", "TCM"...).
# Para que cada gen aparezca en un UNICO bloque de fila (como en la figura
# de referencia), se asigna cada gen al PRIMER celltype de la lista
# immune_sigs en el que aparece. Esto es una simplificacion razonable para
# visualizacion, no significa que ese gen sea exclusivo de ese celltype.
#
# Requiere Immune_6samples_consensusCelltype.rds (del script 14).

library(Seurat)
library(dplyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd(".")   # AJUSTA a tu ruta real

immune <- readRDS("Immune_6samples_consensusCelltype.rds")
DefaultAssay(immune) <- "RNA"

MAX_CELLS_PER_CELLTYPE <- 40   # para que el heatmap sea legible; sube/baja segun necesites

dir.create("figures_immune_niche", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 14, height = 12, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# FIRMAS MASOPUST (mismas de siempre) -- fuente de los bloques de genes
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
# PASO 1: que celltypes de consensus_celltype tienen firma Masopust definida
#         (Monocyte14/16/Bcell y "Unassigned" no la tienen -- se excluyen
#         de este heatmap, ya que no hay genes que mostrar para ellos)
# =============================================================================
celltype_counts <- table(immune$consensus_celltype)
celltypes_with_sig <- intersect(names(celltype_counts), names(immune_sigs))
celltypes_with_sig <- celltypes_with_sig[celltype_counts[celltypes_with_sig] >= 5]  # minimo de celulas

message("Celltypes incluidos (con firma Masopust y >=5 celulas): ",
        length(celltypes_with_sig), " / ", length(immune_sigs))
message(paste(celltypes_with_sig, collapse = ", "))

excluded <- setdiff(names(celltype_counts), celltypes_with_sig)
if (length(excluded) > 0) {
  message("\nExcluidos del heatmap (sin firma Masopust definida, o <5 celulas): ",
          paste(excluded, collapse = ", "))
}

# =============================================================================
# PASO 2: asignar cada gen a UN bloque (el primer celltype de la lista en
#         el que aparece, entre los celltypes incluidos)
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

message("\nTotal genes en el heatmap (union de firmas, un bloque por gen): ", nrow(gene_block_df))

# =============================================================================
# PASO 3: seleccionar celulas (downsample por celltype para legibilidad) y
#         escalar expresion (z-score por gen, estilo DoHeatmap de Seurat)
# =============================================================================
set.seed(1234)
cells_selected <- unlist(lapply(celltypes_with_sig, function(ct) {
  cells_ct <- colnames(immune)[immune$consensus_celltype == ct]
  if (length(cells_ct) > MAX_CELLS_PER_CELLTYPE) {
    sample(cells_ct, MAX_CELLS_PER_CELLTYPE)
  } else cells_ct
}))

sub_immune <- subset(immune, cells = cells_selected)
sub_immune <- ScaleData(sub_immune, features = gene_block_df$gene, verbose = FALSE)
mat <- GetAssayData(sub_immune, layer = "scale.data")[gene_block_df$gene, cells_selected, drop = FALSE]
mat[mat > 2.5] <- 2.5   # cap para evitar que outliers dominen la escala de color
mat[mat < -2.5] <- -2.5

col_celltype <- factor(sub_immune$consensus_celltype[cells_selected], levels = celltypes_with_sig)

# Ordenar columnas por bloque de celltype (como en la figura de referencia)
col_order <- order(col_celltype)
mat <- mat[, col_order, drop = FALSE]
col_celltype_ordered <- col_celltype[col_order]

# Anotaciones inferiores: niche_group / status, si existen
bottom_ann_df <- data.frame(row.names = colnames(mat))
if ("status" %in% colnames(sub_immune@meta.data)) {
  bottom_ann_df$Status <- sub_immune$status[colnames(mat)]
}
if ("sample" %in% colnames(sub_immune@meta.data)) {
  bottom_ann_df$Niche <- sub_immune$sample[colnames(mat)]
}

bottom_ann <- HeatmapAnnotation(
  df = bottom_ann_df,
  col = list(
    Status = setNames(c("#E41A1C", "#377EB8"), c("metastasis", "nonmetastasis")),
    Niche  = setNames(c("#66C2A5", "#FC8D62"), c("Niche", "Nonniche"))
  ),
  which = "column",
  annotation_name_side = "left",
  simple_anno_size = unit(3, "mm")
)

# =============================================================================
# PASO 4: dibujar
# =============================================================================
draw_ht <- function() {
  draw(Heatmap(
    mat, name = "Z-score\n(expresion)",
    col = colorRamp2(c(-2.5, 0, 2.5), c("#4D9221", "white", "#C51B7D")),  # estilo verde-magenta como la figura
    column_split = col_celltype_ordered,
    row_split = gene_block_df$block,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    cluster_column_slices = FALSE,
    cluster_row_slices = FALSE,
    show_column_names = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 6, fontface = "italic"),
    column_title_gp = gpar(fontsize = 8, fontface = "bold"),
    column_title_rot = 45,
    row_title_gp = gpar(fontsize = 0),   # los nombres de gen ya identifican el bloque
    bottom_annotation = bottom_ann,
    row_gap = unit(1.5, "mm"),
    column_gap = unit(1, "mm"),
    border = TRUE
  ))
}

save_heatmap_multi(draw_ht, "figures_immune_niche/HEATMAP_genes_x_celltype_masopust",
                    width = max(12, length(celltypes_with_sig) * 1.3),
                    height = max(10, 0.13 * nrow(gene_block_df) + 3))

write.csv(gene_block_df, "TABLE_immune_gene_celltype_blocks.csv", row.names = FALSE)

message("\n============================================================")
message("LISTO:")
message("  TABLE_immune_gene_celltype_blocks.csv  (que gen esta en que bloque)")
message("  figures_immune_niche/HEATMAP_genes_x_celltype_masopust.pdf/.svg/.tiff")
message("============================================================")
