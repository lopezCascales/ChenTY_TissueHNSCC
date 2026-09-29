# =============================================================================
# HEATMAP DE DETs -- normalizacion pseudobulk tipo DESeq2 (rlog) +
# significancia de limma (ya calculada), con nombres de gen y escala fija
# de color -3/+3
# =============================================================================
# LOGICA (igual que antes, restaurada):
#   - SIGNIFICANCIA (barra negro/blanco) = limma, YA CALCULADO en
#     DE_results/scores_combined_<comparacion>.rds, con padj<CUTOFFpadj y
#     |log2FC|>CUTOFFfc. No se recalcula.
#   - VALORES DEL HEATMAP = pseudobulk real (suma de counts crudos por
#     muestra x grupo4) normalizado con DESeq2::rlog(); el log2FC de cada
#     comparacion es la diferencia de medias rlog entre sus 2 grupos.
#   - CAMBIOS respecto a la version anterior: se muestran los nombres de
#     gen en el heatmap, y la escala de color esta fija en -3/+3 (en vez
#     de escalar dinamicamente al maximo de los datos), para que el color
#     sea comparable entre corridas/figuras.
#
# Requiere: DESeq2 (BiocManager::install("DESeq2")), y DE_results/ con las
# 4 comparaciones ya calculadas (scripts 10 y 17).

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
MIN_CELLS_PSEUDOBULK <- 5
COLOR_SCALE_LIMIT <- 3   # escala fija: -3 a +3

COMPARISONS <- c("malig_meta_vs_malig_nonmeta", "malig_meta_vs_normal_meta",
                  "normal_meta_vs_normal_nonmeta", "malig_meta_vs_normal_nonmeta")
COMPARISON_LABELS <- c("Malig.meta vs\nMalig.nonmeta", "Malig.meta vs\nNormal.meta",
                        "Normal.meta vs\nNormal.nonmeta", "Malig.meta vs\nNormal.nonmeta")
COMPARISON_GROUPS <- list(
  malig_meta_vs_malig_nonmeta    = c("Malignant - metastasis", "Malignant - nonmetastasis"),
  malig_meta_vs_normal_meta      = c("Malignant - metastasis", "Normal - metastasis"),
  normal_meta_vs_normal_nonmeta  = c("Normal - metastasis",    "Normal - nonmetastasis"),
  malig_meta_vs_normal_nonmeta   = c("Malignant - metastasis", "Normal - nonmetastasis")
)

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_heatmap_multi <- function(draw_fun, filename_base, width = 10, height = 12, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# PASO 1: DETs por comparacion (limma, ya calculado) + union
# =============================================================================
scores_list <- lapply(COMPARISONS, function(nm) readRDS(file.path("DE_results", paste0("scores_combined_", nm, ".rds"))))
names(scores_list) <- COMPARISONS

DETs_per_comparison <- lapply(scores_list, function(df) {
  df %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc) %>% pull(gene)
})
union_DETs <- unique(unlist(DETs_per_comparison))
message("DETs por comparacion (limma, ya calculado):")
for (nm in COMPARISONS) message("  ", nm, ": ", length(DETs_per_comparison[[nm]]))
message("Union de DETs (filas del heatmap): ", length(union_DETs))

# =============================================================================
# PASO 2: PSEUDOBULK (suma de counts crudos por muestra x group4)
# =============================================================================
tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

MALIGNANT_COL <- "scMalignantFinder_prediction"
STATUS_COL    <- "status"
SAMPLE_COL    <- "orig.ident"

tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                  as.character(tumor@meta.data[[STATUS_COL]]))

counts <- GetAssayData(tumor, layer = "counts")[union_DETs, , drop = FALSE]
sample_ids <- as.character(tumor@meta.data[[SAMPLE_COL]])
group4_ids <- as.character(tumor@meta.data$group4)
pb_unit <- paste0(sample_ids, "__", group4_ids)

unit_counts <- table(pb_unit)
units_keep <- names(unit_counts)[unit_counts >= MIN_CELLS_PSEUDOBULK]
message("\nPseudo-muestras (muestra x grupo4) con >=", MIN_CELLS_PSEUDOBULK, " celulas: ",
        length(units_keep), " / ", length(unit_counts))

pb_counts <- sapply(units_keep, function(u) Matrix::rowSums(counts[, pb_unit == u, drop = FALSE]))
colnames(pb_counts) <- units_keep

pb_coldata <- data.frame(
  unit = units_keep,
  sample = sub("__.*$", "", units_keep),
  group4 = sub("^.*__", "", units_keep),
  row.names = units_keep
)
pb_coldata$group4 <- factor(pb_coldata$group4, levels = unique(pb_coldata$group4))
print(table(pb_coldata$group4))

# =============================================================================
# PASO 3: DESeq2 rlog sobre el pseudobulk
# =============================================================================
dds <- DESeqDataSetFromMatrix(countData = round(pb_counts), colData = pb_coldata, design = ~ group4)
dds <- estimateSizeFactors(dds)
rld <- rlog(dds, blind = FALSE)
rlog_mat <- assay(rld)

write.csv(as.data.frame(rlog_mat), "TABLE_pseudobulk_rlog_matrix.csv")

# =============================================================================
# PASO 4: log2FC de visualizacion (diferencia de medias rlog por grupo4)
# =============================================================================
group4_mean_rlog <- sapply(levels(pb_coldata$group4), function(g) {
  units_g <- rownames(pb_coldata)[pb_coldata$group4 == g]
  if (length(units_g) == 1) return(rlog_mat[, units_g])
  rowMeans(rlog_mat[, units_g, drop = FALSE])
})
rownames(group4_mean_rlog) <- rownames(rlog_mat)

logfc_rlog_mat <- sapply(COMPARISONS, function(nm) {
  g1 <- COMPARISON_GROUPS[[nm]][1]; g2 <- COMPARISON_GROUPS[[nm]][2]
  if (!(g1 %in% colnames(group4_mean_rlog)) || !(g2 %in% colnames(group4_mean_rlog))) {
    return(rep(NA_real_, nrow(group4_mean_rlog)))
  }
  group4_mean_rlog[, g1] - group4_mean_rlog[, g2]
})
rownames(logfc_rlog_mat) <- rownames(group4_mean_rlog)
colnames(logfc_rlog_mat) <- COMPARISON_LABELS
logfc_rlog_mat[is.na(logfc_rlog_mat)] <- 0

write.csv(as.data.frame(logfc_rlog_mat), "TABLE_DETs_heatmap_log2FC_rlog.csv")

# =============================================================================
# PASO 5: matriz de significancia (DET si/no por comparacion, de limma)
# =============================================================================
sig_mat <- sapply(COMPARISONS, function(nm) union_DETs %in% DETs_per_comparison[[nm]])
rownames(sig_mat) <- union_DETs
colnames(sig_mat) <- COMPARISON_LABELS
write.csv(as.data.frame(sig_mat), "TABLE_DETs_heatmap_significance_matrix.csv")

# =============================================================================
# PASO 6: clustering jerarquico + bloques
# =============================================================================
N_CLUSTERS <- 6

hc <- hclust(dist(logfc_rlog_mat), method = "ward.D2")
row_clusters <- cutree(hc, k = N_CLUSTERS)
message("\nTamano de cada bloque/cluster:")
print(table(row_clusters))

row_order <- order(row_clusters, -rowMeans(abs(logfc_rlog_mat)))
logfc_ordered <- logfc_rlog_mat[row_order, , drop = FALSE]
sig_ordered   <- sig_mat[row_order, , drop = FALSE]
cluster_ordered <- row_clusters[row_order]

# --- Tabla de correspondencia gen <-> fila del heatmap <-> cluster --------
gene_table <- data.frame(
  row_position = seq_along(row_order),
  gene         = rownames(logfc_ordered),
  cluster      = cluster_ordered
)
gene_table <- cbind(gene_table, as.data.frame(logfc_ordered))
colnames(gene_table)[4:7] <- paste0("log2FC_", make.names(COMPARISON_LABELS))
gene_table <- cbind(gene_table, as.data.frame(sig_ordered))
colnames(gene_table)[8:11] <- paste0("DET_", make.names(COMPARISON_LABELS))
write.csv(gene_table, "TABLE_DETs_heatmap_gene_order.csv", row.names = FALSE)
message("Tabla gen <-> fila <-> cluster guardada: TABLE_DETs_heatmap_gene_order.csv")

# =============================================================================
# PASO 7: dibujar heatmap -- CON nombres de gen y escala fija -3/+3
# =============================================================================
sig_colors_list <- lapply(seq_len(ncol(sig_ordered)), function(i) c("TRUE" = "black", "FALSE" = "white"))
names(sig_colors_list) <- colnames(sig_ordered)

left_ann <- rowAnnotation(
  df = as.data.frame(sig_ordered),
  col = sig_colors_list,
  show_legend = FALSE,
  simple_anno_size = unit(3, "mm"),
  annotation_name_rot = 45,
  annotation_name_gp = gpar(fontsize = 7)
)

# Escala de color FIJA en -3/+3 (valores fuera de rango se saturan al
# color extremo, no se recortan del heatmap)
col_fun <- colorRamp2(c(-COLOR_SCALE_LIMIT, 0, COLOR_SCALE_LIMIT),
                       c("#2166AC", "white", "#B2182B"))

draw_dets_ht <- function() {
  draw(Heatmap(
    logfc_ordered, name = "log2FC\n(rlog)",
    col = col_fun,
    left_annotation = left_ann,
    row_split = cluster_ordered,
    cluster_rows = TRUE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    row_names_gp = gpar(fontsize = 5.5),
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    row_title_gp = gpar(fontsize = 9),
    column_title = paste0("DETs (union de las 4 comparaciones) -- log2FC pseudobulk (rlog), escala fija [-",
                           COLOR_SCALE_LIMIT, ", ", COLOR_SCALE_LIMIT, "]"),
    column_title_gp = gpar(fontsize = 11, fontface = "bold")
  ))
}

save_heatmap_multi(draw_dets_ht, "figures_fibroblast_CAF/HEATMAP_DETs_pseudobulk_rlog",
                    width = 11, height = min(60, max(8, 0.09 * length(union_DETs) + 4)))

if (length(union_DETs) > 400) {
  message("\nAVISO: ", length(union_DETs), " DETs es un numero grande para leer nombres de ",
          "gen individuales en una sola figura, aunque tecnicamente esten todos impresos. ",
          "Si quieres una version legible, filtra antes a un subconjunto (p.ej. los genes CAF, ",
          "o los top N por |log2FC|) y pasa ese vector como 'union_DETs' en vez de la union completa.")
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_pseudobulk_rlog_matrix.csv")
message("  TABLE_DETs_heatmap_log2FC_rlog.csv")
message("  TABLE_DETs_heatmap_significance_matrix.csv")
message("  TABLE_DETs_heatmap_gene_order.csv")
message("  figures_fibroblast_CAF/HEATMAP_DETs_pseudobulk_rlog.pdf/.svg/.tiff")
message("============================================================")
