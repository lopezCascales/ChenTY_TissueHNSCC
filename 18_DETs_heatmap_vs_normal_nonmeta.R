# =============================================================================
# HEATMAP DE DETs -- celula a celula (SIN pseudobulk), referencia fija =
# Normal - nonmetastasis (equivalente al "Sal" / baseline de la figura de
# referencia), significancia de limma ya calculada + bloques por clustering
# =============================================================================
# LOGICA:
#   - REFERENCIA FIJA: "Normal - nonmetastasis" es el baseline (como "Sal"
#     en tu figura) -- las otras 3 condiciones (Malignant-metastasis,
#     Malignant-nonmetastasis, Normal-metastasis) se comparan cada una
#     contra ESE MISMO grupo, no entre si. Por eso el RowMeans/log2FC de
#     cada columna se calcula siempre restando la media de expresion de
#     "Normal - nonmetastasis".
#   - SIGNIFICANCIA (barra negro/blanco) = limma, celula a celula, con los
#     mismos cutoffs de siempre (padj<0.05, |log2FC|>log2(1.1)). Para
#     "Malignant-nonmetastasis vs Normal-nonmetastasis" no existia esa
#     comparacion en DE_results/ -- se calcula aqui si hace falta (misma
#     funcion y metodologia que en el script 10/17: limma celula-a-celula,
#     Wilcoxon via presto, LR, LSVC).
#   - VALORES DEL HEATMAP (log2FC de visualizacion) = calculados sobre los
#     datos log-normalizados de Seurat (layer="data", el MISMO dato que usa
#     limma para la significancia -- sin pseudobulk). Ojo: Seurat normaliza
#     con logaritmo NATURAL (ln), no log2 -- se convierte dividiendo por
#     ln(2) para que el heatmap este realmente en unidades de log2FC.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(limma)
library(presto)
library(ComplexHeatmap)
library(circlize)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_fibroblast_CAF", showWarnings = FALSE)

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
REF_GROUP  <- "Normal - nonmetastasis"

save_heatmap_multi <- function(draw_fun, filename_base, width = 9, height = 12, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# PASO 0: cargar tumor + group4
# =============================================================================
tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

MALIGNANT_COL <- "scMalignantFinder_prediction"
STATUS_COL    <- "status"
tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                  as.character(tumor@meta.data[[STATUS_COL]]))

# Las 3 comparaciones, TODAS contra la misma referencia (Normal-nonmetastasis)
COMPARISONS <- c("malig_nonmeta_vs_normal_nonmeta",
                  "normal_meta_vs_normal_nonmeta",
                  "malig_meta_vs_normal_nonmeta")
COMPARISON_LABELS <- c("Malig.nonmeta\nvs Normal.nonmeta",
                        "Normal.meta\nvs Normal.nonmeta",
                        "Malig.meta\nvs Normal.nonmeta")
COMPARISON_GROUPS <- list(
  malig_nonmeta_vs_normal_nonmeta = c("Malignant - nonmetastasis", REF_GROUP),
  normal_meta_vs_normal_nonmeta   = c("Normal - metastasis",       REF_GROUP),
  malig_meta_vs_normal_nonmeta    = c("Malignant - metastasis",    REF_GROUP)
)

# =============================================================================
# PASO 1: calcular con limma (celula a celula) la comparacion que falte
# =============================================================================
run_de_comparison <- function(seurat_obj, group_col, group1, group2,
                               comparison_name, min_pct_expr = 0.1, n_candidate_genes = 500) {
  message("\n========== DE: ", comparison_name, " (", group1, " vs ", group2, ") ==========")
  keep_cells <- seurat_obj@meta.data[[group_col]] %in% c(group1, group2)
  sub_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[keep_cells])
  sub_obj@meta.data[[group_col]] <- factor(as.character(sub_obj@meta.data[[group_col]]),
                                            levels = c(group2, group1))
  message("Celulas: ", sum(sub_obj@meta.data[[group_col]] == group1), " (", group1, ") vs ",
          sum(sub_obj@meta.data[[group_col]] == group2), " (", group2, ")")

  DefaultAssay(sub_obj) <- "RNA"
  counts <- GetAssayData(sub_obj, layer = "counts")
  pct_expr <- Matrix::rowMeans(counts > 0)
  genes_keep <- names(pct_expr)[pct_expr >= min_pct_expr]

  norm_data <- GetAssayData(sub_obj, layer = "data")[genes_keep, , drop = FALSE]
  group_factor <- factor(as.character(sub_obj@meta.data[[group_col]]), levels = c(group2, group1))
  design <- model.matrix(~ group_factor)
  colnames(design) <- c("Intercept", "group1_vs_group2")
  fit <- eBayes(lmFit(as.matrix(norm_data), design))
  limma_res <- topTable(fit, coef = "group1_vs_group2", number = Inf, sort.by = "none")
  limma_res$gene <- rownames(limma_res)
  limma_res <- limma_res %>% transmute(gene, limma_logFC = logFC, limma_pval = P.Value, limma_padj = adj.P.Val)

  wilcox_all <- presto::wilcoxauc(sub_obj, group_by = group_col)
  wilcox_res <- wilcox_all %>% filter(group == group1, feature %in% genes_keep) %>%
    transmute(gene = feature, wilcox_logFC = logFC, wilcox_pval = pval, wilcox_padj = padj)

  scores_combined <- limma_res %>% inner_join(wilcox_res, by = "gene") %>%
    filter(!is.na(limma_padj), !is.na(wilcox_padj))

  candidate_genes <- scores_combined %>% filter(limma_padj < 0.1 | wilcox_padj < 0.1) %>% pull(gene)
  candidate_genes <- head(candidate_genes[order(
    pmin(scores_combined$limma_padj[match(candidate_genes, scores_combined$gene)],
         scores_combined$wilcox_padj[match(candidate_genes, scores_combined$gene)]))],
    n_candidate_genes)

  norm_data_cand <- GetAssayData(sub_obj, layer = "data")[candidate_genes, , drop = FALSE]
  y_bin <- as.integer(sub_obj@meta.data[[group_col]] == group1)
  LR_pvals <- sapply(candidate_genes, function(g) {
    x <- as.numeric(norm_data_cand[g, ])
    if (sd(x) == 0) return(NA_real_)
    fit_lr <- tryCatch(glm(y_bin ~ x, family = binomial()), error = function(e) NULL)
    if (is.null(fit_lr)) return(NA_real_)
    coef(summary(fit_lr))["x", "Pr(>|z|)"]
  })
  LR_padj <- p.adjust(LR_pvals, method = "BH")
  scores_combined$LR_selected <- scores_combined$gene %in% names(LR_padj)[!is.na(LR_padj) & LR_padj < CUTOFFpadj]

  X <- scale(t(as.matrix(norm_data_cand))); X[is.na(X)] <- 0
  lsvc_fit <- tryCatch(LiblineaR::LiblineaR(data = X, target = y_bin, type = 5, cost = 1, bias = TRUE),
                        error = function(e) NULL)
  LSVC_genes <- if (!is.null(lsvc_fit)) {
    coefs <- lsvc_fit$W[1, seq_len(ncol(X))]; names(coefs) <- colnames(X)
    names(coefs)[abs(coefs) > 1e-8]
  } else character(0)
  scores_combined$LSVC_selected <- scores_combined$gene %in% LSVC_genes

  saveRDS(scores_combined, file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds")))
  scores_combined
}

for (nm in COMPARISONS) {
  path <- file.path("DE_results", paste0("scores_combined_", nm, ".rds"))
  if (!file.exists(path)) {
    g <- COMPARISON_GROUPS[[nm]]
    run_de_comparison(tumor, "group4", g[1], g[2], nm)
  } else {
    message(nm, " ya existe en DE_results/, no se recalcula.")
  }
}

# =============================================================================
# PASO 2: DETs por comparacion (limma, ya calculado) + union para las filas
# =============================================================================
scores_list <- lapply(COMPARISONS, function(nm) readRDS(file.path("DE_results", paste0("scores_combined_", nm, ".rds"))))
names(scores_list) <- COMPARISONS

DETs_per_comparison <- lapply(scores_list, function(df) {
  df %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc) %>% pull(gene)
})
union_DETs <- unique(unlist(DETs_per_comparison))

message("\nDETs por comparacion (limma, ref = ", REF_GROUP, "):")
for (nm in COMPARISONS) message("  ", nm, ": ", length(DETs_per_comparison[[nm]]))
message("Union de DETs (filas del heatmap): ", length(union_DETs))

# =============================================================================
# PASO 3: valores del heatmap -- log2FC celula-a-celula vs REF_GROUP,
#         calculado sobre los datos log-normalizados de Seurat (SIN
#         pseudobulk), convertidos de ln a log2
# =============================================================================
expr_df <- FetchData(tumor, vars = c(union_DETs, "group4"))

mean_expr_by_group <- expr_df %>%
  group_by(group4) %>%
  summarise(across(all_of(union_DETs), mean), .groups = "drop") %>%
  column_to_rownames("group4") %>%
  t()
# Seurat normaliza en ln -- se convierte a log2 dividiendo por ln(2)
mean_expr_by_group_log2 <- mean_expr_by_group / log(2)

logfc_mat <- sapply(COMPARISONS, function(nm) {
  g1 <- COMPARISON_GROUPS[[nm]][1]
  mean_expr_by_group_log2[, g1] - mean_expr_by_group_log2[, REF_GROUP]
})
rownames(logfc_mat) <- rownames(mean_expr_by_group_log2)
colnames(logfc_mat) <- COMPARISON_LABELS

write.csv(as.data.frame(logfc_mat), "TABLE_DETs_heatmap_log2FC_vs_normal_nonmeta.csv")

# =============================================================================
# PASO 4: matriz de significancia (DET si/no por comparacion, de limma)
# =============================================================================
sig_mat <- sapply(COMPARISONS, function(nm) union_DETs %in% DETs_per_comparison[[nm]])
rownames(sig_mat) <- union_DETs
colnames(sig_mat) <- COMPARISON_LABELS
write.csv(as.data.frame(sig_mat), "TABLE_DETs_heatmap_significance_matrix.csv")

# =============================================================================
# PASO 5: clustering jerarquico + bloques
# =============================================================================
N_CLUSTERS <- 6

hc <- hclust(dist(logfc_mat), method = "ward.D2")
row_clusters <- cutree(hc, k = N_CLUSTERS)

message("\nTamano de cada bloque/cluster:")
print(table(row_clusters))

row_order <- order(row_clusters, -rowMeans(abs(logfc_mat)))
logfc_ordered <- logfc_mat[row_order, , drop = FALSE]
sig_ordered   <- sig_mat[row_order, , drop = FALSE]
cluster_ordered <- row_clusters[row_order]

# --- Tabla de correspondencia gen <-> fila del heatmap <-> cluster ---------
gene_table <- data.frame(
  row_position = seq_along(row_order),
  gene         = rownames(logfc_ordered),
  cluster      = cluster_ordered
)
gene_table <- cbind(gene_table, as.data.frame(logfc_ordered))
colnames(gene_table)[4:6] <- paste0("log2FC_", make.names(COMPARISON_LABELS))
gene_table <- cbind(gene_table, as.data.frame(sig_ordered))
colnames(gene_table)[7:9] <- paste0("DET_", make.names(COMPARISON_LABELS))

write.csv(gene_table, "TABLE_DETs_heatmap_gene_order.csv", row.names = FALSE)
message("\nTabla gen <-> fila <-> cluster guardada: TABLE_DETs_heatmap_gene_order.csv")

# Mostrar nombres de gen en el heatmap solo si es un numero manejable
# (con muchos DETs, imprimirlos todos hace el heatmap ilegible -- en ese
# caso usa la tabla de arriba para identificar cada fila por su cluster
# y posicion)
SHOW_ROW_NAMES <- length(union_DETs) <= 150

# =============================================================================
# PASO 6: dibujar heatmap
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

draw_dets_ht <- function() {
  draw(Heatmap(
    logfc_ordered, name = "log2FC\n(vs Normal.nonmeta)",
    col = colorRamp2(c(-max(abs(logfc_ordered)), 0, max(abs(logfc_ordered))),
                      c("#2166AC", "white", "#B2182B")),
    left_annotation = left_ann,
    row_split = cluster_ordered,
    cluster_rows = TRUE,
    cluster_row_slices = FALSE,
    cluster_columns = FALSE,
    show_row_names = SHOW_ROW_NAMES,
    row_names_gp = gpar(fontsize = 6),
    column_names_gp = gpar(fontsize = 9, fontface = "bold"),
    row_title_gp = gpar(fontsize = 9),
    column_title = paste0("DETs vs referencia fija (", REF_GROUP, ") -- log2FC celula-a-celula"),
    column_title_gp = gpar(fontsize = 11, fontface = "bold")
  ))
}

save_heatmap_multi(draw_dets_ht, "figures_fibroblast_CAF/HEATMAP_DETs_vs_normal_nonmeta",
                    width = 9, height = max(8, 0.02 * length(union_DETs) + 4))

message("\n============================================================")
message("LISTO:")
message("  TABLE_DETs_heatmap_log2FC_vs_normal_nonmeta.csv")
message("  TABLE_DETs_heatmap_significance_matrix.csv")
message("  TABLE_DETs_heatmap_gene_order.csv  (gen <-> fila <-> cluster, en el orden del heatmap)")
message("  figures_fibroblast_CAF/HEATMAP_DETs_vs_normal_nonmeta.pdf/.svg/.tiff")
message("============================================================")
