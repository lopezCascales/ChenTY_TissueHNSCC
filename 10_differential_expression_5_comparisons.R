# =============================================================================
# DIFFERENTIAL EXPRESSION -- 5 comparaciones x 4 metodos (limma/Wilcoxon/LR/LSVC)
# =============================================================================
# Genera "scores_combined" y "our_consensus" (gene_lists) PARA CADA UNA de
# las 5 comparaciones pedidas, y los guarda en disco en ./DE_results/. Los
# scripts posteriores (04 en adelante) leen de ahi en vez de asumir que
# esas variables ya existen en el entorno de R.
#
# Comparaciones:
#   1. tumor_status                    : tumor, metastasis vs nonmetastasis
#   2. immune_status                   : immune, metastasis vs nonmetastasis
#   3. malig_meta_vs_normal_meta       : tumor, Malignant-metastasis vs Normal-metastasis
#   4. malig_meta_vs_malig_nonmeta     : tumor, Malignant-metastasis vs Malignant-nonmetastasis
#   5. malig_meta_vs_normal_nonmeta    : tumor, Malignant-metastasis vs Normal-nonmetastasis
#
# METODOS (por que cada uno se calcula como se calcula):
#   A) limma A NIVEL DE CELULA, sobre los datos log-normalizados (cada
#      celula entra como una "muestra" en el design matrix -- sin
#      agregacion por paciente/muestra). NOTA: esto trata cada celula como
#      una observacion independiente (pseudoreplicacion), lo que infla la
#      potencia estadistica frente a un diseno pseudobulk-por-muestra; se
#      usa asi a proposito para mantener la misma metodologia del script
#      original.
#   B) Wilcoxon a nivel de celula, via el paquete "presto" (mismo motor que
#      usa Seurat::FindMarkers por debajo, pero mucho mas rapido).
#   C) Regresion logistica (LR) por gen, celula a celula, PERO solo sobre
#      los genes que ya pasaron limma o Wilcoxon (si se corriera sobre los
#      ~20k genes del genoma completo, tardaria horas sin aportar mucho mas).
#   D) LSVC (Support Vector Classifier lineal) -- a diferencia de los 3
#      anteriores (que son gen-por-gen, univariantes), este es un modelo
#      MULTIVARIANTE con regularizacion L1 (LiblineaR type=5) sobre el
#      subconjunto de genes candidatos. La regularizacion L1 fuerza a 0 los
#      coeficientes de los genes menos informativos una vez que ya se tiene
#      en cuenta la correlacion entre genes -- los que sobreviven con
#      coeficiente distinto de 0 son la seleccion LSVC.
#   Consenso = genes que pasan los 4 filtros a la vez.
#
# SETUP (paquetes que probablemente falten):
#   install.packages("BiocManager")
#   BiocManager::install(c("limma", "edgeR"))
#   remotes::install_github("immunogenomics/presto")
#   install.packages("LiblineaR")

library(Seurat)
library(dplyr)
library(tidyr)
library(Matrix)
library(limma)
library(presto)
library(LiblineaR)
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_DE_comparison", showWarnings = FALSE)

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
SAMPLE_COL <- "orig.ident"   # columna de muestra/paciente -- ajusta si difiere

# -----------------------------------------------------------------------
# PASO 0: cargar objetos y construir "group4" (malignancy x status) en tumor
# -----------------------------------------------------------------------
tumor  <- readRDS("Tumor_6samples_multiAnnotated.rds")
immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")

MALIGNANT_COL <- "scMalignantFinder_prediction"
GROUP_COL     <- "status"

tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                  as.character(tumor@meta.data[[GROUP_COL]]))

# =============================================================================
# FUNCION PRINCIPAL: corre los 4 metodos para UNA comparacion (group1 vs group2)
# =============================================================================
run_de_comparison <- function(seurat_obj, group_col, group1, group2,
                               comparison_name, sample_col = SAMPLE_COL,
                               min_pct_expr = 0.1, n_candidate_genes = 500) {

  message("\n========== DE: ", comparison_name, " (", group1, " vs ", group2, ") ==========")

  # --- Subset a los 2 grupos de interes -----------------------------------
  keep_cells <- seurat_obj@meta.data[[group_col]] %in% c(group1, group2)
  sub_obj <- subset(seurat_obj, cells = colnames(seurat_obj)[keep_cells])
  sub_obj@meta.data[[group_col]] <- factor(as.character(sub_obj@meta.data[[group_col]]),
                                            levels = c(group2, group1))  # group2 = referencia

  message("Celulas: ", sum(sub_obj@meta.data[[group_col]] == group1), " (", group1, ") vs ",
          sum(sub_obj@meta.data[[group_col]] == group2), " (", group2, ")")
  print(table(sub_obj@meta.data[[sample_col]], sub_obj@meta.data[[group_col]]))

  DefaultAssay(sub_obj) <- "RNA"
  counts <- GetAssayData(sub_obj, layer = "counts")

  pct_expr <- Matrix::rowMeans(counts > 0)
  genes_keep <- names(pct_expr)[pct_expr >= min_pct_expr]
  counts <- counts[genes_keep, ]
  message("Genes tras filtro de expresion minima (>=", min_pct_expr * 100, "% celulas): ",
          length(genes_keep))

  # -----------------------------------------------------------------------
  # A) limma A NIVEL DE CELULA (datos log-normalizados), sin pseudobulk --
  #    cada celula entra como una "muestra" en el design matrix.
  # -----------------------------------------------------------------------
  norm_data <- GetAssayData(sub_obj, layer = "data")[genes_keep, , drop = FALSE]
  group_factor <- factor(as.character(sub_obj@meta.data[[group_col]]),
                          levels = c(group2, group1))

  design <- model.matrix(~ group_factor)
  colnames(design) <- c("Intercept", "group1_vs_group2")

  fit <- lmFit(as.matrix(norm_data), design)
  fit <- eBayes(fit)
  limma_res <- topTable(fit, coef = "group1_vs_group2", number = Inf, sort.by = "none")
  limma_res$gene <- rownames(limma_res)
  limma_res <- limma_res %>%
    transmute(gene, limma_logFC = logFC, limma_pval = P.Value, limma_padj = adj.P.Val)

  # -----------------------------------------------------------------------
  # B) Wilcoxon a nivel de celula (presto)
  # -----------------------------------------------------------------------
  wilcox_all <- presto::wilcoxauc(sub_obj, group_by = group_col)
  wilcox_res <- wilcox_all %>%
    filter(group == group1, feature %in% genes_keep) %>%
    transmute(gene = feature, wilcox_logFC = logFC, wilcox_pval = pval, wilcox_padj = padj)

  # -----------------------------------------------------------------------
  # Unir A + B
  # -----------------------------------------------------------------------
  scores_combined <- limma_res %>%
    inner_join(wilcox_res, by = "gene") %>%
    filter(!is.na(limma_padj), !is.na(wilcox_padj))

  # -----------------------------------------------------------------------
  # C) Regresion logistica por gen -- SOLO sobre genes candidatos (los que
  #    ya son nominalmente significativos por limma O wilcoxon), para que
  #    sea computacionalmente viable
  # -----------------------------------------------------------------------
  candidate_genes <- scores_combined %>%
    filter(limma_padj < 0.1 | wilcox_padj < 0.1) %>%
    pull(gene)
  candidate_genes <- head(candidate_genes[order(
    pmin(scores_combined$limma_padj[match(candidate_genes, scores_combined$gene)],
         scores_combined$wilcox_padj[match(candidate_genes, scores_combined$gene)]))],
    n_candidate_genes)

  message("Genes candidatos para LR/LSVC (limma o wilcoxon nominal <0.1, top ",
          n_candidate_genes, "): ", length(candidate_genes))

  norm_data <- GetAssayData(sub_obj, layer = "data")[candidate_genes, , drop = FALSE]
  y_bin <- as.integer(sub_obj@meta.data[[group_col]] == group1)  # 1 = group1, 0 = group2

  LR_pvals <- sapply(candidate_genes, function(g) {
    x <- as.numeric(norm_data[g, ])
    if (sd(x) == 0) return(NA_real_)
    fit_lr <- tryCatch(glm(y_bin ~ x, family = binomial()), error = function(e) NULL)
    if (is.null(fit_lr)) return(NA_real_)
    coef(summary(fit_lr))["x", "Pr(>|z|)"]
  })
  LR_padj <- p.adjust(LR_pvals, method = "BH")
  LR_selected_genes <- names(LR_padj)[!is.na(LR_padj) & LR_padj < CUTOFFpadj]

  scores_combined$LR_selected <- scores_combined$gene %in% LR_selected_genes

  # -----------------------------------------------------------------------
  # D) LSVC -- SVM lineal con regularizacion L1 (LiblineaR type=5), sobre
  #    los mismos genes candidatos. Modelo MULTIVARIANTE (no gen por gen):
  #    la L1 fuerza a 0 los coeficientes de genes redundantes/poco
  #    informativos una vez consideradas las correlaciones entre genes.
  # -----------------------------------------------------------------------
  X <- t(as.matrix(norm_data))
  X_scaled <- scale(X)
  X_scaled[is.na(X_scaled)] <- 0  # genes sin varianza tras el subset -> 0

  lsvc_fit <- tryCatch(
    LiblineaR(data = X_scaled, target = y_bin, type = 5, cost = 1, bias = TRUE),
    error = function(e) { message("LiblineaR fallo: ", e$message); NULL }
  )

  if (!is.null(lsvc_fit)) {
    lsvc_coefs <- lsvc_fit$W[1, seq_len(ncol(X_scaled))]
    names(lsvc_coefs) <- colnames(X_scaled)
    LSVC_selected_genes <- names(lsvc_coefs)[abs(lsvc_coefs) > 1e-8]
  } else {
    LSVC_selected_genes <- character(0)
  }

  scores_combined$LSVC_selected <- scores_combined$gene %in% LSVC_selected_genes

  # -----------------------------------------------------------------------
  # Gene lists finales (A / A+B / A+B+C / consenso A+B+C+D)
  # -----------------------------------------------------------------------
  genes_limma <- scores_combined %>%
    filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc) %>% pull(gene) %>% unique()

  genes_limma_wilcox <- scores_combined %>%
    filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc,
           wilcox_padj < CUTOFFpadj, abs(wilcox_logFC) > CUTOFFfc) %>% pull(gene) %>% unique()

  genes_limma_wilcox_lr <- scores_combined %>%
    filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc,
           wilcox_padj < CUTOFFpadj, abs(wilcox_logFC) > CUTOFFfc,
           LR_selected == TRUE) %>% pull(gene) %>% unique()

  genes_consensus <- scores_combined %>%
    filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc,
           wilcox_padj < CUTOFFpadj, abs(wilcox_logFC) > CUTOFFfc,
           LR_selected == TRUE, LSVC_selected == TRUE) %>% pull(gene) %>% unique()

  gene_lists <- list(
    "limma" = genes_limma, "limma + Wilcoxon" = genes_limma_wilcox,
    "limma + Wilcoxon + LR" = genes_limma_wilcox_lr,
    "Consensus (4 methods)" = genes_consensus
  )

  for (nm in names(gene_lists))
    message(sprintf("  %-25s n = %d", nm, length(gene_lists[[nm]])))

  # --- Guardar en disco ---------------------------------------------------
  saveRDS(scores_combined, file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds")))
  saveRDS(gene_lists,      file.path("DE_results", paste0("gene_lists_", comparison_name, ".rds")))
  saveRDS(genes_consensus, file.path("DE_results", paste0("consensus_", comparison_name, ".rds")))
  write.csv(scores_combined, file.path("DE_results", paste0("TABLE_scores_combined_", comparison_name, ".csv")),
            row.names = FALSE)

  list(scores_combined = scores_combined, gene_lists = gene_lists, consensus = genes_consensus,
       comparison_name = comparison_name)
}

# =============================================================================
# CORRER LAS 5 COMPARACIONES
# =============================================================================
comparisons_spec <- list(
  list(obj = tumor,  group_col = "status", group1 = "metastasis", group2 = "nonmetastasis",
       name = "tumor_status"),
  list(obj = immune, group_col = "status", group1 = "metastasis", group2 = "nonmetastasis",
       name = "immune_status"),
  list(obj = tumor,  group_col = "group4",
       group1 = "Malignant - metastasis", group2 = "Normal - metastasis",
       name = "malig_meta_vs_normal_meta"),
  list(obj = tumor,  group_col = "group4",
       group1 = "Malignant - metastasis", group2 = "Malignant - nonmetastasis",
       name = "malig_meta_vs_malig_nonmeta"),
  list(obj = tumor,  group_col = "group4",
       group1 = "Malignant - metastasis", group2 = "Normal - nonmetastasis",
       name = "malig_meta_vs_normal_nonmeta")
)

de_results <- list()
for (spec in comparisons_spec) {
  de_results[[spec$name]] <- run_de_comparison(
    seurat_obj = spec$obj, group_col = spec$group_col,
    group1 = spec$group1, group2 = spec$group2, comparison_name = spec$name
  )
}

# =============================================================================
# FIGURAS COMPARATIVAS ENTRE LAS 5 COMPARACIONES
# =============================================================================
save_ggplot_multi <- function(p, filename_base, width = 9, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 8, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite::svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# --- 1) Barplot: N genes por metodo x comparacion --------------------------
n_genes_df <- bind_rows(lapply(names(de_results), function(nm) {
  gl <- de_results[[nm]]$gene_lists
  data.frame(comparison = nm, method = names(gl), n_genes = sapply(gl, length))
}))

p_n <- ggplot(n_genes_df, aes(x = comparison, y = n_genes, fill = method)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = n_genes), position = position_dodge(0.8), vjust = -0.3, size = 2.8) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
  labs(title = "N genes DE por metodo, en cada comparacion", x = NULL, y = "N genes", fill = "Metodo")

save_ggplot_multi(p_n, "figures_DE_comparison/BARPLOT_n_genes_by_method_comparison",
                   width = 11, height = 7)

# --- 2) UpSet plot: overlap de los genes CONSENSO entre las 5 comparaciones -
consensus_sets <- lapply(de_results, function(x) x$consensus)
consensus_sets <- consensus_sets[sapply(consensus_sets, length) > 0]

if (length(consensus_sets) >= 2) {
  m <- make_comb_mat(consensus_sets)
  draw_upset <- function() draw(UpSet(m, comb_order = order(-comb_size(m))))
  save_heatmap_multi(draw_upset, "figures_DE_comparison/UPSET_consensus_overlap_5comparisons",
                      width = 10, height = 6)
} else {
  message("Menos de 2 comparaciones con genes consenso -- no se genera UpSet.")
}

# --- 3) Heatmap de similitud Jaccard entre los 5 sets de consenso ----------
jaccard <- function(a, b) if (length(union(a, b)) == 0) 0 else length(intersect(a, b)) / length(union(a, b))
comp_names <- names(consensus_sets)
jacc_mat <- matrix(NA_real_, length(comp_names), length(comp_names),
                    dimnames = list(comp_names, comp_names))
for (i in comp_names) for (j in comp_names) jacc_mat[i, j] <- jaccard(consensus_sets[[i]], consensus_sets[[j]])

draw_jacc <- function() {
  draw(Heatmap(jacc_mat, name = "Jaccard",
               col = colorRamp2(c(0, 0.5, 1), c("white", "#FEE08B", "#E41A1C")),
               cell_fun = function(j, i, x, y, width, height, fill)
                 grid.text(sprintf("%.2f", jacc_mat[i, j]), x, y, gp = gpar(fontsize = 9)),
               column_title = "Similitud Jaccard entre genes consenso (5 comparaciones)"))
}
save_heatmap_multi(draw_jacc, "figures_DE_comparison/HEATMAP_jaccard_consensus_5comparisons",
                    width = 8, height = 7)

message("\n============================================================")
message("LISTO. Resultados guardados en ./DE_results/ :")
for (nm in names(de_results)) {
  message("  scores_combined_", nm, ".rds")
  message("  gene_lists_", nm, ".rds")
  message("  consensus_", nm, ".rds")
  message("  TABLE_scores_combined_", nm, ".csv")
}
message("\nFiguras en ./figures_DE_comparison/ :")
message("  BARPLOT_n_genes_by_method_comparison")
message("  UPSET_consensus_overlap_5comparisons")
message("  HEATMAP_jaccard_consensus_5comparisons")
message("============================================================")
