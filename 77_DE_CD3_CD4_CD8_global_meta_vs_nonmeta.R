# =============================================================================
# DE -- metastasis vs nonmetastasis, GLOBAL (niche pooled), 3 poblaciones
# =============================================================================
# Reutiliza la clasificacion por marcadores del script 73
# (TABLE_CD3CD4CD8_per_cell.csv), usando las columnas BINARIAS (CD3_positive,
# CD4_positive, CD8_positive) -- no la clasificacion colapsada de 3
# categorias. Cada marcador es independiente de los otros dos:
#   1) CD3+  -- cualquier celula CD3_positive==TRUE (incluye CD4 T, CD8 T,
#               DNT y DPT juntos)
#   2) CD8+  -- cualquier celula CD8_positive==TRUE (incluye CD8 T cell Y
#               CD8+ non-T, con o sin CD3)
#   3) CD4+  -- cualquier celula CD4_positive==TRUE (incluye CD4 T cell Y
#               CD4+ non-T, con o sin CD3)
# Las 3 poblaciones se SOLAPAN entre si (p.ej. un DPT cuenta en CD8+ y en
# CD4+ a la vez) -- son 3 preguntas distintas, no una particion.
#
# NICHE: se deja de lado por completo -- Niche y Nonniche se juntan en un
# solo objeto (global) antes de comparar metastasis vs nonmetastasis dentro
# de cada poblacion (build_global_obj). No se separa por malignancy.
#
# Dentro de cada poblacion: METASTASIS vs NONMETASTASIS, Niche+Nonniche
# juntas (global). N de celulas (niche agrupado, de TABLE_CD3CD4CD8_detail_8groups.csv):
#   CD3+ : 119 metastasis / 33 nonmetastasis
#   CD8+ :  38 metastasis /  9 nonmetastasis
#   CD4+ : 171 metastasis / 85 nonmetastasis
#
# Mismo pipeline de DE que el resto del proyecto: limma (celula a celula) +
# Wilcoxon (presto) + regresion logistica + LSVC como verificacion cruzada.
# padj<0.05, |log2FC|>log2(1.1).
#
# Requiere TABLE_CD3CD4CD8_per_cell.csv (script 73) y query_niche_mapped.rds/
# query_nonniche_mapped.rds (script 60).

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(svglite)
library(limma)
library(presto)

count <- dplyr::count; select <- dplyr::select; filter <- dplyr::filter
mutate <- dplyr::mutate; summarise <- dplyr::summarise; arrange <- dplyr::arrange

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_volcano", showWarnings = FALSE)

cls <- read.csv("TABLE_CD3CD4CD8_per_cell.csv", stringsAsFactors = FALSE)
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

# =============================================================================
# Funcion: construir el objeto Seurat GLOBAL (Niche+Nonniche) para un subset
# de celulas dado, fijando el assay a RNA antes de fusionar
# =============================================================================
build_global_obj <- function(cell_ids_df) {
  cells_niche    <- cell_ids_df$cell[cell_ids_df$niche == "Niche"]
  cells_nonniche <- cell_ids_df$cell[cell_ids_df$niche == "Nonniche"]

  sub_niche    <- subset(niche_mapped,    cells = cells_niche)
  sub_nonniche <- subset(nonniche_mapped, cells = cells_nonniche)

  # IMPORTANTE: niche_mapped/nonniche_mapped tienen "SCT" (de SCTransform,
  # script 60) como assay activo -- JoinLayers no soporta esa clase
  # (SCTAssay). Se fija a "RNA" ANTES de fusionar.
  DefaultAssay(sub_niche)    <- "RNA"
  DefaultAssay(sub_nonniche) <- "RNA"

  common_genes <- intersect(rownames(sub_niche), rownames(sub_nonniche))
  obj <- merge(sub_niche[common_genes, ], sub_nonniche[common_genes, ])
  DefaultAssay(obj) <- "RNA"
  obj <- JoinLayers(obj, assay = "RNA")
  obj$status <- cell_ids_df$status[match(colnames(obj), cell_ids_df$cell)]
  obj
}

# =============================================================================
# Funcion de DE (identica al patron usado en el resto del proyecto)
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

  sub_obj <- NormalizeData(sub_obj, verbose = FALSE)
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

  if (length(candidate_genes) >= 2) {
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
  } else {
    message("Menos de 2 genes candidatos -- se omiten LR y LSVC para esta comparacion.")
    scores_combined$LR_selected <- FALSE
    scores_combined$LSVC_selected <- FALSE
  }

  saveRDS(scores_combined, file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds")))
  write.csv(scores_combined, file.path("DE_results", paste0("TABLE_scores_combined_", comparison_name, ".csv")),
           row.names = FALSE)
  scores_combined
}

save_plot_multi <- function(p, filename_base, width = 9, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
        dpi = dpi, compression = "lzw", device = "tiff")
}

make_volcano <- function(de_res, title_text, n_meta, n_nonmeta, filename_base) {
  df <- de_res %>%
    filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
    mutate(neg_log10_padj = -log10(pmax(limma_padj, 1e-300)),
          direction = case_when(limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up (metastasis)",
                                limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Up (nonmetastasis)",
                                TRUE ~ "NS"))
  top_labels <- df %>% filter(direction != "NS") %>% arrange(limma_padj) %>% head(20)

  p <- ggplot(df, aes(x = limma_logFC, y = neg_log10_padj, color = direction)) +
    geom_point(size = 0.8, alpha = 0.6) +
    geom_vline(xintercept = c(-CUTOFFfc, CUTOFFfc), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(CUTOFFpadj), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    ggrepel::geom_text_repel(data = top_labels, aes(label = gene), size = 2.8, color = "black",
                             fontface = "italic", max.overlaps = 30) +
    scale_color_manual(values = c("Up (metastasis)" = "#E41A1C", "Up (nonmetastasis)" = "#377EB8", "NS" = "grey80")) +
    theme_classic(base_size = 12) +
    labs(title = title_text,
        subtitle = paste0("Global (niche pooled); n=", n_meta, " metastasis, ", n_nonmeta, " nonmetastasis"),
        x = "log2FC (metastasis - nonmetastasis)", y = "-log10(padj)", color = NULL)
  save_plot_multi(p, filename_base)
}

# =============================================================================
# 1) CD3+
# =============================================================================
cd3_cells <- cls %>% filter(CD3_positive)
message("CD3+ cells, por niche x status:"); print(table(cd3_cells$niche, cd3_cells$status))
obj_cd3 <- build_global_obj(cd3_cells)
de_cd3 <- run_de_comparison(obj_cd3, "status", "metastasis", "nonmetastasis", "CD3pos_global_meta_vs_nonmeta")
sig_cd3 <- de_cd3 %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc)
write.csv(sig_cd3 %>% arrange(limma_padj), "TABLE_DE_CD3pos_global_significant.csv", row.names = FALSE)
message("CD3+: ", nrow(sig_cd3), " genes significativos (", sum(sig_cd3$limma_logFC > 0), " up meta, ",
        sum(sig_cd3$limma_logFC < 0), " up nonmeta)")
make_volcano(de_cd3, "CD3+ cells (within tumor-annotated compartment) -- metastasis vs nonmetastasis",
            sum(obj_cd3$status == "metastasis"), sum(obj_cd3$status == "nonmetastasis"),
            "figures_volcano/VOLCANO_CD3pos_global_meta_vs_nonmeta")

# =============================================================================
# 2) CD8+
# =============================================================================
cd8_cells <- cls %>% filter(CD8_positive)
message("\nCD8+ cells, por niche x status:"); print(table(cd8_cells$niche, cd8_cells$status))
obj_cd8 <- build_global_obj(cd8_cells)
de_cd8 <- run_de_comparison(obj_cd8, "status", "metastasis", "nonmetastasis", "CD8pos_global_meta_vs_nonmeta")
sig_cd8 <- de_cd8 %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc)
write.csv(sig_cd8 %>% arrange(limma_padj), "TABLE_DE_CD8pos_global_significant.csv", row.names = FALSE)
message("CD8+: ", nrow(sig_cd8), " genes significativos (", sum(sig_cd8$limma_logFC > 0), " up meta, ",
        sum(sig_cd8$limma_logFC < 0), " up nonmeta)")
make_volcano(de_cd8, "CD8+ cells (within tumor-annotated compartment) -- metastasis vs nonmetastasis",
            sum(obj_cd8$status == "metastasis"), sum(obj_cd8$status == "nonmetastasis"),
            "figures_volcano/VOLCANO_CD8pos_global_meta_vs_nonmeta")

# =============================================================================
# 3) CD4+
# =============================================================================
cd4_cells <- cls %>% filter(CD4_positive)
message("\nCD4+ cells, por niche x status:"); print(table(cd4_cells$niche, cd4_cells$status))
obj_cd4 <- build_global_obj(cd4_cells)
de_cd4 <- run_de_comparison(obj_cd4, "status", "metastasis", "nonmetastasis", "CD4pos_global_meta_vs_nonmeta")
sig_cd4 <- de_cd4 %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc)
write.csv(sig_cd4 %>% arrange(limma_padj), "TABLE_DE_CD4pos_global_significant.csv", row.names = FALSE)
message("CD4+: ", nrow(sig_cd4), " genes significativos (", sum(sig_cd4$limma_logFC > 0), " up meta, ",
        sum(sig_cd4$limma_logFC < 0), " up nonmeta)")
make_volcano(de_cd4, "CD4+ cells (within tumor-annotated compartment) -- metastasis vs nonmetastasis",
            sum(obj_cd4$status == "metastasis"), sum(obj_cd4$status == "nonmetastasis"),
            "figures_volcano/VOLCANO_CD4pos_global_meta_vs_nonmeta")

message("\n============================================================")
message("LISTO:")
message("  DE_results/scores_combined_CD3pos_global_meta_vs_nonmeta.rds / .csv")
message("  DE_results/scores_combined_CD8pos_global_meta_vs_nonmeta.rds / .csv")
message("  DE_results/scores_combined_CD4pos_global_meta_vs_nonmeta.rds / .csv")
message("  TABLE_DE_CD3pos_global_significant.csv / CD8pos.../ CD4pos...")
message("  figures_volcano/VOLCANO_CD3pos_global_meta_vs_nonmeta.*")
message("  figures_volcano/VOLCANO_CD8pos_global_meta_vs_nonmeta.*")
message("  figures_volcano/VOLCANO_CD4pos_global_meta_vs_nonmeta.*")
message("============================================================")
