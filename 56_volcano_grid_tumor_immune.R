# =============================================================================
# VOLCANO PLOTS -- grid de 6 (2 columnas: TUMOR/IMMUNE x 3 filas de comparacion)
# =============================================================================
# FILAS:
#   1) "Metastasis"  -- Niche vs Nonniche, DENTRO de metastasis
#   2) "Niche"       -- Metastasis vs Nonmetastasis, DENTRO de Niche
#   3) "Non Niche"   -- Metastasis vs Nonmetastasis, DENTRO de Nonniche
#
# TUMOR: las 3 comparaciones YA estaban calculadas (scripts 21/28) --
#   fila 1 = niche_meta_vs_nonniche_meta
#   fila 2 = niche_meta_vs_niche_nonmeta
#   fila 3 = nonniche_meta_vs_nonniche_nonmeta
#
# IMMUNE: NINGUNA de las 3 estaba calculada como DE por gen (solo
#   composicion y module scores de Masopust) -- se calculan aqui primero,
#   con la misma metodologia de siempre (limma celula-a-celula), y se
#   guardan en DE_results/ para quedar disponibles en el resto del pipeline.

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(svglite)
library(limma)
library(presto)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_volcano", showWarnings = FALSE)

# =============================================================================
# PASO 0: funcion de DE (misma de siempre -- limma + Wilcoxon + LR + LSVC)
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
  write.csv(scores_combined, file.path("DE_results", paste0("TABLE_scores_combined_", comparison_name, ".csv")),
            row.names = FALSE)
  scores_combined
}

run_or_load <- function(seurat_obj, group_col, group1, group2, comparison_name) {
  path <- file.path("DE_results", paste0("scores_combined_", comparison_name, ".rds"))
  if (file.exists(path)) {
    message(comparison_name, " ya existe -- se reutiliza sin recalcular.")
    readRDS(path)
  } else {
    run_de_comparison(seurat_obj, group_col, group1, group2, comparison_name)
  }
}

# =============================================================================
# PASO 1: TUMOR -- 3 ya existian, la 4a (nonmeta: niche vs nonniche) se
# calcula aqui porque no estaba hecha todavia
# =============================================================================
tumor_meta_niche_vs_nonniche   <- readRDS("DE_results/scores_combined_niche_meta_vs_nonniche_meta.rds")
tumor_niche_meta_vs_nonmeta    <- readRDS("DE_results/scores_combined_niche_meta_vs_niche_nonmeta.rds")
tumor_nonniche_meta_vs_nonmeta <- readRDS("DE_results/scores_combined_nonniche_meta_vs_nonniche_nonmeta.rds")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"
tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data$sample), " - ",
                                       as.character(tumor@meta.data$status))

tumor_nonmeta_niche_vs_nonniche <- run_or_load(tumor, "niche_group",
                                                "Niche - nonmetastasis", "Nonniche - nonmetastasis",
                                                "niche_nonmeta_vs_nonniche_nonmeta")
rm(tumor); gc()

# =============================================================================
# PASO 2: IMMUNE -- las 3 se calculan aqui (no existian)
# =============================================================================
immune <- readRDS("Immune_6samples_consensusCelltype.rds")   # ajusta ruta si hace falta
DefaultAssay(immune) <- "RNA"

NICHE_COL  <- "sample"
STATUS_COL <- "status"
immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))

immune_meta_niche_vs_nonniche <- run_or_load(immune, "niche_group",
                                              "Niche - metastasis", "Nonniche - metastasis",
                                              "immune_niche_meta_vs_nonniche_meta")

immune_niche_meta_vs_nonmeta <- run_or_load(immune, "niche_group",
                                             "Niche - metastasis", "Niche - nonmetastasis",
                                             "immune_niche_meta_vs_niche_nonmeta")

immune_nonniche_meta_vs_nonmeta <- run_or_load(immune, "niche_group",
                                                "Nonniche - metastasis", "Nonniche - nonmetastasis",
                                                "immune_nonniche_meta_vs_nonniche_nonmeta")

immune_nonmeta_niche_vs_nonniche <- run_or_load(immune, "niche_group",
                                                 "Niche - nonmetastasis", "Nonniche - nonmetastasis",
                                                 "immune_niche_nonmeta_vs_nonniche_nonmeta")

rm(immune); gc()

# =============================================================================
# PASO 3: funcion de volcano plot, con top 3 up / top 3 down etiquetados,
#         MAS un set de genes "extra" siempre marcados (independientemente
#         de si son significativos o estan en el top3)
# =============================================================================
EXTRA_GENES <- c("COL1A1", "COL3A1", "IL6", "IL1B")

make_volcano <- function(df, title_text, xlab_text, extra_genes = EXTRA_GENES) {
  df <- df %>%
    filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
    mutate(
      neg_log10_padj = -log10(pmax(limma_padj, 1e-300)),
      direction = case_when(
        limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up",
        limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Down",
        TRUE ~ "NS"
      )
    )

  top_up <- df %>% filter(direction == "Up") %>% arrange(desc(limma_logFC)) %>% head(3)
  top_down <- df %>% filter(direction == "Down") %>% arrange(limma_logFC) %>% head(3)
  top_labels <- bind_rows(top_up, top_down) %>% mutate(label_type = "Top3")

  extra_df <- df %>% filter(gene %in% extra_genes) %>%
    filter(!gene %in% top_labels$gene) %>%   # evita duplicar si ya esta en el top3
    mutate(label_type = "Extra")

  all_labels <- bind_rows(top_labels, extra_df)

  p <- ggplot(df, aes(x = limma_logFC, y = neg_log10_padj, color = direction)) +
    geom_point(size = 0.6, alpha = 0.5) +
    geom_vline(xintercept = c(-CUTOFFfc, CUTOFFfc), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(CUTOFFpadj), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_point(data = top_labels, size = 1.6, color = "black") +
    geom_point(data = extra_df, size = 2.2, shape = 18, color = "#7B2D8B") +   # diamante morado
    ggrepel::geom_text_repel(data = top_labels, aes(label = gene), color = "black",
                              size = 2.8, max.overlaps = 30, segment.size = 0.2, fontface = "italic") +
    ggrepel::geom_text_repel(data = extra_df, aes(label = gene), color = "#7B2D8B",
                              size = 2.8, max.overlaps = 30, segment.size = 0.2, fontface = "bold.italic") +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey80")) +
    theme_classic(base_size = 9) +
    theme(legend.position = "none", plot.title = element_text(size = 9, face = "bold")) +
    labs(title = title_text, x = xlab_text, y = "-log10(padj)")

  p
}

# =============================================================================
# PASO 4: construir los 6 paneles (2 columnas x 3 filas)
# =============================================================================
p_tumor_meta     <- make_volcano(tumor_meta_niche_vs_nonniche,     "TUMOR -- Metastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")
p_tumor_niche    <- make_volcano(tumor_niche_meta_vs_nonmeta,      "TUMOR -- Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_tumor_nonniche <- make_volcano(tumor_nonniche_meta_vs_nonmeta,   "TUMOR -- Non Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_tumor_nonmeta  <- make_volcano(tumor_nonmeta_niche_vs_nonniche,  "TUMOR -- Nonmetastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")

p_immune_meta     <- make_volcano(immune_meta_niche_vs_nonniche,   "IMMUNE -- Metastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")
p_immune_niche    <- make_volcano(immune_niche_meta_vs_nonmeta,    "IMMUNE -- Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_immune_nonniche <- make_volcano(immune_nonniche_meta_vs_nonmeta, "IMMUNE -- Non Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_immune_nonmeta  <- make_volcano(immune_nonmeta_niche_vs_nonniche,"IMMUNE -- Nonmetastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")

grid_plot <- (p_tumor_meta | p_immune_meta) /
             (p_tumor_niche | p_immune_niche) /
             (p_tumor_nonniche | p_immune_nonniche) /
             (p_tumor_nonmeta | p_immune_nonmeta) +
  plot_annotation(title = "Volcano plots -- Tumor vs Immune, 4 comparaciones niche/metastasis",
                   theme = theme(plot.title = element_text(size = 13, face = "bold")))

save_plot_multi <- function(p, filename_base, width = 10, height = 16, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_plot_multi(grid_plot, "figures_volcano/VOLCANO_grid_tumor_immune_niche_metastasis",
                 width = 10, height = 16)

# =============================================================================
# PASO 5: exportar las 6 tablas (con columna de top3 marcada)
# =============================================================================
export_table <- function(df, name) {
  df <- df %>%
    mutate(
      direction = case_when(
        limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up",
        limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Down",
        TRUE ~ "NS"
      )
    )
  top_up <- df %>% filter(direction == "Up") %>% arrange(desc(limma_logFC)) %>% head(3) %>% pull(gene)
  top_down <- df %>% filter(direction == "Down") %>% arrange(limma_logFC) %>% head(3) %>% pull(gene)
  df$top3_label <- case_when(
    df$gene %in% top_up ~ "Top3_Up",
    df$gene %in% top_down ~ "Top3_Down",
    df$gene %in% EXTRA_GENES ~ "Extra",
    TRUE ~ ""
  )
  write.csv(df, paste0("TABLE_volcano_", name, ".csv"), row.names = FALSE)
  df
}

export_table(tumor_meta_niche_vs_nonniche,      "tumor_metastasis_niche_vs_nonniche")
export_table(tumor_niche_meta_vs_nonmeta,       "tumor_niche_meta_vs_nonmeta")
export_table(tumor_nonniche_meta_vs_nonmeta,    "tumor_nonniche_meta_vs_nonmeta")
export_table(tumor_nonmeta_niche_vs_nonniche,   "tumor_nonmetastasis_niche_vs_nonniche")
export_table(immune_meta_niche_vs_nonniche,     "immune_metastasis_niche_vs_nonniche")
export_table(immune_niche_meta_vs_nonmeta,      "immune_niche_meta_vs_nonmeta")
export_table(immune_nonniche_meta_vs_nonmeta,   "immune_nonniche_meta_vs_nonmeta")
export_table(immune_nonmeta_niche_vs_nonniche,  "immune_nonmetastasis_niche_vs_nonniche")

message("\n============================================================")
message("LISTO:")
message("  figures_volcano/VOLCANO_grid_tumor_immune_niche_metastasis.pdf/.svg/.tiff")
message("  TABLE_volcano_tumor_metastasis_niche_vs_nonniche.csv")
message("  TABLE_volcano_tumor_niche_meta_vs_nonmeta.csv")
message("  TABLE_volcano_tumor_nonniche_meta_vs_nonmeta.csv")
message("  TABLE_volcano_tumor_nonmetastasis_niche_vs_nonniche.csv")
message("  TABLE_volcano_immune_metastasis_niche_vs_nonniche.csv")
message("  TABLE_volcano_immune_niche_meta_vs_nonmeta.csv")
message("  TABLE_volcano_immune_nonniche_meta_vs_nonmeta.csv")
message("  TABLE_volcano_immune_nonmetastasis_niche_vs_nonniche.csv")
message("============================================================")
