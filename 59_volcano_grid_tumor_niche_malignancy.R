# =============================================================================
# VOLCANO PLOTS -- TUMOR, 4 comparaciones niche x status x malignancy,
# genes CAF coloreados por subtipo (mismo estilo que el script 57)
# =============================================================================
# COMPARACIONES:
#   1) Niche-metastasis-Malignant  vs Niche-metastasis-Normal
#      (YA CALCULADA: niche_meta_malig_vs_normal, scripts 28/33)
#   2) Niche-nonmetastasis-Malignant vs Nonniche-nonmetastasis-Normal
#      (NUEVA -- cruza niche Y malignidad a la vez)
#   3) Niche-metastasis-Malignant  vs Nonniche-metastasis-Malignant
#      (NUEVA -- efecto niche, manteniendo metastasis+malignancy fijos)
#   4) Niche-metastasis-Malignant  vs Niche-nonmetastasis-Normal
#      (NUEVA -- estado "mas extremo" vs el mas basal, dentro de Niche)

library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggnewscale)
library(patchwork)
library(svglite)
library(RColorBrewer)
library(cowplot)
library(limma)
library(presto)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
dir.create("DE_results", showWarnings = FALSE)
dir.create("figures_volcano", showWarnings = FALSE)

# =============================================================================
# PASO 0: funcion de DE (misma de siempre)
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
# PASO 1: cargar tumor, construir niche_status_malig
# =============================================================================
tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"

tumor@meta.data$niche_status_malig <- paste0(
  as.character(tumor@meta.data[[NICHE_COL]]), " - ",
  as.character(tumor@meta.data[[STATUS_COL]]), " - ",
  as.character(tumor@meta.data[[MALIGNANT_COL]])
)

# =============================================================================
# PASO 2: las 4 comparaciones (#1 ya existe, #2/#3/#4 se calculan)
# =============================================================================
comp1 <- run_or_load(tumor, "niche_status_malig",
                      "Niche - metastasis - Malignant", "Niche - metastasis - Normal",
                      "niche_meta_malig_vs_normal")

comp2 <- run_or_load(tumor, "niche_status_malig",
                      "Niche - nonmetastasis - Malignant", "Nonniche - nonmetastasis - Normal",
                      "niche_nonmeta_malig_vs_nonniche_nonmeta_normal")

comp3 <- run_or_load(tumor, "niche_status_malig",
                      "Niche - metastasis - Malignant", "Nonniche - metastasis - Malignant",
                      "niche_meta_malig_vs_nonniche_meta_malig")

comp4 <- run_or_load(tumor, "niche_status_malig",
                      "Niche - metastasis - Malignant", "Niche - nonmetastasis - Normal",
                      "niche_meta_malig_vs_niche_nonmeta_normal")

rm(tumor); gc()

# =============================================================================
# PASO 3: firmas CAF (Cords et al. 2024) y colores -- IDENTICAS al script 49/57
# =============================================================================
caf_sigs <- list(
  "mCAF (matrix)" = c("MMP11","POSTN","CTHRC1","LRRC15","FAP","COL11A1","PDPN","MMP14",
                       "COL1A1","VIM","ACTA2","S100A4","DCN","LUM","VCAN","COL14A1",
                       "FBLN1","FBLN2","LOX","LOXL1","CXCL14","COL6A3","FN1","COL3A1",
                       "SPON2","COL5A1","PDGFRA","INHBA"),
  "tCAF (tumor-like)" = c("NT5E","MME","FAP","PDPN","NDRG1","SLC2A1","TSPAN8"),
  "vCAF (vessel-assoc.)" = c("MCAM","ACTA2","NOTCH3","COL18A1","NR2F2","VEGFA"),
  "dCAF (dividing)" = c("MKI67","TUBA1B"),
  "iCAF (inflammatory)" = c("IL6","IL1B","CD34","PLA2G2A","DPP4","CFD","C3","PI16",
                             "CXCL12","CXCL14","ACTA2","CXCL2","PDGFRA","FAP","VIM",
                             "IGF1","CXCL13","ALDH1A1","CCL19","CCL21","CXCL8","CCL2",
                             "C4B","PTGDS","S100A4","DES"),
  "ifnCAF (interferon-resp.)" = c("CXCL9","CXCL10","CXCL11","IDO1","SLC14A1","NRG1",
                                    "BMP5","STC1","IL32"),
  "rCAF (reticular-like)" = c("CCL19","CCL21","CFD","CXCL14","MMP14","ADH1B","CXCL12",
                               "IL6","NOTCH3","VCAM1","CXCL13","CCL5"),
  "apCAF (antigen-present.)" = c("HLA-DRA","HLA-DQA1","CD74","IGFBP3","CXCL12","RBP1",
                                   "HLA-DPB1","COLEC11","TMEM56","CCL2")
)
subtype_colors <- setNames(RColorBrewer::brewer.pal(8, "Set2"), names(caf_sigs))

gene_to_subtype <- function(gene) {
  hits <- names(caf_sigs)[sapply(caf_sigs, function(s) gene %in% s)]
  if (length(hits) == 0) NA_character_ else hits[1]
}
all_caf_genes <- unique(unlist(caf_sigs))
caf_gene_lookup <- setNames(sapply(all_caf_genes, gene_to_subtype), all_caf_genes)

# =============================================================================
# PASO 4: funcion de volcano -- fondo Up/Down/NS + genes CAF por subtipo
#         (identica a la del script 57)
# =============================================================================
make_volcano_caf <- function(df, title_text, xlab_text) {
  df <- df %>%
    filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
    mutate(
      neg_log10_padj = -log10(pmax(limma_padj, 1e-300)),
      direction = case_when(
        limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up",
        limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Down",
        TRUE ~ "NS"
      ),
      caf_subtype = caf_gene_lookup[gene],
      is_caf = !is.na(caf_subtype),
      is_sig = limma_padj < CUTOFFpadj & abs(limma_logFC) > CUTOFFfc
    )

  caf_points <- df %>% filter(is_caf)
  caf_labels <- caf_points %>% filter(is_sig)

  ggplot(df, aes(x = limma_logFC, y = neg_log10_padj)) +
    geom_point(aes(color = direction), size = 0.6, alpha = 0.5) +
    geom_vline(xintercept = c(-CUTOFFfc, CUTOFFfc), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(CUTOFFpadj), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey80"), name = "Direction") +
    ggnewscale::new_scale_fill() +
    geom_point(data = caf_points, aes(fill = caf_subtype), shape = 21, color = "black",
               size = 2.2, stroke = 0.3) +
    ggrepel::geom_text_repel(data = caf_labels, aes(label = gene), color = "black",
                              size = 2.5, fontface = "italic", max.overlaps = 40, segment.size = 0.2) +
    scale_fill_manual(values = subtype_colors, name = "CAF subtype", drop = FALSE) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "bold"), legend.position = "none") +
    labs(title = title_text, x = xlab_text, y = "-log10(padj)")
}

# =============================================================================
# PASO 5: grid de 4 (2 columnas x 2 filas) + leyenda comun
# =============================================================================
p1 <- make_volcano_caf(comp1, "1) Niche-metastasis: Malignant vs Normal", "logFC (Malignant - Normal)")
p2 <- make_volcano_caf(comp2, "2) Niche-nonmeta-Malignant vs Nonniche-nonmeta-Normal", "logFC")
p3 <- make_volcano_caf(comp3, "3) Niche vs Nonniche (metastasis, Malignant)", "logFC (Niche - Nonniche)")
p4 <- make_volcano_caf(comp4, "4) Niche-meta-Malignant vs Niche-nonmeta-Normal", "logFC")

p_for_legend <- make_volcano_caf(comp1, "", "") + theme(legend.position = "right")
legend_grob <- cowplot::get_legend(p_for_legend)

grid_plot <- (p1 | p2) / (p3 | p4) +
  plot_annotation(title = "Volcano plots -- TUMOR, niche x status x malignancy, genes CAF por subtipo",
                   theme = theme(plot.title = element_text(size = 12, face = "bold")))

grid_with_legend <- (grid_plot | wrap_elements(legend_grob)) + plot_layout(widths = c(20, 3))

save_plot_multi <- function(p, filename_base, width = 13, height = 9, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_plot_multi(grid_with_legend, "figures_volcano/VOLCANO_grid_tumor_niche_malignancy_CAF",
                 width = 13, height = 9)

message("\n============================================================")
message("LISTO:")
message("  figures_volcano/VOLCANO_grid_tumor_niche_malignancy_CAF.pdf/.svg/.tiff")
message("  DE_results/scores_combined_niche_nonmeta_malig_vs_nonniche_nonmeta_normal.rds  (nueva)")
message("  DE_results/scores_combined_niche_meta_malig_vs_nonniche_meta_malig.rds  (nueva)")
message("  DE_results/scores_combined_niche_meta_malig_vs_niche_nonmeta_normal.rds  (nueva)")
message("============================================================")
