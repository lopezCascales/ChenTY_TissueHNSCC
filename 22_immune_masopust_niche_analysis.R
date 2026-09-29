# =============================================================================
# IMMUNE MARKERS ANALYSIS (MASOPUST, T/NK) -- niche/nonniche x metastasis
# =============================================================================
# Adaptado de 04_immune_markers_violins_overlap_ADAPTED.R, sustituyendo el
# eje "status" (2 grupos) por "niche_group" = sample (Niche/Nonniche) x
# status (metastasis/nonmetastasis) -- 4 grupos.
#
# Se mantiene:
#   - Las 23 firmas de Masopust et al. 2026 sin cambios
#   - La exclusion de Monocyte14/Monocyte16/Bcell (foco T/NK, mismo
#     criterio que en 04 y 14 -- estos genes marcadores no tienen sentido
#     biologico fuera del linaje T/NK)
#
# NOTA sobre la seccion de gene lists (overlap con DE): esta version NO
# incluye esa parte, porque no hay (todavia) un pipeline de DE limma/
# Wilcoxon/LR/LSVC calculado para el objeto IMMUNE cruzando niche x status
# (solo lo hicimos para TUMOR, en el script 21). Si lo quieres, dimelo y
# escribo el equivalente del script 21 pero para immune.

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(svglite)
library(ggpubr)
library(forcats)

setwd(".")   # AJUSTA a tu ruta real (la del SMB share)

immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")
DefaultAssay(immune) <- "RNA"

NICHE_COL    <- "sample"   # "Niche" / "Nonniche"
STATUS_COL   <- "status"   # "metastasis" / "nonmetastasis"
CELLTYPE_COL <- "celltype_new_15types"

print(table(immune@meta.data[[NICHE_COL]], immune@meta.data[[STATUS_COL]]))
print(table(immune@meta.data[[CELLTYPE_COL]]))

# -----------------------------------------------------------------------
# Restringir a celulas T/NK (excluir Monocyte14/Monocyte16/Bcell) -- mismo
# criterio que en 04_immune_markers_violins_overlap_ADAPTED.R y
# 14_immune_consensus_celltype_merge.R
# -----------------------------------------------------------------------
EXCLUDE_CELLTYPES <- c("Monocyte14", "Monocyte16", "Bcell")
n_before <- ncol(immune)
labels_vec <- as.character(immune@meta.data[[CELLTYPE_COL]])
cells_to_exclude <- colnames(immune)[labels_vec %in% EXCLUDE_CELLTYPES]
immune <- subset(immune, cells = setdiff(colnames(immune), cells_to_exclude))
message("\nCelulas excluidas (", paste(EXCLUDE_CELLTYPES, collapse = ", "), "): ",
        n_before - ncol(immune), " / ", n_before)
message("Celulas restantes (T/NK + sin clasificar): ", ncol(immune), "\n")

# -----------------------------------------------------------------------
# Construir niche_group (4 niveles)
# -----------------------------------------------------------------------
immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))
niche_group_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
niche_group_levels <- niche_group_levels[niche_group_levels %in% unique(immune@meta.data$niche_group)]
immune@meta.data$niche_group <- factor(immune@meta.data$niche_group, levels = niche_group_levels)

niche_group_colors <- setNames(c("#E41A1C", "#FB9A99", "#377EB8", "#A6CEE3")[seq_along(niche_group_levels)],
                                niche_group_levels)

print(table(immune@meta.data$niche_group))

dir.create("figures_immune_niche", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 8, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# FIRMAS MASOPUST (sin cambios)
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
# MODULE SCORES + VIOLINES (4 grupos niche/nonniche x metastasis)
# =============================================================================
message("Calculando module scores...")
set.seed(1234)   # reproducibilidad: AddModuleScore usa sample() para genes control
for (sig_name in names(immune_sigs)) {
  genes_ok <- immune_sigs[[sig_name]][immune_sigs[[sig_name]] %in% rownames(immune)]
  if (length(genes_ok) < 2) next
  col_name <- paste0("imm_", gsub("[^A-Za-z0-9]", "_", sig_name))
  immune <- AddModuleScore(immune, features = list(genes_ok), nbin = 19, name = col_name)
}
score_cols <- paste0("imm_", gsub("[^A-Za-z0-9]", "_", names(immune_sigs)), "1")
score_cols <- score_cols[score_cols %in% colnames(immune@meta.data)]
names(score_cols) <- gsub("^imm_|1$", "", score_cols) %>% gsub("_", " ", .) %>% trimws()

pairs4 <- combn(niche_group_levels, 2, simplify = FALSE)

for (i in seq_along(score_cols)) {
  sc <- score_cols[i]; nm <- names(score_cols)[i]
  df <- immune@meta.data

  p_v <- ggplot(df, aes(x = niche_group, y = .data[[sc]], fill = niche_group)) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
    scale_fill_manual(values = niche_group_colors) +
    theme_classic(base_size = 10) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1)) +
    labs(title = nm, subtitle = "Masopust et al. 2026", x = NULL, y = "Module score") +
    ggpubr::stat_compare_means(comparisons = pairs4, method = "wilcox.test",
                                label = "p.signif", step.increase = 0.08,
                                tip.length = 0.01, size = 2.8)

  save_ggplot_multi(p_v, sprintf("figures_immune_niche/VIOLIN_%02d_%s", i,
                                  gsub("[^A-Za-z0-9]", "_", nm)), width = 6.5, height = 6.5)
}
message("Violines guardados: figures_immune_niche/VIOLIN_*.pdf/.svg/.tiff (", length(score_cols), " firmas)")

# =============================================================================
# TABLA DE P-VALORES pairwise (las 6 comparaciones entre los 4 grupos),
# con BH aplicado GLOBALMENTE (todas las firmas x todas las comparaciones)
# =============================================================================
pval_table <- bind_rows(lapply(seq_along(score_cols), function(i) {
  sc <- score_cols[i]; nm <- names(score_cols)[i]
  bind_rows(lapply(pairs4, function(p) {
    x <- immune@meta.data[[sc]][immune@meta.data$niche_group == p[1]]
    y <- immune@meta.data[[sc]][immune@meta.data$niche_group == p[2]]
    wt <- tryCatch(wilcox.test(x, y), error = function(e) list(p.value = NA))
    data.frame(signature = nm, group_A = p[1], group_B = p[2],
               mean_A = mean(x, na.rm = TRUE), mean_B = mean(y, na.rm = TRUE),
               diff_A_minus_B = mean(x, na.rm = TRUE) - mean(y, na.rm = TRUE),
               p_value = wt$p.value)
  }))
}))
pval_table$padj <- p.adjust(pval_table$p_value, method = "BH")
pval_table$sig_stars <- case_when(
  pval_table$padj < 0.001 ~ "***", pval_table$padj < 0.01 ~ "**",
  pval_table$padj < 0.05  ~ "*",   TRUE ~ "ns"
)
write.csv(pval_table, "TABLE_immune_niche_masopust_pvalues.csv", row.names = FALSE)
message("Tabla de p-valores guardada: TABLE_immune_niche_masopust_pvalues.csv")

# =============================================================================
# DOTPLOTS RESUMEN -- uno por cada una de las 2 comparaciones de interes
# =============================================================================
make_summary_dotplot <- function(pval_table, groupA, groupB, title_suffix) {
  df <- pval_table %>% filter(group_A == groupA, group_B == groupB)
  if (nrow(df) == 0) df <- pval_table %>% filter(group_A == groupB, group_B == groupA) %>%
    mutate(diff_A_minus_B = -diff_A_minus_B,
           tmp = mean_A, mean_A = mean_B, mean_B = tmp)
  df <- df %>%
    mutate(signature = fct_reorder(signature, diff_A_minus_B),
           direction = ifelse(diff_A_minus_B > 0, paste0("Higher_", groupA), paste0("Higher_", groupB)),
           sig = padj < 0.05)

  ggplot(df, aes(x = diff_A_minus_B, y = signature, color = direction,
                 size = -log10(padj + 1e-10), shape = sig)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_point(alpha = 0.85) +
    geom_text(aes(label = sig_stars, x = diff_A_minus_B + ifelse(diff_A_minus_B > 0, 0.005, -0.005)),
              size = 3.5, color = "grey20",
              hjust = ifelse(df$diff_A_minus_B > 0, 0, 1)) +
    scale_size_continuous(range = c(2, 8), name = "-log10(padj)") +
    scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), name = "padj<0.05") +
    theme_classic(base_size = 11) +
    labs(title = paste0("Masopust signatures -- ", title_suffix),
         subtitle = "Wilcoxon (padj BH global)  |  Size = significancia",
         x = paste0("Diff. module score (", groupA, " - ", groupB, ")"), y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 12),
          legend.position = "right")
}

p_dot1 <- make_summary_dotplot(pval_table, "Niche - metastasis", "Niche - nonmetastasis",
                                "efecto metastasis, dentro de Niche")
save_ggplot_multi(p_dot1, "figures_immune_niche/DOTPLOT_niche_meta_vs_niche_nonmeta",
                   width = 9, height = 8)

p_dot2 <- make_summary_dotplot(pval_table, "Niche - metastasis", "Nonniche - metastasis",
                                "efecto niche, dentro de metastasis")
save_ggplot_multi(p_dot2, "figures_immune_niche/DOTPLOT_niche_meta_vs_nonniche_meta",
                   width = 9, height = 8)

message("\n============================================================")
message("LISTO:")
message("  TABLE_immune_niche_masopust_pvalues.csv")
message("  figures_immune_niche/VIOLIN_*.pdf/.svg/.tiff")
message("  figures_immune_niche/DOTPLOT_niche_meta_vs_niche_nonmeta.*")
message("  figures_immune_niche/DOTPLOT_niche_meta_vs_nonniche_meta.*")
message("============================================================")
