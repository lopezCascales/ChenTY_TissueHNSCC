Author Maria Teresa Lopez Cascales
# =============================================================================
# IMMUNE MARKERS ANALYSIS -- VIOLINES + TABLAS DE OVERLAP
# Adaptado al dataset nuevo (tumor/inmune, metastasis vs nonmetastasis)
# Compara marcadores inmunes (Masopust 2026
# Masopust, D., Awasthi, A., Bosselut, R. et al. Guidelines for T cell nomenclature.
# Nat Rev Immunol 26, 298-313 (2026). https://doi.org/10.1038/s41577-025-01238-2)
# with:
#   A) limma sig
#   B) limma + Wilcoxon sig
#   C) limma + Wilcoxon + LR sig
#   D) Consensus (limma + Wilcoxon + LR + LSVC)
#
# CAMBIOS respecto al script original:
#   - Objeto de entrada: Immune_modulescores_6samples_with15celltypes_20250204.rds
#   - Variable de comparacion: "status" (metastasis vs nonmetastasis),
#     reemplaza a "treatment" (fast vs slow)
#   - Se anade un breakdown opcional por "celltype_new_15types"
#   - Las firmas inmunes de Masopust et al. 2026 se mantienen sin cambios
# =============================================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(patchwork)
library(ggpubr)
library(forcats)
library(tibble)

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

sObj <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")

# Columna de agrupacion principal (reemplaza a "treatment" fast/slow)
GROUP_COL <- "status"          # niveles: "metastasis", "nonmetastasis"
CELLTYPE_COL <- "celltype_new_15types"

print(table(sObj@meta.data[[GROUP_COL]]))
print(table(sObj@meta.data[[CELLTYPE_COL]]))

# -----------------------------------------------------------------------
# Restringir a celulas T/NK (excluir Monocyte14/Monocyte16/Bcell), ya que
# las firmas de Masopust son especificas de linaje T/NK (TH1, Treg, TEX,
# TPEX, TRM...). Calcular AddModuleScore con esos genes sobre monocitos o
# celulas B no tiene sentido biologico -- esos genes no son relevantes en
# esas poblaciones, el numero que saldria no significaria nada. Mismo
# criterio usado en 14_immune_consensus_celltype_merge.R para mantener
# ambos analisis (composicion discreta y scores continuos) consistentes
# entre si, midiendo la misma poblacion de fondo.
EXCLUDE_CELLTYPES <- c("Monocyte14", "Monocyte16", "Bcell")
n_before <- ncol(sObj)

# IMPORTANTE: usamos exclusion explicita por nombre de celula (cells =),
# NO subset(sObj, subset = !(celltype_new_15types %in% EXCLUDE_CELLTYPES)).
# Con subset= (NSE), las celulas con celltype_new_15types = NA se estaban
# descartando TAMBIEN, ademas de las 3 categorias pedidas -- un
# comportamiento inesperado de como Seurat evalua NA dentro de subset(),
# no de %in% en si (en R base, NA %in% x siempre da FALSE). Este metodo
# evita ese problema por completo.
labels_vec <- as.character(sObj@meta.data[[CELLTYPE_COL]])
cells_to_exclude <- colnames(sObj)[labels_vec %in% EXCLUDE_CELLTYPES]
sObj <- subset(sObj, cells = setdiff(colnames(sObj), cells_to_exclude))

message("\nCelulas excluidas (", paste(EXCLUDE_CELLTYPES, collapse = ", "), "): ",
        n_before - ncol(sObj), " / ", n_before)
message("Celulas restantes para el analisis de Masopust (T/NK + NA/sin clasificar): ",
        ncol(sObj), "\n")

# Diagnostico: las celulas que tu celltype_new_15types original dejo como
# NA (sin clasificar) -- ¿en que las clasifica Masopust? (columna generada
# en 03_immune_annotation_azimuth_celltypist_singleR.R)
if ("masopust_celltype" %in% colnames(sObj@meta.data)) {
  na_cells_mask <- is.na(sObj@meta.data[[CELLTYPE_COL]])
  if (sum(na_cells_mask) > 0) {
    message("De las ", sum(na_cells_mask), " celulas sin clasificar en ", CELLTYPE_COL,
            ", Masopust las distribuye asi:")
    print(sort(table(sObj@meta.data$masopust_celltype[na_cells_mask]), decreasing = TRUE))
  }
}

# =============================================================================
# 1. GENE LISTS -- 4 COMBINACIONES
# =============================================================================
# NOTA: esta seccion asume que ya corriste, para metastasis vs nonmetastasis,
# el mismo pipeline de DE (limma, Wilcoxon, regresion logistica LR, y LSVC
# para el consenso) que generaba "scores_combined" y "our_consensus" en el
# analisis original. Si todavia no lo has corrido para este dataset, corre
# ese pipeline primero (o ajusta esta seccion a lo que ya tengas) antes de
# ejecutar el resto del script -- las secciones 6-9 (violines, module scores,
# p-values) NO dependen de esta seccion y pueden correrse sin ella.

# NOTA: esta seccion usa los resultados del pipeline de DE (limma-voom
# pseudobulk + Wilcoxon + LR + LSVC) para la comparacion "immune_status"
# (metastasis vs nonmetastasis en el objeto immune), generados por
# 10_differential_expression_5_comparisons.R y guardados en ./DE_results/.
# Si ese script no se ha corrido todavia, esta seccion se SALTA
# automaticamente (con un mensaje) y el resto del script continua directo
# a los violines/module scores (seccion 6 en adelante), que no dependen de
# esto.

DE_RESULTS_DIR <- "DE_results"
DE_COMPARISON_NAME <- "immune_status"   # debe coincidir con el "name" usado en el script 10

scores_combined_path <- file.path(DE_RESULTS_DIR, paste0("scores_combined_", DE_COMPARISON_NAME, ".rds"))
consensus_path        <- file.path(DE_RESULTS_DIR, paste0("consensus_", DE_COMPARISON_NAME, ".rds"))

HAS_GENE_LISTS <- file.exists(scores_combined_path) && file.exists(consensus_path)

if (HAS_GENE_LISTS) {

  scores_combined <- readRDS(scores_combined_path)
  our_consensus    <- readRDS(consensus_path)

  genes_limma <- scores_combined %>%
    filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc) %>%
    pull(gene) %>% unique()

  genes_limma_wilcox <- scores_combined %>%
    filter(limma_padj  < CUTOFFpadj, abs(limma_logFC)  > CUTOFFfc,
           wilcox_padj < CUTOFFpadj, abs(wilcox_logFC) > CUTOFFfc) %>%
    pull(gene) %>% unique()

  genes_limma_wilcox_lr <- scores_combined %>%
    filter(limma_padj  < CUTOFFpadj, abs(limma_logFC)  > CUTOFFfc,
           wilcox_padj < CUTOFFpadj, abs(wilcox_logFC) > CUTOFFfc,
           LR_selected == TRUE) %>%
    pull(gene) %>% unique()

  genes_consensus <- our_consensus  # limma + Wilcoxon + LR + LSVC

  gene_lists <- list(
    "limma"                  = genes_limma,
    "limma + Wilcoxon"       = genes_limma_wilcox,
    "limma + Wilcoxon + LR"  = genes_limma_wilcox_lr,
    "Consensus (4 methods)"  = genes_consensus
  )

  message("======= GENE LISTS (cargadas desde DE_results/", DE_COMPARISON_NAME, ") =======")
  for (nm in names(gene_lists))
    message(sprintf("  %-25s n = %d", nm, length(gene_lists[[nm]])))

} else {
  message("\nNo se encontro ", scores_combined_path, " -- corre primero ",
          "10_differential_expression_5_comparisons.R. Saltando secciones ",
          "1, 3, 4 y 5 (overlap con gene lists de DE). El script continua ",
          "directo a los violines de module score (seccion 6).\n")
}


# =============================================================================
# 2. IMMUNE SIGNATURES (Masopust et al. 2026) -- SIN CAMBIOS
# =============================================================================

immune_sigs <- list(
  # Table 1
  "T naive"          = c("CCR7","SELL","CD27","CD28","IL7R","ITGAL"),
  "T effector"       = c("GZMB","PRF1","IFNG","CD40LG"),
  "T activated"      = c("CD69","IL2RA","MKI67","HLA-DRA","CD38"),
  "T memory"         = c("ITGAL","FAS","CD58","ITGA4"),
  # Table 2
  "CD8 SLEC"         = c("KLRG1","IL7R","TCF7","TBX21","CX3CR1","CD27","CD57"),
  "CD8 MPEC"         = c("IL7R","CD27","KLRG1","TCF7","TBX21","CXCR3"),
  "CD8 LLEC"         = c("KLRG1","IL7R","CX3CR1","GZMB"),
  # Table 3
  "CD4 TH1"          = c("CXCR3","TBX21","IFNG"),
  "CD4 TH2"          = c("GATA3","IL4","IL5","IL13","PTGDR2"),
  "CD4 TH17"         = c("RORC","IL17A","CCR6"),
  "CD4 Treg"         = c("FOXP3","IL2RA","IL7R","CTLA4","TNFRSF18"),
  "CD4 TFH"          = c("CXCR5","BCL6","PDCD1","ICOS"),
  # Table 4
  "TCM"              = c("SELL","CCR7","CD27","IL7R","TCF7"),
  "TEM"              = c("CX3CR1","GZMB","PRF1"),
  "TRM"              = c("CD69","ITGAE","ITGA1","CXCR6","KLF2"),
  "TSCM"             = c("FAS","CCR7","CD27","CD28","IL7R","SELL"),
  # Table 5
  "TPEX"             = c("PDCD1","TOX","TCF7","BCL6","SLAMF6","CXCR3",
                          "LEF1","CD28","ENTPD1","XCL1","CXCR5"),
  "TEX-int"          = c("PDCD1","TOX","HAVCR2","TBX21","GZMB","PRF1",
                          "IFNG","CX3CR1"),
  "TEX-term"         = c("PDCD1","TOX","HAVCR2","GZMB","ENTPD1","CD101",
                          "TCF7","SLAMF6"),
  # Table 6
  "MAIT"             = c("CD161","KLRB1","SLC4A10"),
  "gamma-delta T"    = c("TRDC","TRGC1","TRGC2","KLRD1"),
  "NKT"              = c("CD3E","NCAM1","KLRB1","NKG7"),
  "NK cells"         = c("NCAM1","FCGR3A","GNLY","NKG7","KLRD1",
                          "KLRB1","PRF1","GZMB")
)

all_immune_genes <- unique(unlist(immune_sigs))
message("\nInmune signatures: ", length(immune_sigs))
message("Genes unicos: ", length(all_immune_genes))


# =============================================================================
# 3. TABLA DE OVERLAP: cada gene list vs cada immune signature
# =============================================================================

if (HAS_GENE_LISTS) {

overlap_df <- do.call(rbind, lapply(names(gene_lists), function(gl_name) {
  gl <- gene_lists[[gl_name]]
  do.call(rbind, lapply(names(immune_sigs), function(sig_name) {
    sig <- immune_sigs[[sig_name]]
    ov  <- intersect(gl, sig)
    data.frame(
      gene_list    = gl_name,
      immune_sig   = sig_name,
      n_gene_list  = length(gl),
      n_sig        = length(sig),
      n_overlap    = length(ov),
      pct_sig      = round(length(ov) / length(sig) * 100, 1),
      pct_list     = round(length(ov) / length(gl) * 100, 2),
      genes        = paste(sort(ov), collapse = ", "),
      stringsAsFactors = FALSE
    )
  }))
}))

write.csv(overlap_df, "TABLE_immune_overlap_all_genelists.csv", row.names = FALSE)
message("Tabla de overlap guardada.")

overlap_wide <- overlap_df %>%
  dplyr::select(gene_list, immune_sig, n_overlap) %>%
  pivot_wider(names_from = gene_list, values_from = n_overlap)

write.csv(overlap_wide, "TABLE_immune_overlap_wide.csv", row.names = FALSE)

overlap_detail <- overlap_df %>%
  filter(n_overlap > 0) %>%
  arrange(immune_sig, desc(n_overlap))

write.csv(overlap_detail, "TABLE_immune_overlap_detail_nonzero.csv", row.names = FALSE)
message("Tablas de overlap guardadas.")


# =============================================================================
# 4. HEATMAP DE OVERLAP (immune sig x gene list) -- SIN CAMBIOS
# =============================================================================

mat_overlap <- overlap_df %>%
  dplyr::select(gene_list, immune_sig, n_overlap) %>%
  pivot_wider(names_from = gene_list, values_from = n_overlap) %>%
  column_to_rownames("immune_sig") %>%
  as.matrix()

mat_pct <- overlap_df %>%
  dplyr::select(gene_list, immune_sig, pct_sig) %>%
  pivot_wider(names_from = gene_list, values_from = pct_sig) %>%
  column_to_rownames("immune_sig") %>%
  as.matrix()

svglite("TUMOR_immune_overlap_heatmap.svg", width = 9, height = 10)
suppressMessages(draw(
  Heatmap(
    mat_overlap,
    name              = "N genes",
    col               = colorRamp2(c(0, max(mat_overlap)/2, max(mat_overlap)),
                                    c("white","#FEE08B","#E41A1C")),
    cell_fun = function(j, i, x, y, width, height, fill) {
      v <- mat_overlap[i, j]
      p <- mat_pct[i, j]
      if (v > 0)
        grid.text(sprintf("%d\n(%.0f%%)", v, p), x, y,
                  gp = gpar(fontsize = 8,
                             col = ifelse(v > max(mat_overlap)*0.6,
                                          "white","grey20")))
    },
    cluster_rows      = TRUE,
    cluster_columns   = FALSE,
    show_row_dend     = FALSE,
    row_names_gp      = gpar(fontsize = 9),
    column_names_gp   = gpar(fontsize = 10, fontface = "bold"),
    column_names_rot  = 25,
    rect_gp           = gpar(col = "white", lwd = 1.5),
    heatmap_legend_param = list(title = "N genes\noverlap")
  ),
  column_title = "Immune signatures (Masopust 2026) x gene lists\nN overlap (% of signature)",
  column_title_gp = gpar(fontsize = 12, fontface = "bold")
))
dev.off()
message("Heatmap overlap guardado.")


# =============================================================================
# 5. BARPLOT DE OVERLAP POR IMMUNE SIGNATURE -- SIN CAMBIOS
# =============================================================================

list_cols <- c(
  "limma"                 = "#FDAE6B",
  "limma + Wilcoxon"      = "#F16913",
  "limma + Wilcoxon + LR" = "#D94801",
  "Consensus (4 methods)" = "#7B2D8B"
)

p_barplot_overlap <- overlap_df %>%
  filter(n_overlap > 0) %>%
  mutate(
    gene_list  = factor(gene_list, levels = names(gene_lists)),
    immune_sig = fct_reorder(immune_sig,
                              n_overlap * (gene_list == "Consensus (4 methods)"),
                              .fun = max)
  ) %>%
  ggplot(aes(x = immune_sig, y = n_overlap, fill = gene_list)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = ifelse(n_overlap > 0, n_overlap, "")),
            position = position_dodge(0.8),
            vjust = -0.3, size = 2.8, color = "grey30") +
  scale_fill_manual(values = list_cols, name = "Gene list") +
  coord_flip() +
  labs(
    title    = "Immune signature overlap across gene lists",
    subtitle = "N genes from each list matching each Masopust 2026 signature",
    x = NULL, y = "N genes in overlap"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(hjust = 0, face = "bold", size = 12),
    plot.subtitle   = element_text(hjust = 0, size = 9, color = "grey50"),
    legend.position = "top",
    legend.text     = element_text(size = 9),
    axis.text.y     = element_text(size = 9),
    panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3)
  )

ggsave("TUMOR_immune_overlap_barplot.svg",
       p_barplot_overlap, width = 11, height = 9, device = svglite)
message("Barplot overlap guardado.")

} # fin if (HAS_GENE_LISTS) -- secciones 3, 4, 5


# =============================================================================
# 6. AddModuleScore + VIOLINES INDIVIDUALES POR LISTA
#    (metastasis vs nonmetastasis, reemplaza fast vs slow)
# =============================================================================

DefaultAssay(sObj) <- "RNA"

message("\nCalculando module scores...")
set.seed(1234)   # reproducibilidad: AddModuleScore usa sample() para genes control
for (sig_name in names(immune_sigs)) {
  genes_ok <- immune_sigs[[sig_name]][
    immune_sigs[[sig_name]] %in% rownames(sObj)]
  if (length(genes_ok) < 2) next
  col_name <- paste0("imm_", gsub("[^A-Za-z0-9]","_", sig_name))
  sObj <- AddModuleScore(sObj, features = list(genes_ok),
                          nbin = 19, name = col_name)
  message("  Scored: ", sig_name)
}

score_cols <- paste0("imm_", gsub("[^A-Za-z0-9]","_", names(immune_sigs)), "1")
score_cols <- score_cols[score_cols %in% colnames(sObj@meta.data)]
names(score_cols) <- gsub("^imm_|1$","", score_cols) %>%
  gsub("_"," ",.) %>% trimws()

# Colores para metastasis / nonmetastasis (reemplaza fast/slow)
group_col_map <- c("metastasis" = "#E41A1C", "nonmetastasis" = "#377EB8")

make_violin <- function(score_col, title_label,
                         group_col = GROUP_COL,
                         highlight_genes = NULL) {
  df <- sObj@meta.data

  p <- ggplot(df, aes_string(x = group_col, y = score_col,
                               fill = group_col)) +
    geom_violin(alpha = 0.82, linewidth = 0.45, trim = FALSE) +
    geom_boxplot(width = 0.16, alpha = 0.55,
                 outlier.shape = NA, linewidth = 0.4) +
    geom_jitter(size = 0.25, alpha = 0.12,
                position = position_jitter(0.1), color = "grey40") +
    scale_fill_manual(values = group_col_map) +
    scale_x_discrete(labels = c("metastasis"    = "Metastasis",
                                 "nonmetastasis" = "Non-\nmetastasis")) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title      = element_text(hjust = 0.5, face = "bold", size = 11),
      plot.subtitle   = element_text(hjust = 0.5, size = 8, color = "grey50"),
      axis.text.x     = element_text(size = 11, face = "bold",
                                      color = c("#E41A1C","#377EB8"))
    ) +
    labs(title    = title_label,
         subtitle = "Masopust et al. 2026",
         x = NULL, y = "Module score") +
    geom_pwc(aes_string(group = group_col),
             method          = "wilcox_test",
             p.adjust.method = "bonferroni",
             label           = "p.adj.signif",
             tip.length      = 0,
             vjust           = 0.3,
             size            = 4)

  if (!is.null(highlight_genes)) {
    genes_str <- paste(sort(highlight_genes), collapse = ", ")
    p <- p + labs(caption = paste0("Genes: ", genes_str)) +
      theme(plot.caption = element_text(size = 6.5, color = "grey50",
                                         hjust = 0))
  }
  p
}

message("\nGuardando violines individuales (metastasis vs nonmetastasis)...")

for (i in seq_along(score_cols)) {
  sc    <- score_cols[i]
  nm    <- names(score_cols)[i]
  sig_genes_ok <- immune_sigs[[
    names(immune_sigs)[gsub("[^A-Za-z0-9]","_",names(immune_sigs)) ==
                         gsub("^imm_|1$","",sc) %>%
                         gsub("_"," ",.) %>% trimws() %>%
                         gsub("[^A-Za-z0-9]","_",.)]
  ]]
  if (is.null(sig_genes_ok)) sig_genes_ok <- character(0)

  p_v <- make_violin(sc, nm, highlight_genes = sig_genes_ok)
  fname <- sprintf("TUMOR_violin_immune_%02d_%s.svg", i,
                   gsub("[^A-Za-z0-9]","_", nm))
  ggsave(fname, p_v, width = 4.5, height = 5.5, device = svglite)
  message("  ", fname)
}

# Panel resumen (todos juntos)
violin_list <- lapply(seq_along(score_cols), function(i) {
  make_violin(score_cols[i], names(score_cols)[i])
})

p_panel <- wrap_plots(violin_list, ncol = 4) +
  plot_annotation(
    title    = "Immune cell signature scores -- Metastasis vs Non-metastasis",
    subtitle = "Masopust et al. 2026 (Tables 1-6)",
    theme    = theme(
      plot.title    = element_text(hjust=0.5, size=14, face="bold"),
      plot.subtitle = element_text(hjust=0.5, size=10, color="grey50")
    )
  )

n_rows <- ceiling(length(score_cols) / 4)
ggsave("TUMOR_immune_violins_panel.svg", p_panel,
       width = 18, height = n_rows * 5.5, device = svglite)
message("Panel combinado guardado.")


# =============================================================================
# 6b. (NUEVO) BREAKDOWN OPCIONAL POR CELLTYPE (15 tipos)
# =============================================================================
# Boxplot de cada module score por celltype, coloreado por metastasis status.
# Util porque ahora tienes 15 celltypes anotados y puede que el efecto de
# metastasis vs nonmetastasis dependa del tipo celular.

message("\nGuardando boxplots por celltype (15 tipos) x status...")

make_celltype_boxplot <- function(score_col, title_label) {
  df <- sObj@meta.data
  ggplot(df, aes_string(x = CELLTYPE_COL, y = score_col, fill = GROUP_COL)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.85, linewidth = 0.3,
                 position = position_dodge(0.75)) +
    scale_fill_manual(values = group_col_map, name = NULL,
                       labels = c("metastasis"="Metastasis",
                                  "nonmetastasis"="Non-metastasis")) +
    coord_flip() +
    theme_classic(base_size = 11) +
    theme(legend.position = "top",
          plot.title = element_text(hjust=0, face="bold", size=12)) +
    labs(title = title_label, x = NULL, y = "Module score")
}

for (i in seq_along(score_cols)) {
  p_ct <- make_celltype_boxplot(score_cols[i], names(score_cols)[i])
  fname <- sprintf("TUMOR_celltype_boxplot_immune_%02d_%s.svg", i,
                    gsub("[^A-Za-z0-9]","_", names(score_cols)[i]))
  ggsave(fname, p_ct, width = 7, height = 6, device = svglite)
}
message("Boxplots por celltype guardados.")


# =============================================================================
# 7. TABLA RESUMEN FINAL -- p-values de cada score, metastasis vs nonmetastasis
# =============================================================================

pval_table <- do.call(rbind, lapply(seq_along(score_cols), function(i) {
  sc <- score_cols[i]
  nm <- names(score_cols)[i]
  meta <- sObj@meta.data

  meta_vals <- meta[[sc]][meta[[GROUP_COL]] == "metastasis"]
  nonmeta_vals <- meta[[sc]][meta[[GROUP_COL]] == "nonmetastasis"]

  wt   <- wilcox.test(meta_vals, nonmeta_vals)
  fc   <- mean(meta_vals, na.rm=TRUE) - mean(nonmeta_vals, na.rm=TRUE)
  dir  <- ifelse(fc > 0, "Higher_metastasis", "Higher_nonmetastasis")

  data.frame(
    immune_signature = nm,
    mean_metastasis    = round(mean(meta_vals, na.rm=TRUE), 4),
    mean_nonmetastasis = round(mean(nonmeta_vals, na.rm=TRUE), 4),
    diff_meta_minus_nonmeta = round(fc, 4),
    direction  = dir,
    wilcox_p   = signif(wt$p.value, 4),
    wilcox_padj = signif(p.adjust(wt$p.value, method="BH"), 4),
    sig_stars  = case_when(
      wt$p.value < 0.001 ~ "***",
      wt$p.value < 0.01  ~ "**",
      wt$p.value < 0.05  ~ "*",
      TRUE               ~ "ns"
    ),
    n_in_limma = if (HAS_GENE_LISTS) sum(immune_sigs[[nm]] %in% genes_limma, na.rm=TRUE) else NA,
    n_in_limma_wilcox = if (HAS_GENE_LISTS) sum(immune_sigs[[nm]] %in% genes_limma_wilcox, na.rm=TRUE) else NA,
    n_in_limma_wilcox_lr = if (HAS_GENE_LISTS) sum(immune_sigs[[nm]] %in% genes_limma_wilcox_lr, na.rm=TRUE) else NA,
    n_in_consensus = if (HAS_GENE_LISTS) sum(immune_sigs[[nm]] %in% genes_consensus, na.rm=TRUE) else NA,
    genes_in_consensus = if (HAS_GENE_LISTS) {
      paste(sort(intersect(immune_sigs[[nm]], genes_consensus)), collapse = ", ")
    } else {
      NA_character_
    },
    stringsAsFactors = FALSE
  )
})) %>%
  arrange(wilcox_p)

if (!HAS_GENE_LISTS) {
  message("(Columnas n_in_limma / n_in_consensus quedaron en NA -- no habia ",
          "'scores_combined'/'our_consensus' disponibles)")
}

pval_table$wilcox_padj <- signif(p.adjust(pval_table$wilcox_p, method = "BH"), 4)

write.csv(pval_table, "TABLE_immune_scores_pvalues_overlap.csv", row.names = FALSE)
message("\nTabla p-values guardada: TABLE_immune_scores_pvalues_overlap.csv")


# =============================================================================
# 8. DOTPLOT RESUMEN: direccion + significancia de cada firma
# =============================================================================

p_summary <- pval_table %>%
  mutate(
    immune_signature = fct_reorder(immune_signature, diff_meta_minus_nonmeta),
    sig = wilcox_padj < 0.05
  ) %>%
  ggplot(aes(x = diff_meta_minus_nonmeta, y = immune_signature,
             color = direction, size = -log10(wilcox_padj + 1e-10),
             shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.5) +
  geom_point(alpha = 0.85) +
  geom_text(aes(label = sig_stars,
                x = diff_meta_minus_nonmeta +
                  ifelse(diff_meta_minus_nonmeta > 0, 0.002, -0.002)),
            size = 4, color = "grey20",
            hjust = ifelse(pval_table$diff_meta_minus_nonmeta > 0, 0, 1)) +
  scale_color_manual(
    values = c("Higher_metastasis" = "#E41A1C", "Higher_nonmetastasis" = "#377EB8"),
    name   = "Higher in",
    labels = c("Higher_metastasis" = "Metastasis", "Higher_nonmetastasis" = "Non-metastasis")
  ) +
  scale_size_continuous(range = c(2, 8), name = "-log10(padj)") +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     name = "padj<0.05",
                     labels = c("TRUE" = "Yes","FALSE" = "No")) +
  labs(
    title    = "Immune signature scores -- Metastasis vs Non-metastasis",
    subtitle = "Wilcoxon test  |  Size = significance  |  * padj<0.05",
    x = "Mean score difference (Metastasis - Non-metastasis)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust=0, face="bold", size=12),
    plot.subtitle = element_text(hjust=0, size=9, color="grey50"),
    axis.text.y   = element_text(size=9),
    panel.grid.major.x = element_line(color="grey92", linewidth=0.3)
  )

ggsave("TUMOR_immune_summary_dotplot.pdf",
       p_summary, width = 10, height = 9, device = cairo_pdf)
ggsave("TUMOR_immune_summary_dotplot.svg",
       p_summary, width = 10, height = 9, device = svglite)
ggsave("TUMOR_immune_summary_dotplot.tiff",
       p_summary, width = 10, height = 9, dpi = 300, compression = "lzw", device = "tiff")
message("Dotplot resumen guardado (pdf + svg + tiff).")


# =============================================================================
# 9. RESUMEN FINAL EN CONSOLA
# =============================================================================

message("\n======= RESUMEN =======")
message("Firmas inmunes sig (padj<0.05): ",
        sum(pval_table$wilcox_padj < 0.05))
message("\nTop 5 mas altas en Metastasis:")
pval_table %>% filter(direction=="Higher_metastasis") %>%
  head(5) %>%
  dplyr::select(immune_signature, diff_meta_minus_nonmeta, sig_stars) %>%
  print()
message("\nTop 5 mas altas en Non-metastasis:")
pval_table %>% filter(direction=="Higher_nonmetastasis") %>%
  head(5) %>%
  dplyr::select(immune_signature, diff_meta_minus_nonmeta, sig_stars) %>%
  print()

message("\nArchivos generados:")
message("  TABLAS:")
message("    TABLE_immune_overlap_all_genelists.csv")
message("    TABLE_immune_overlap_wide.csv")
message("    TABLE_immune_overlap_detail_nonzero.csv")
message("    TABLE_immune_scores_pvalues_overlap.csv")
message("  FIGURAS:")
message("    TUMOR_immune_overlap_heatmap.svg")
message("    TUMOR_immune_overlap_barplot.svg")
message("    TUMOR_immune_summary_dotplot.pdf/.svg/.tiff")
message("    TUMOR_immune_violins_panel.svg")
message("    TUMOR_violin_immune_XX_*.svg  (", length(score_cols),
        " violines individuales)")
message("    TUMOR_celltype_boxplot_immune_XX_*.svg  (", length(score_cols),
        " boxplots por celltype)")
