# =============================================================================
# FIBROBLASTOS / CAFs -- composicion, module scores, violines, heatmap y
# butterfly plot, en las 4 combinaciones malignant/normal x metastasis
# =============================================================================
# Usa el objeto tumor ya anotado (Tumor_6samples_multiAnnotated.rds, del
# script 06) y los resultados de DE ya calculados en ./DE_results/ (del
# script 10) para el butterfly plot.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(ggrepel)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

CUTOFFpadj <- 0.05

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
DefaultAssay(tumor) <- "RNA"

MALIGNANT_COL <- "scMalignantFinder_prediction"
STATUS_COL    <- "status"
CELLTYPE_COL  <- "singleRlabels_main"   # aqui SI tiene "Fibroblasts" como categoria

tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                  as.character(tumor@meta.data[[STATUS_COL]]))
group4_levels <- c("Malignant - metastasis", "Malignant - nonmetastasis",
                    "Normal - metastasis",    "Normal - nonmetastasis")
group4_levels <- group4_levels[group4_levels %in% unique(tumor@meta.data$group4)]
tumor@meta.data$group4 <- factor(tumor@meta.data$group4, levels = group4_levels)

group4_colors <- setNames(c("#E41A1C", "#FB9A99", "#377EB8", "#A6CEE3")[seq_along(group4_levels)],
                           group4_levels)

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 8, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_heatmap_multi <- function(draw_fun, filename_base, width = 8, height = 8, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); draw_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); draw_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); draw_fun(); dev.off()
}

# =============================================================================
# 0. FIRMAS CAF/FIBROBLASTO (literatura estandar: Ohlund 2017, Elyada 2019)
# =============================================================================
caf_sigs <- list(
  "Pan-fibroblast" = c("COL1A1","COL1A2","COL3A1","DCN","LUM","PDGFRA","PDGFRB","VIM"),
  "myCAF"          = c("ACTA2","TAGLN","MYL9","MYH11","POSTN","TPM1","TPM2"),
  "iCAF"           = c("IL6","CXCL12","PDGFRA","CFD","LMNA","IL8","CXCL1","CXCL2"),
  "apCAF"          = c("HLA-DRA","HLA-DRB1","CD74","HLA-DQA1")
)
canonical_genes <- c("ACTA2","FAP","PDGFRA","PDGFRB","COL1A1","COL1A2","POSTN","FN1")
canonical_genes <- canonical_genes[canonical_genes %in% rownames(tumor)]

message("Genes CAF encontrados en el objeto: ", length(canonical_genes), " / 8")
for (nm in names(caf_sigs)) {
  ok <- sum(caf_sigs[[nm]] %in% rownames(tumor))
  message("  ", nm, ": ", ok, " / ", length(caf_sigs[[nm]]), " genes presentes")
}

# =============================================================================
# 1. COMPOSICION: % de Fibroblasts en cada uno de los 4 grupos
# =============================================================================
comp_tab <- tumor@meta.data %>%
  count(group4, .data[[CELLTYPE_COL]]) %>%
  group_by(group4) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  rename(celltype = 2)

fibro_comp <- comp_tab %>% filter(celltype == "Fibroblasts")
write.csv(fibro_comp, "TABLE_fibroblast_composition_4groups.csv", row.names = FALSE)
message("\n% de Fibroblasts por grupo:")
print(fibro_comp %>% dplyr::select(group4, n, pct))

p_comp <- ggplot(fibro_comp, aes(x = group4, y = pct, fill = group4)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d)", pct, n)), vjust = -0.3, size = 3.2) +
  scale_fill_manual(values = group4_colors) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1)) +
  labs(title = "% de Fibroblastos por grupo", x = NULL, y = "% of cells")
save_ggplot_multi(p_comp, "figures_fibroblast_CAF/BARPLOT_fibroblast_composition_4groups",
                   width = 6, height = 6)

# =============================================================================
# 2. MODULE SCORES CAF (AddModuleScore) -- violines por grupo
# =============================================================================
set.seed(1234)   # reproducibilidad: AddModuleScore usa sample() para genes control
for (nm in names(caf_sigs)) {
  genes_ok <- caf_sigs[[nm]][caf_sigs[[nm]] %in% rownames(tumor)]
  if (length(genes_ok) < 2) next
  col_name <- paste0("caf_", gsub("[^A-Za-z0-9]", "_", nm))
  tumor <- AddModuleScore(tumor, features = list(genes_ok), name = col_name, nbin = 19)
}
caf_score_cols <- grep("^caf_.*1$", colnames(tumor@meta.data), value = TRUE)
names(caf_score_cols) <- gsub("^caf_|1$", "", caf_score_cols) %>% gsub("_", "-", .)

for (i in seq_along(caf_score_cols)) {
  sc <- caf_score_cols[i]; nm <- names(caf_score_cols)[i]
  df <- tumor@meta.data

  p_v <- ggplot(df, aes(x = group4, y = .data[[sc]], fill = group4)) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
    scale_fill_manual(values = group4_colors) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1)) +
    labs(title = paste0("CAF module score: ", nm), x = NULL, y = "Module score") +
    ggpubr::stat_compare_means(comparisons = combn(group4_levels, 2, simplify = FALSE),
                                method = "wilcox.test", label = "p.signif",
                                step.increase = 0.08, tip.length = 0.01, size = 3)

  save_ggplot_multi(p_v, sprintf("figures_fibroblast_CAF/VIOLIN_caf_score_%s", nm),
                     width = 7, height = 6.5)
}

# --- Tabla: valores de module score CAF por celula (largo) ------------------
# IMPORTANTE: se usa unname(caf_score_cols) en select()/pivot_longer() --
# select() con all_of() sobre un vector CON nombres renombra las columnas
# automaticamente (comportamiento de tidyselect), lo que rompe el
# pivot_longer() posterior si se usa el vector con nombres dos veces.
caf_scores_long <- tumor@meta.data %>%
  tibble::rownames_to_column("cell_barcode") %>%
  dplyr::select(cell_barcode, group4, all_of(unname(caf_score_cols))) %>%
  pivot_longer(all_of(unname(caf_score_cols)), names_to = "signature_col", values_to = "score") %>%
  mutate(signature = names(caf_score_cols)[match(signature_col, caf_score_cols)]) %>%
  dplyr::select(cell_barcode, group4, signature, score)
write.csv(caf_scores_long, "TABLE_caf_module_scores_by_cell.csv", row.names = FALSE)

# --- Tabla: resumen (mean/median/sd/n) de cada score CAF por grupo, con
#     test de Wilcoxon pairwise (igual que en las figuras) ------------------
caf_scores_summary <- caf_scores_long %>%
  group_by(signature, group4) %>%
  summarise(n = n(), mean_score = mean(score), median_score = median(score),
            sd_score = sd(score), .groups = "drop")
write.csv(caf_scores_summary, "TABLE_caf_module_scores_summary_by_group.csv", row.names = FALSE)

caf_wilcox <- bind_rows(lapply(names(caf_score_cols), function(sc) {
  nm <- names(caf_score_cols)[match(sc, caf_score_cols)]
  pairs <- combn(group4_levels, 2, simplify = FALSE)
  bind_rows(lapply(pairs, function(p) {
    x <- tumor@meta.data[[sc]][tumor@meta.data$group4 == p[1]]
    y <- tumor@meta.data[[sc]][tumor@meta.data$group4 == p[2]]
    wt <- tryCatch(wilcox.test(x, y), error = function(e) list(p.value = NA))
    data.frame(signature = nm, group_A = p[1], group_B = p[2], p_value = wt$p.value)
  }))
}))
caf_wilcox$padj <- p.adjust(caf_wilcox$p_value, method = "BH")
write.csv(caf_wilcox, "TABLE_caf_module_scores_wilcoxon_pairwise.csv", row.names = FALSE)

# =============================================================================
# 3. VIOLINES DE GENES CANONICOS individuales (expresion cruda log-normalizada)
# =============================================================================
expr_df <- FetchData(tumor, vars = c(canonical_genes, "group4"))

# --- Tabla: expresion cruda por celula (largo) -------------------------------
expr_long <- expr_df %>%
  tibble::rownames_to_column("cell_barcode") %>%
  pivot_longer(all_of(canonical_genes), names_to = "gene", values_to = "expression")
write.csv(expr_long, "TABLE_canonical_gene_expression_by_cell.csv", row.names = FALSE)

# --- Tabla: resumen por gen x grupo, con Wilcoxon pairwise -------------------
expr_summary <- expr_long %>%
  group_by(gene, group4) %>%
  summarise(n = n(), mean_expr = mean(expression), median_expr = median(expression),
            pct_expressing = mean(expression > 0) * 100, .groups = "drop")
write.csv(expr_summary, "TABLE_canonical_gene_expression_summary_by_group.csv", row.names = FALSE)

gene_wilcox <- bind_rows(lapply(canonical_genes, function(g) {
  pairs <- combn(group4_levels, 2, simplify = FALSE)
  bind_rows(lapply(pairs, function(p) {
    x <- expr_df[[g]][expr_df$group4 == p[1]]
    y <- expr_df[[g]][expr_df$group4 == p[2]]
    wt <- tryCatch(wilcox.test(x, y), error = function(e) list(p.value = NA))
    data.frame(gene = g, group_A = p[1], group_B = p[2], p_value = wt$p.value)
  }))
}))
gene_wilcox$padj <- p.adjust(gene_wilcox$p_value, method = "BH")
write.csv(gene_wilcox, "TABLE_canonical_gene_expression_wilcoxon_pairwise.csv", row.names = FALSE)

for (g in canonical_genes) {
  p_g <- ggplot(expr_df, aes(x = group4, y = .data[[g]], fill = group4)) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.6) +
    geom_jitter(width = 0.15, size = 0.6, alpha = 0.5, color = "black") +
    scale_fill_manual(values = group4_colors) +
    theme_classic(base_size = 11) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1)) +
    labs(title = g, x = NULL, y = "Log-normalized expression") +
    ggpubr::stat_compare_means(comparisons = combn(group4_levels, 2, simplify = FALSE),
                                method = "wilcox.test", label = "p.signif",
                                step.increase = 0.08, tip.length = 0.01, size = 3)
  save_ggplot_multi(p_g, sprintf("figures_fibroblast_CAF/VIOLIN_gene_%s", g),
                     width = 6.5, height = 6)
}

# =============================================================================
# 4. HEATMAP: expresion media (pseudobulk simple por grupo) de genes CAF
# =============================================================================
all_caf_genes <- unique(unlist(caf_sigs))
all_caf_genes <- all_caf_genes[all_caf_genes %in% rownames(tumor)]

expr_all <- FetchData(tumor, vars = c(all_caf_genes, "group4"))
mean_expr <- expr_all %>%
  group_by(group4) %>%
  summarise(across(all_of(all_caf_genes), mean), .groups = "drop") %>%
  column_to_rownames("group4") %>%
  t()

# z-score por gen (fila), para que el heatmap muestre patron relativo
mean_expr_z <- t(scale(t(mean_expr)))
mean_expr_z[is.na(mean_expr_z)] <- 0

write.csv(as.data.frame(mean_expr), "TABLE_caf_genes_mean_expression_raw.csv")
write.csv(as.data.frame(mean_expr_z), "TABLE_caf_genes_mean_expression_zscore.csv")

# -----------------------------------------------------------------------
# SIGNIFICANCIA: hasta aqui el heatmap era puramente descriptivo (solo la
# media por grupo, sin ningun test). Ahora se anade significancia real:
# para cada gen, se compara cada uno de los otros 3 grupos contra
# "Malignant - metastasis" (grupo de referencia, el eje central de todo
# el analisis) con un test de Wilcoxon celula-a-celula, corrigiendo por
# BH DENTRO de cada comparacion (sobre el set de genes CAF). La columna
# de referencia queda sin asterisco (no tiene sentido comparar un grupo
# contra si mismo).
# -----------------------------------------------------------------------
REF_GROUP <- "Malignant - metastasis"
other_groups <- setdiff(group4_levels, REF_GROUP)

caf_sig_pvals <- sapply(other_groups, function(g) {
  sapply(all_caf_genes, function(gene) {
    x <- expr_all[[gene]][expr_all$group4 == g]
    y <- expr_all[[gene]][expr_all$group4 == REF_GROUP]
    if (length(x) < 2 || length(y) < 2 || sd(c(x, y)) == 0) return(NA_real_)
    wilcox.test(x, y)$p.value
  })
})
rownames(caf_sig_pvals) <- all_caf_genes

caf_sig_padj <- apply(caf_sig_pvals, 2, p.adjust, method = "BH")  # BH por columna (por comparacion)

write.csv(as.data.frame(caf_sig_pvals), "TABLE_caf_genes_heatmap_pvalues_vs_reference.csv")
write.csv(as.data.frame(caf_sig_padj),  "TABLE_caf_genes_heatmap_padj_vs_reference.csv")

# Matriz de padj alineada con las columnas del heatmap (mean_expr_z), con
# NA (sin asterisco) en la columna de referencia
padj_for_heatmap <- matrix(NA_real_, nrow = nrow(mean_expr_z), ncol = ncol(mean_expr_z),
                            dimnames = dimnames(mean_expr_z))
padj_for_heatmap[rownames(caf_sig_padj), colnames(caf_sig_padj)] <- caf_sig_padj

# Anotacion de fila: a que firma pertenece cada gen
gene_sig <- sapply(rownames(mean_expr_z), function(g) {
  hits <- names(caf_sigs)[sapply(caf_sigs, function(s) g %in% s)]
  hits[1]
})
sig_colors <- setNames(RColorBrewer::brewer.pal(length(caf_sigs), "Set2"), names(caf_sigs))
row_ann <- rowAnnotation(Signature = gene_sig, col = list(Signature = sig_colors))

draw_caf_ht <- function() {
  draw(Heatmap(
    mean_expr_z, name = "Z-score\n(expr. media)",
    col = colorRamp2(c(-2, 0, 2), c("#377EB8", "white", "#E41A1C")),
    left_annotation = row_ann,
    cluster_columns = FALSE,
    row_names_gp = gpar(fontsize = 9),
    column_names_gp = gpar(fontsize = 10, fontface = "bold"),
    column_title = paste0("Expresion media de genes CAF por grupo (z-score por fila)\n",
                           "* = padj<0.05 vs ", REF_GROUP, " (Wilcoxon, BH)"),
    column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      p <- padj_for_heatmap[i, j]
      if (!is.na(p) && p < CUTOFFpadj) {
        grid.text("*", x, y, gp = gpar(fontsize = 13, fontface = "bold",
                                        col = ifelse(abs(mean_expr_z[i, j]) > 1, "white", "black")))
      }
    },
    rect_gp = gpar(col = "white", lwd = 0.5)
  ))
}
save_heatmap_multi(draw_caf_ht, "figures_fibroblast_CAF/HEATMAP_caf_genes_mean_expression",
                    width = 8, height = max(6, 0.3 * length(all_caf_genes) + 2))

# =============================================================================
# 5. BUTTERFLY PLOT (scatter de 4 cuadrantes) usando los resultados de DE
#    ya calculados en DE_results/
# =============================================================================
# LOGICA: cruzamos el logFC de una comparacion (eje X) contra el logFC de
# otra comparacion (eje Y), gen por gen. Cada cuadrante tiene un
# significado biologico distinto:
#   arriba-derecha  = sube en ambas comparaciones (efecto consistente)
#   abajo-izquierda = baja en ambas (efecto consistente, direccion opuesta)
#   arriba-izquierda / abajo-derecha = efectos discordantes entre las 2
#     comparaciones (el gen se comporta distinto segun el eje biologico)
#
# Comparaciones elegidas:
#   X = malig_meta_vs_normal_meta   (efecto de MALIGNIDAD, dentro de metastasis)
#   Y = malig_meta_vs_malig_nonmeta (efecto de METASTASIS, dentro de malignas)
# Los genes CAF se resaltan para ver si el programa fibroblastico se mueve
# en la misma direccion en los dos ejes o es especifico de uno solo.

scoresA <- readRDS("DE_results/scores_combined_malig_meta_vs_normal_meta.rds")
scoresB <- readRDS("DE_results/scores_combined_malig_meta_vs_malig_nonmeta.rds")

butterfly_df <- scoresA %>%
  dplyr::select(gene, logFC_A = limma_logFC, padj_A = limma_padj) %>%
  inner_join(scoresB %>% dplyr::select(gene, logFC_B = limma_logFC, padj_B = limma_padj),
             by = "gene") %>%
  mutate(
    is_caf = gene %in% all_caf_genes,
    quadrant = case_when(
      logFC_A > 0 & logFC_B > 0 ~ "++ (sube en ambas)",
      logFC_A < 0 & logFC_B < 0 ~ "-- (baja en ambas)",
      logFC_A > 0 & logFC_B < 0 ~ "+- (discordante)",
      logFC_A < 0 & logFC_B > 0 ~ "-+ (discordante)",
      TRUE ~ "0"
    )
  )

write.csv(butterfly_df, "TABLE_butterfly_malignancy_vs_metastasis.csv", row.names = FALSE)

p_butterfly <- ggplot(butterfly_df, aes(x = logFC_A, y = logFC_B)) +
  geom_point(data = ~filter(.x, !is_caf), color = "grey80", size = 0.6, alpha = 0.5) +
  geom_point(data = ~filter(.x, is_caf), aes(color = quadrant), size = 2.2) +
  geom_text_repel(data = ~filter(.x, is_caf), aes(label = gene), size = 3,
                   max.overlaps = 20, segment.size = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  scale_color_brewer(palette = "Set1", name = "Cuadrante\n(solo genes CAF)") +
  theme_classic(base_size = 11) +
  labs(
    title = "Butterfly plot: efecto de malignidad vs efecto de metastasis",
    subtitle = "Genes CAF resaltados. Gris = resto de genes.",
    x = "logFC -- Malignant vs Normal (dentro de metastasis)",
    y = "logFC -- Metastasis vs Nonmetastasis (dentro de malignas)"
  )

save_ggplot_multi(p_butterfly, "figures_fibroblast_CAF/BUTTERFLY_malignancy_vs_metastasis",
                   width = 10, height = 8)

message("\nDistribucion de genes CAF por cuadrante del butterfly plot:")
print(table(butterfly_df$quadrant[butterfly_df$is_caf]))

saveRDS(tumor, "Tumor_6samples_withCAFscores.rds")

message("\n============================================================")
message("LISTO. Archivos generados:")
message("  TABLAS:")
message("    TABLE_fibroblast_composition_4groups.csv")
message("    TABLE_caf_module_scores_by_cell.csv")
message("    TABLE_caf_module_scores_summary_by_group.csv")
message("    TABLE_caf_module_scores_wilcoxon_pairwise.csv")
message("    TABLE_canonical_gene_expression_by_cell.csv")
message("    TABLE_canonical_gene_expression_summary_by_group.csv")
message("    TABLE_canonical_gene_expression_wilcoxon_pairwise.csv")
message("    TABLE_caf_genes_mean_expression_raw.csv")
message("    TABLE_caf_genes_mean_expression_zscore.csv")
message("    TABLE_butterfly_malignancy_vs_metastasis.csv")
message("  OBJETO: Tumor_6samples_withCAFscores.rds")
message("  FIGURAS (figures_fibroblast_CAF/):")
message("    BARPLOT_fibroblast_composition_4groups.*")
message("    VIOLIN_caf_score_*.*  (", length(caf_score_cols), " firmas)")
message("    VIOLIN_gene_*.*  (", length(canonical_genes), " genes)")
message("    HEATMAP_caf_genes_mean_expression.*")
message("    BUTTERFLY_malignancy_vs_metastasis.*")
message("============================================================")
