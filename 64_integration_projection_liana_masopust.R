# =============================================================================
# INTEGRACION -- proyeccion de referencia + interacciones LIANA/CellPhoneDB
# =============================================================================
# 3 analisis independientes:
#   PARTE A: red/heatmap de interacciones Bcell <-> Tumor y Bcell <-> resto
#            de inmunes, comparando meta_niche vs nonmeta_niche (usa
#            directamente las 2 tablas LIANA, agregadas por par de celltype)
#   PARTE B: expresion real de genes CAF/ECM (celula a celula), comparando
#            celulas TUMOR que se proyectaron como "Epithelial" en el atlas
#            vs las que se proyectaron como "Fibroblasts"/"T cells" --
#            responde si la dispersion rara del script 60-63 es señal CAF/
#            EMT real o no. Usa los objetos ya mapeados, no las tablas LIANA.
#   PARTE C: proyeccion IMMUNE coloreada por consensus_celltype (Masopust),
#            para comparar visualmente contra el esquema de celltype usado
#            en las tablas LIANA (Th1/Th17/nsCD4/etc, un esquema DISTINTO).
#
# LIMITACION IMPORTANTE: las tablas LIANA estan agregadas por PAR DE
# CELLTYPE (source/target), no tienen barcode de celula individual -- no
# es posible cruzar una celula concreta proyectada sobre el atlas con una
# fila concreta de la tabla LIANA. Por eso la PARTE B usa expresion directa
# de los objetos Seurat (no las tablas LIANA) para responder esa pregunta.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggnewscale)
library(patchwork)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_reference_mapping", showWarnings = FALSE)
dir.create("figures_liana", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 10, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

PVAL_CUTOFF <- 0.05

# =============================================================================
# PARTE A -- Bcell <-> Tumor y Bcell <-> resto de inmunes, meta vs nonmeta
# =============================================================================
liana_meta    <- read.csv("Liana_meta_niche.csv")
liana_nonmeta <- read.csv("Liana_nonmeta_niche.csv")

liana_meta$condition    <- "Metastasis"
liana_nonmeta$condition <- "Nonmetastasis"
liana_all <- bind_rows(liana_meta, liana_nonmeta)

bcell_pairs <- liana_all %>%
  filter(source == "Bcell" | target == "Bcell", pvalue < PVAL_CUTOFF) %>%
  mutate(partner = ifelse(source == "Bcell", target, source),
         direction = ifelse(source == "Bcell", "Bcell -> partner", "partner -> Bcell"),
         pair_label = paste0(ligand, " -> ", receptor))

write.csv(bcell_pairs, "TABLE_liana_Bcell_interactions_meta_vs_nonmeta.csv", row.names = FALSE)

# --- Resumen: numero de interacciones significativas por socio, condicion --
bcell_summary <- bcell_pairs %>%
  count(partner, condition, direction) %>%
  complete(partner, condition, direction, fill = list(n = 0))

p_bcell_summary <- ggplot(bcell_summary, aes(x = partner, y = n, fill = condition)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  facet_wrap(~direction, ncol = 1) +
  scale_fill_manual(values = c("Metastasis" = "#E41A1C", "Nonmetastasis" = "#377EB8")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
  labs(title = "Interacciones significativas de Bcell, por socio y direccion",
       subtitle = paste0("pvalue < ", PVAL_CUTOFF, " (LIANA/CellPhoneDB)"),
       x = NULL, y = "N interacciones significativas")

save_plot_multi(p_bcell_summary, "figures_liana/BARPLOT_Bcell_interactions_summary", width = 9, height = 8)

# --- Detalle: pares ligando-receptor Bcell <-> Tumor especificamente -------
bcell_tumor <- bcell_pairs %>% filter(partner == "Tumor")
write.csv(bcell_tumor, "TABLE_liana_Bcell_Tumor_pairs.csv", row.names = FALSE)

p_bcell_tumor <- ggplot(bcell_tumor, aes(x = condition, y = pair_label, size = -log10(pvalue + 1e-4),
                                          color = lr.mean)) +
  geom_point() +
  facet_wrap(~direction, scales = "free_y") +
  scale_color_gradient(low = "#377EB8", high = "#E41A1C", name = "lr.mean") +
  theme_classic(base_size = 9) +
  labs(title = "Bcell <-> Tumor -- pares ligando-receptor significativos",
       x = NULL, y = NULL, size = "-log10(pvalue)")

save_plot_multi(p_bcell_tumor, "figures_liana/DOTPLOT_Bcell_Tumor_pairs", width = 10, height = 6)

message("=== PARTE A lista ===")
message("Interacciones Bcell<->Tumor significativas: metastasis=",
        sum(bcell_tumor$condition == "Metastasis"), ", nonmetastasis=",
        sum(bcell_tumor$condition == "Nonmetastasis"))

# =============================================================================
# PARTE B -- genes CAF/ECM: tumor "como Epithelial" vs tumor "como
# Fibroblasts/T cells" en el atlas (celula a celula, NO usa las tablas LIANA)
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

CAF_ECM_GENES <- c("COL1A1", "COL1A2", "COL3A1", "FN1", "ACTA2", "ITGB1", "VIM", "PDGFRB")

get_tumor_expr_by_region <- function(query_mapped, niche_label) {
  tumor_cells <- colnames(query_mapped)[query_mapped$compartment == "Tumor"]
  genes_present <- CAF_ECM_GENES[CAF_ECM_GENES %in% rownames(query_mapped)]
  expr <- FetchData(query_mapped, vars = c(genes_present, "predicted.atlas_subcluster"), cells = tumor_cells)
  expr$niche <- niche_label
  # Se agrupan las regiones del atlas en "Epithelial" (esperado) vs
  # "Non-epithelial" (T cells/Myeloid/Fibroblasts -- la dispersion a
  # explicar)
  expr$atlas_region_group <- ifelse(expr$predicted.atlas_subcluster == "Epithelial",
                                     "Epithelial (esperado)", "Non-epithelial (T/Myeloid/Fibro)")
  expr
}

expr_combined <- bind_rows(
  get_tumor_expr_by_region(niche_mapped, "Niche"),
  get_tumor_expr_by_region(nonniche_mapped, "Nonniche")
)

genes_present <- CAF_ECM_GENES[CAF_ECM_GENES %in% colnames(expr_combined)]
expr_long <- expr_combined %>%
  pivot_longer(all_of(genes_present), names_to = "gene", values_to = "expression")

message("\nN celulas TUMOR por grupo de region del atlas:")
print(table(expr_combined$atlas_region_group, expr_combined$niche))

# --- Test Wilcoxon por gen: Epithelial vs Non-epithelial --------------------
wilcox_res <- lapply(genes_present, function(g) {
  x <- expr_combined[[g]][expr_combined$atlas_region_group == "Epithelial (esperado)"]
  y <- expr_combined[[g]][expr_combined$atlas_region_group == "Non-epithelial (T/Myeloid/Fibro)"]
  wt <- tryCatch(wilcox.test(y, x), error = function(e) list(p.value = NA_real_))  # y vs x: Non-epi vs Epi
  data.frame(gene = g, mean_epithelial = mean(x), mean_non_epithelial = mean(y), p_value = wt$p.value)
})
wilcox_res <- bind_rows(wilcox_res)
wilcox_res$padj <- p.adjust(wilcox_res$p_value, method = "BH")
write.csv(wilcox_res, "TABLE_tumor_CAF_ECM_epithelial_vs_nonepithelial_wilcoxon.csv", row.names = FALSE)
message("\nWilcoxon (Non-epithelial vs Epithelial), genes CAF/ECM:")
print(wilcox_res)

p_caf_ecm <- ggplot(expr_long, aes(x = atlas_region_group, y = expression, fill = atlas_region_group)) +
  geom_violin(alpha = 0.6, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.2, outlier.shape = NA, fill = "white", alpha = 0.85, linewidth = 0.3, fatten = 2) +
  facet_wrap(~gene, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("Epithelial (esperado)" = "#F2A9A0",
                                "Non-epithelial (T/Myeloid/Fibro)" = "#8E6BAF")) +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        strip.text = element_text(face = "bold")) +
  labs(title = "Genes CAF/ECM -- celulas TUMOR: Epithelial vs Non-epithelial (region del atlas)",
       subtitle = "Wilcoxon por gen -- ver TABLE_tumor_CAF_ECM_epithelial_vs_nonepithelial_wilcoxon.csv",
       x = NULL, y = "Expression", fill = NULL)

save_plot_multi(p_caf_ecm, "figures_reference_mapping/VIOLIN_tumor_CAF_ECM_by_atlas_region",
                 width = 11, height = 7)

message("\n=== PARTE B lista ===")

# =============================================================================
# PARTE C -- proyeccion IMMUNE coloreada por consensus_celltype (Masopust)
# =============================================================================
atlas <- readRDS("reference_atlas/atlas_with_umap_model.rds")
atlas_umap_df <- as.data.frame(Embeddings(atlas, "umap"))
colnames(atlas_umap_df) <- c("UMAP_1", "UMAP_2")
atlas_umap_df$atlas_classification <- atlas@meta.data$atlas_classification

atlas_colors <- c(
  "T cells" = "#AAB8E8", "Epithelial" = "#F2A9A0", "Myeloid" = "#A8D8A8",
  "Immune/Myeloid" = "#A8D8A8", "Fibroblasts" = "#E8EDA0", "B cells" = "#FFD199",
  "Mast" = "#EFC2DE", "Endothelial" = "#C9B8DC", "Muscle" = "#D3D3D3"
)

plot_masopust_panel <- function(query_mapped, niche_label) {
  embed <- Embeddings(query_mapped, "ref.umap")
  df <- data.frame(UMAP_1 = embed[, 1], UMAP_2 = embed[, 2],
                    compartment = query_mapped$compartment,
                    consensus_celltype = query_mapped$celltype_own) %>%
    filter(compartment == "Immune")

  ggplot() +
    geom_point(data = atlas_umap_df, aes(x = UMAP_1, y = UMAP_2, color = atlas_classification),
               size = 0.3, alpha = 0.5) +
    scale_color_manual(values = atlas_colors, guide = "none") +
    ggnewscale::new_scale_color() +
    geom_point(data = df, aes(x = UMAP_1, y = UMAP_2, color = consensus_celltype), size = 1) +
    theme_classic(base_size = 9) +
    labs(title = paste0(niche_label, " -- Immune, coloreado por consensus_celltype (Masopust)"),
         x = "UMAP 1", y = "UMAP 2", color = "consensus_\ncelltype") +
    theme(legend.text = element_text(size = 6), legend.key.size = unit(0.3, "cm"))
}

p_niche_masopust    <- plot_masopust_panel(niche_mapped,    "Niche")
p_nonniche_masopust <- plot_masopust_panel(nonniche_mapped, "Nonniche")

grid_masopust <- p_niche_masopust | p_nonniche_masopust
save_plot_multi(grid_masopust, "figures_reference_mapping/PROJECTION_immune_masopust_celltype",
                 width = 15, height = 7)

message("\n=== PARTE C lista ===")
message("\n============================================================")
message("LISTO -- TODO:")
message("  TABLE_liana_Bcell_interactions_meta_vs_nonmeta.csv")
message("  TABLE_liana_Bcell_Tumor_pairs.csv")
message("  TABLE_tumor_CAF_ECM_epithelial_vs_nonepithelial_wilcoxon.csv")
message("  figures_liana/BARPLOT_Bcell_interactions_summary.*")
message("  figures_liana/DOTPLOT_Bcell_Tumor_pairs.*")
message("  figures_reference_mapping/VIOLIN_tumor_CAF_ECM_by_atlas_region.*")
message("  figures_reference_mapping/PROJECTION_immune_masopust_celltype.*")
message("============================================================")
