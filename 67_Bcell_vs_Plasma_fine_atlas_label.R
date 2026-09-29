# =============================================================================
# ¿Las "Bcell" propias son B cells o Plasma? -- etiqueta FINA del atlas
# =============================================================================
# atlas_classification (la columna usada en el mapeo, scripts 60-64) funde
# Plasma dentro de "B cells" (3577 de 14070 celulas). Immune_Classification
# si las separa. Este script asigna a cada celula immune propia la etiqueta
# fina de sus vecinos mas cercanos en el UMAP del atlas, y comprueba el
# resultado con expresion de marcadores B vs plasmaticos.
#
# APROXIMACION: kNN en el espacio UMAP (coordenadas ref.umap de MapQuery vs
# UMAP del atlas), no transferencia de etiquetas en el espacio PCA. Sirve
# para ver en que isla cae cada celula; la version rigurosa seria anadir la
# etiqueta fina como refdata en MapQuery (script 60).
#
# Requiere haber creado los archivos ligeros del atlas (scripts 61-64 los
# crean solos la primera vez) y los .rds mapeados del script 60.

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(svglite)
library(RANN)   # kNN rapido; se instala como dependencia de Seurat

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_reference_mapping", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 10, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

K_NEIGHBORS     <- 15   # vecinos del atlas usados para la etiqueta de cada celula
MIN_CELLS_GROUP <- 5    # grupos con menos celulas no se muestran en el dotplot

# =============================================================================
# PASO 1: atlas ligero + etiqueta fina combinada
# =============================================================================
atlas_meta_path <- "reference_atlas/atlas_metadata_light.rds"
atlas_umap_path <- "reference_atlas/atlas_umap_light.rds"

# Si los archivos ligeros no estan en reference_atlas/, se crean UNA SOLA VEZ
# desde el atlas completo (lento) y quedan guardados para las siguientes corridas
if (!file.exists(atlas_meta_path) || !file.exists(atlas_umap_path)) {
  message("Archivos ligeros del atlas no encontrados en reference_atlas/ -- se crean ahora ",
          "desde el atlas completo (lento, SOLO esta vez)...")
  atlas_full <- readRDS("reference_atlas/atlas_with_umap_model.rds")
  saveRDS(atlas_full@meta.data, atlas_meta_path)
  saveRDS(as.data.frame(Embeddings(atlas_full, "umap")), atlas_umap_path)
  rm(atlas_full); gc()
}

atlas_meta <- readRDS(atlas_meta_path)
atlas_umap <- readRDS(atlas_umap_path)
atlas_umap <- as.data.frame(atlas_umap[rownames(atlas_meta), 1:2])
colnames(atlas_umap) <- c("UMAP_1", "UMAP_2")

# Immune_Classification es NA fuera del compartimento immune: en ese caso se
# conserva la etiqueta gruesa, marcada como "sin etiqueta fina"
atlas_fine <- ifelse(is.na(atlas_meta$Immune_Classification),
                     paste0("(sin etiqueta fina) ", atlas_meta$atlas_classification),
                     as.character(atlas_meta$Immune_Classification))
message("Etiquetas finas en el atlas (n celulas):")
print(sort(table(atlas_fine), decreasing = TRUE))

# =============================================================================
# PASO 2: etiqueta fina por kNN para cada celula IMMUNE propia
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

knn_fine_label <- function(query_mapped, niche_label) {
  meta  <- query_mapped@meta.data
  keep  <- which(meta$compartment == "Immune")
  embed <- Embeddings(query_mapped, "ref.umap")[keep, 1:2, drop = FALSE]

  nn <- RANN::nn2(data = as.matrix(atlas_umap), query = embed, k = K_NEIGHBORS)
  lab_mat   <- matrix(atlas_fine[nn$nn.idx], nrow = nrow(nn$nn.idx))
  top_label <- apply(lab_mat, 1, function(v) names(which.max(table(v))))
  purity    <- apply(lab_mat, 1, function(v) max(table(v)) / length(v))

  data.frame(cell = rownames(embed), niche = niche_label,
             status = meta$status[keep],
             celltype_own = as.character(meta$celltype_own[keep]),
             pred_fine = top_label, purity = purity,
             UMAP_1 = embed[, 1], UMAP_2 = embed[, 2],
             stringsAsFactors = FALSE)
}

knn_df <- bind_rows(knn_fine_label(niche_mapped, "Niche"),
                    knn_fine_label(nonniche_mapped, "Nonniche"))
write.csv(knn_df, "TABLE_immune_cells_atlas_fine_label_knn.csv", row.names = FALSE)

bcell_tab <- knn_df %>%
  filter(celltype_own == "Bcell") %>%
  count(niche, status, pred_fine) %>%
  group_by(niche, status) %>%
  mutate(pct = round(n / sum(n) * 100, 1)) %>%
  ungroup() %>%
  arrange(niche, status, desc(n))
write.csv(bcell_tab, "TABLE_Bcell_atlas_fine_label_by_niche_status.csv", row.names = FALSE)

message("\nBcell propias -- etiqueta fina del atlas segun sus ", K_NEIGHBORS, " vecinos mas cercanos:")
print(as.data.frame(bcell_tab))

# =============================================================================
# PASO 3: comprobacion con expresion -- marcadores B vs plasmaticos
# =============================================================================
B_MARKERS      <- c("MS4A1", "CD79A", "CD19", "CD37")
PLASMA_MARKERS <- c("JCHAIN", "MZB1", "SDC1", "XBP1", "PRDM1", "IGKC", "IGHA1", "IGHG1")
PDC_MARKERS    <- c("LILRA4", "IL3RA", "CLEC4C", "TCF4")       # dendriticas plasmacitoides
CDC_MARKERS    <- c("CD1C", "FCER1A", "CLEC10A", "CLEC9A")     # dendriticas convencionales (cDC2 / cDC1)
marker_genes   <- c(B_MARKERS, PLASMA_MARKERS, PDC_MARKERS, CDC_MARKERS)

bcell_cells <- knn_df %>% filter(celltype_own == "Bcell")

expr_long <- bind_rows(lapply(c("Niche", "Nonniche"), function(nm) {
  obj   <- if (nm == "Niche") niche_mapped else nonniche_mapped
  cells <- bcell_cells$cell[bcell_cells$niche == nm]

  counts   <- GetAssayData(obj, assay = "RNA", layer = "counts")
  lib      <- Matrix::colSums(counts[, cells, drop = FALSE])   # profundidad sobre TODOS los genes
  genes_ok <- intersect(marker_genes, rownames(counts))
  mat      <- as.matrix(counts[genes_ok, cells, drop = FALSE])
  norm     <- log1p(t(t(mat) / lib * 1e4))                      # log-normalizacion estandar

  as.data.frame(t(norm)) %>%
    mutate(cell = rownames(.)) %>%
    pivot_longer(-cell, names_to = "gene", values_to = "expr")
})) %>%
  left_join(bcell_cells %>% dplyr::select(cell, niche, pred_fine), by = "cell")

missing_genes <- setdiff(marker_genes, unique(expr_long$gene))
if (length(missing_genes) > 0) message("Marcadores ausentes del panel de genes: ", paste(missing_genes, collapse = ", "))

dot_df <- expr_long %>%
  group_by(pred_fine) %>% mutate(n_cells = n_distinct(cell)) %>% ungroup() %>%
  filter(n_cells >= MIN_CELLS_GROUP) %>%
  group_by(pred_fine, n_cells, gene) %>%
  summarise(mean_expr = mean(expr), pct_expr = mean(expr > 0) * 100, .groups = "drop") %>%
  mutate(gene = factor(gene, levels = marker_genes[marker_genes %in% unique(gene)]),
         group_label = paste0(pred_fine, " (n=", n_cells, ")"),
         marker_type = case_when(gene %in% B_MARKERS      ~ "B",
                                 gene %in% PLASMA_MARKERS ~ "Plasmaticas",
                                 gene %in% PDC_MARKERS    ~ "pDC",
                                 TRUE                     ~ "cDC"),
         marker_type = factor(marker_type, levels = c("B", "Plasmaticas", "pDC", "cDC")))
write.csv(dot_df, "TABLE_Bcell_marker_expression_by_atlas_fine_label.csv", row.names = FALSE)

p_dot <- ggplot(dot_df, aes(x = gene, y = group_label, size = pct_expr, color = mean_expr)) +
  geom_point() +
  facet_grid(. ~ marker_type, scales = "free_x", space = "free_x") +
  scale_color_gradient(low = "grey85", high = "#B2182B", name = "log-norm\nmedia") +
  scale_size(range = c(1, 8), name = "% celulas") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1)) +
  labs(title = "Bcell propias -- marcadores B, plasmaticos y dendriticos, segun etiqueta fina del atlas",
       x = NULL, y = NULL)

save_plot_multi(p_dot, "figures_reference_mapping/DOTPLOT_Bcell_markers_by_atlas_fine_label",
                width = 13, height = 4.5)

# =============================================================================
# PASO 4: UMAP ampliado sobre la region B / Plasma / pDC del atlas
# =============================================================================
ref_df    <- atlas_umap %>% mutate(fine = atlas_fine)
ref_focus <- ref_df %>% filter(fine %in% c("B cells", "Plasma", "pDC"))

xr <- quantile(ref_focus$UMAP_1, c(0.005, 0.995))
yr <- quantile(ref_focus$UMAP_2, c(0.005, 0.995))
pad_x <- diff(xr) * 0.08
pad_y <- diff(yr) * 0.08

focus_colors <- c("B cells" = "#F4B183", "Plasma" = "#8E6BAF", "pDC" = "#7FB77E")

plot_zoom <- function(niche_label) {
  q <- knn_df %>% filter(celltype_own == "Bcell", niche == niche_label)
  ggplot() +
    geom_point(data = ref_df, aes(x = UMAP_1, y = UMAP_2), color = "grey90", size = 0.2, alpha = 0.4) +
    geom_point(data = ref_focus, aes(x = UMAP_1, y = UMAP_2, color = fine), size = 0.35, alpha = 0.6) +
    scale_color_manual(values = focus_colors, name = "Atlas\n(etiqueta fina)") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    geom_point(data = q, aes(x = UMAP_1, y = UMAP_2), shape = 21, fill = "white",
               color = "black", size = 2, stroke = 0.5) +
    coord_cartesian(xlim = c(xr[1] - pad_x, xr[2] + pad_x), ylim = c(yr[1] - pad_y, yr[2] + pad_y)) +
    theme_classic(base_size = 10) +
    labs(title = paste0(niche_label, " -- Bcell propias (n=", nrow(q), ")"), x = "UMAP 1", y = "UMAP 2")
}

p_zoom <- (plot_zoom("Niche") | plot_zoom("Nonniche")) + plot_layout(guides = "collect")
save_plot_multi(p_zoom, "figures_reference_mapping/PROJECTION_Bcell_zoom_B_vs_Plasma",
                width = 12, height = 6)

message("\n============================================================")
message("LISTO:")
message("  TABLE_immune_cells_atlas_fine_label_knn.csv")
message("  TABLE_Bcell_atlas_fine_label_by_niche_status.csv")
message("  TABLE_Bcell_marker_expression_by_atlas_fine_label.csv")
message("  figures_reference_mapping/DOTPLOT_Bcell_markers_by_atlas_fine_label.*")
message("  figures_reference_mapping/PROJECTION_Bcell_zoom_B_vs_Plasma.*")
message("============================================================")
