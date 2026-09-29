# =============================================================================
# CELL-CELL INTERACTION -- TUMOR x IMMUNE (CellChat), metastasis vs nonmetastasis
# =============================================================================
# Instalacion (una sola vez):
#   BiocManager::install("CellChat")
#   # o: remotes::install_github("sqjin/CellChat")

library(Seurat)
library(CellChat)
library(patchwork)
library(dplyr)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

tumor  <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")

# Si ya corriste 02_run_scMalignantFinder.py, trae de vuelta la prediccion
# malignant/normal para usarla como celltype del compartimento tumor:
# mal <- read.csv("scMalignantFinder_results.csv", row.names = 1)
# tumor <- AddMetaData(tumor, mal)

DefaultAssay(tumor)  <- "RNA"
DefaultAssay(immune) <- "RNA"

# --- Etiqueta de compartimento + celltype para CellChat --------------------
tumor$compartment  <- "Tumor"
immune$compartment <- "Immune"

tumor$cellchat_label <- tumor$singleRlabels_main   # <-- "CelltypeBEDB" no existe como columna
# Alternativa si ya tienes scMalignantFinder:
# tumor$cellchat_label <- ifelse(tumor$scMalignantFinder_prediction == "Malignant",
#                                 "Malignant tumor", "Non-malignant tumor")

immune$cellchat_label <- immune$celltype_new_15types  # <-- ajusta si difiere

# --- Fusionar ambos objetos sobre el panel de genes comun -------------------
common_genes <- intersect(rownames(tumor), rownames(immune))
message("Genes comunes tumor/immune: ", length(common_genes))

merged <- merge(tumor[common_genes, ], immune[common_genes, ],
                 add.cell.ids = c("Tumor", "Immune"))
merged <- NormalizeData(merged)
merged <- JoinLayers(merged)   # Seurat v5: une las capas separadas (data.1/data.2)
                                # en una sola "data", necesaria para GetAssayData()

print(table(merged$status, merged$compartment))

# =============================================================================
# 1. Correr CellChat por separado para cada grupo (metastasis / nonmetastasis)
# =============================================================================

run_cellchat <- function(seurat_subset, group_label, min_cells_per_type = 10) {
  # IMPORTANTE: hay que filtrar los celltypes con muy pocas celulas ANTES de
  # crear el objeto CellChat, no despues. CellChat calcula expresion
  # promedio por grupo (triMean) durante computeCommunProb(); si un grupo
  # tiene casi ninguna celula en este subset concreto (p.ej. Astrocytes,
  # Myocytes, Chondrocytes -- los mismos celltipos raros que ya vimos con
  # n=1-4 celulas en el objeto completo), ese calculo falla internamente y
  # deja el objeto en un estado inconsistente (de ahi el error de niveles
  # de factor, que droplevels() por si solo no arregla una vez que ya paso).
  labels_raw <- as.character(seurat_subset$cellchat_label)
  label_counts <- table(labels_raw)
  labels_keep <- names(label_counts)[label_counts >= min_cells_per_type]

  n_dropped <- length(unique(labels_raw)) - length(labels_keep)
  if (n_dropped > 0) {
    message("  [", group_label, "] Excluyendo ", n_dropped, " celltype(s) con menos de ",
            min_cells_per_type, " celulas: ",
            paste(setdiff(unique(labels_raw), labels_keep), collapse = ", "))
  }

  cells_keep <- colnames(seurat_subset)[labels_raw %in% labels_keep]
  seurat_subset <- subset(seurat_subset, cells = cells_keep)

  data.input <- GetAssayData(seurat_subset, layer = "data")
  meta <- data.frame(labels = droplevels(factor(as.character(seurat_subset$cellchat_label))),
                      row.names = colnames(seurat_subset))

  cc <- createCellChat(object = data.input, meta = meta, group.by = "labels")
  cc@idents      <- droplevels(cc@idents)
  cc@meta$labels <- droplevels(cc@meta$labels)
  cc@DB <- CellChatDB.human   # cambia a CellChatDB.mouse si tus datos son de raton

  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc)
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)

  message(group_label, ": ", nrow(cc@net$count), " celltypes, ",
          sum(cc@net$count), " interacciones totales")
  cc
}

cc_metastasis <- run_cellchat(
  subset(merged, subset = status == "metastasis"), "Metastasis")
cc_nonmetastasis <- run_cellchat(
  subset(merged, subset = status == "nonmetastasis"), "Non-metastasis")

saveRDS(cc_metastasis,    "cellchat_metastasis.rds")
saveRDS(cc_nonmetastasis, "cellchat_nonmetastasis.rds")

# =============================================================================
# 2. Comparacion metastasis vs nonmetastasis
# =============================================================================

object.list <- list(nonmetastasis = cc_nonmetastasis, metastasis = cc_metastasis)
cc_merged <- mergeCellChat(object.list, add.names = names(object.list))

dir.create("figures_cellchat", showWarnings = FALSE)

save_pdf_svg_tiff <- function(plot_fun, filename_base, width = 8, height = 7, dpi = 300) {
  pdf(paste0(filename_base, ".pdf"), width = width, height = height, useDingbats = FALSE); plot_fun(); dev.off()
  svglite(paste0(filename_base, ".svg"), width = width, height = height); plot_fun(); dev.off()
  tiff(paste0(filename_base, ".tiff"), width = width, height = height, units = "in",
       res = dpi, compression = "lzw"); plot_fun(); dev.off()
}

# --- 2a) N total de interacciones y fuerza total, por grupo ----------------
save_pdf_svg_tiff(function() {
  p1 <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2))
  p2 <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2),
                             measure = "weight")
  print(p1 + p2)
}, "figures_cellchat/BARPLOT_total_interactions", width = 8, height = 5)

# --- 2b) Red diferencial de interacciones (metastasis - nonmetastasis) -----
save_pdf_svg_tiff(function() netVisual_diffInteraction(cc_merged, weight.scale = TRUE),
                   "figures_cellchat/NETWORK_diff_interactions", width = 8, height = 8)
save_pdf_svg_tiff(function() netVisual_diffInteraction(cc_merged, weight.scale = TRUE,
                                                         measure = "weight"),
                   "figures_cellchat/NETWORK_diff_strength", width = 8, height = 8)

# --- 2c) Rutas de senalizacion con mayor diferencia entre grupos -----------
save_pdf_svg_tiff(function() {
  p_rank <- rankNet(cc_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE)
  print(p_rank)
}, "figures_cellchat/BARPLOT_pathway_ranking", width = 8, height = 10)

# --- 2d) Bubble plot: interacciones Tumor -> Immune, por grupo -------------
tumor_labels  <- unique(tumor$cellchat_label)
immune_labels <- unique(immune$cellchat_label)

for (grp in names(object.list)) {
  cc <- object.list[[grp]]
  save_pdf_svg_tiff(function() {
    p_bubble <- netVisual_bubble(cc, sources.use = tumor_labels,
                                  targets.use = immune_labels,
                                  remove.isolate = TRUE)
    print(p_bubble)
  }, sprintf("figures_cellchat/BUBBLE_tumor_to_immune_%s", grp),
     width = 10, height = 12)
}

message("\nFiguras CellChat guardadas en ./figures_cellchat/ (.pdf + .svg + .tiff):")
message("  BARPLOT_total_interactions")
message("  NETWORK_diff_interactions, NETWORK_diff_strength")
message("  BARPLOT_pathway_ranking")
message("  BUBBLE_tumor_to_immune_metastasis / _nonmetastasis")
message("\nObjetos guardados: cellchat_metastasis.rds, cellchat_nonmetastasis.rds")

# NOTA: computeCommunProb() es el paso mas lento (puede tardar varios
# minutos por grupo dependiendo del numero de celulas). Si tienes pocas
# celulas de algun celltype (<10), CellChat las descarta automaticamente
# en filterCommunication() -- revisa el mensaje en consola para ver
# cuantas quedaron por grupo.
