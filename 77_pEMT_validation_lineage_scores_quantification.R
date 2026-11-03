# =============================================================================
# Validacion de la hipotesis p-EMT -- lineage markers, scores, cuantificacion
# =============================================================================
# Responde a los puntos 2, 3 y 4 de "Como resolverlo" (el punto 1, inferCNV/
# CopyKAT, requiere un script aparte -- paquete nuevo, referencia por
# paciente, archivo de posiciones genicas, runtime largo).
#
# PARTE A -- marcadores de linaje en celulas Malignant, por region del atlas:
#   Epitelial: KRT5, KRT14, KRT17, SFN, TP63
#   p-EMT (Puram et al. 2017): VIM, LAMC2, PDPN, TGFBI
#   Fibroblasto: COL1A1, DCN, LUM, PDGFRA
#   Inmune: PTPRC, CD3E, LYZ
#   Si las Malignant que proyectan sobre Fibroblasts mantienen queratinas Y
#   tienen p-EMT alto, la hipotesis se sostiene. Si pierden queratinas y
#   suben COL1A1/DCN/LUM sin p-EMT, son fibroblastos mal etiquetados.
#
# PARTE B -- malignancy_probability (scMalignantFinder) por region del atlas:
#   si las "mal colocadas" tienen probabilidad cerca del umbral (0.5), son
#   calls poco confiables, no biologia solida.
#
# PARTE C -- score de confianza del mapeo (predicted.atlas_subcluster.score,
#   y mapping.score si el objeto lo tiene) por region del atlas: si las "mal
#   colocadas" tienen score bajo, la proyeccion es forzada (MapQuery coloca
#   la celula en algun sitio aunque no se parezca a nada del atlas).
#
# PARTE D -- tabla de cuantificacion region x malignant/normal x grupo, A
#   NIVEL DE CELULA y A NIVEL DE PACIENTE (barplots de ambas). El nivel de
#   paciente es el que hay que reportar para evitar pseudorreplicacion.
#   AVISO: el identificador de paciente real sigue sin confirmar en este
#   proyecto (orig.ident tiene 17 niveles, se esperan 6 pacientes; "batch"
#   fue la alternativa sugerida, nunca verificada) -- PATIENT_COL abajo,
#   cambialo si corresponde.
#
# Requiere: TABLE_marker_expression_tumor_atlas_region_knn.csv (script 72),
# query_niche_mapped.rds / query_nonniche_mapped.rds (script 60).

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

count <- dplyr::count; select <- dplyr::select; filter <- dplyr::filter
mutate <- dplyr::mutate; summarise <- dplyr::summarise; arrange <- dplyr::arrange

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

# >>> AJUSTA ESTO: columna de paciente real -- sin confirmar en este proyecto <<<
PATIENT_COL <- "orig.ident"   # alternativa a probar: "batch"

dir.create("figures_marker_expression", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 10, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
        dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: cargar objetos, region del atlas (script 72) restringida a Malignant
# =============================================================================
niche_mapped    <- readRDS("reference_atlas/query_niche_mapped.rds")
nonniche_mapped <- readRDS("reference_atlas/query_nonniche_mapped.rds")

region_knn <- read.csv("TABLE_marker_expression_tumor_atlas_region_knn.csv", stringsAsFactors = FALSE)

REGIONS_TO_SHOW <- c("Epithelial", "Fibroblasts", "T cells", "Mono/Macro/cDC/pDC")

get_cell_meta <- function(obj, niche_label) {
  meta <- obj@meta.data
  cells <- rownames(meta)[meta$compartment == "Tumor"]
  data.frame(cell = cells, niche = niche_label,
            status = meta[cells, "status"],
            malignancy = meta[cells, "celltype_own"],
            malignancy_probability = if ("malignancy_probability" %in% colnames(meta)) meta[cells, "malignancy_probability"] else NA_real_,
            mapping_score = if ("predicted.atlas_subcluster.score" %in% colnames(meta)) meta[cells, "predicted.atlas_subcluster.score"] else NA_real_,
            patient = if (PATIENT_COL %in% colnames(meta)) meta[cells, PATIENT_COL] else NA_character_,
            stringsAsFactors = FALSE)
}

cell_meta <- bind_rows(get_cell_meta(niche_mapped, "Niche"), get_cell_meta(nonniche_mapped, "Nonniche")) %>%
  left_join(region_knn %>% select(cell, atlas_region, purity), by = "cell") %>%
  mutate(niche_status = paste0(niche, " - ", status))

message("Columnas de score disponibles en los objetos:")
message("  malignancy_probability: ", ifelse(all(is.na(cell_meta$malignancy_probability)), "NO encontrada", "OK"))
message("  predicted.atlas_subcluster.score: ", ifelse(all(is.na(cell_meta$mapping_score)), "NO encontrada", "OK"))
message("  columna de paciente ('", PATIENT_COL, "'): ", ifelse(all(is.na(cell_meta$patient)), "NO encontrada", "OK"))

mal_meta <- cell_meta %>% filter(malignancy == "Malignant", atlas_region %in% REGIONS_TO_SHOW)
message("\nCelulas Malignant en las ", length(REGIONS_TO_SHOW), " regiones mostradas:")
print(table(mal_meta$atlas_region))

write.csv(cell_meta, "TABLE_pEMT_cell_metadata_full.csv", row.names = FALSE)

# =============================================================================
# PARTE A -- marcadores de linaje en Malignant, por region del atlas
# =============================================================================
EPI_MARKERS    <- c("KRT5", "KRT14", "KRT17", "SFN", "TP63")
PEMT_MARKERS   <- c("VIM", "LAMC2", "PDPN", "TGFBI")
FIBRO_MARKERS  <- c("COL1A1", "DCN", "LUM", "PDGFRA")
IMMUNE_MARKERS <- c("PTPRC", "CD3E", "LYZ")
LINEAGE_GENES  <- c(EPI_MARKERS, PEMT_MARKERS, FIBRO_MARKERS, IMMUNE_MARKERS)

get_lineage_expr <- function(obj, niche_label) {
  meta  <- obj@meta.data
  cells <- rownames(meta)[meta$compartment == "Tumor" & meta$celltype_own == "Malignant"]
  cells <- intersect(cells, mal_meta$cell)   # solo las que tienen region asignada entre las 4 mostradas
  if (length(cells) == 0) return(NULL)
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
  lib    <- Matrix::colSums(counts[, cells, drop = FALSE])
  genes_ok <- intersect(LINEAGE_GENES, rownames(counts))
  mat  <- as.matrix(counts[genes_ok, cells, drop = FALSE])
  norm <- log1p(t(t(mat) / lib * 1e4))
  out <- as.data.frame(t(norm)); out$cell <- rownames(out)
  pivot_longer(out, -cell, names_to = "gene", values_to = "expr")
}

lineage_expr <- bind_rows(get_lineage_expr(niche_mapped, "Niche"), get_lineage_expr(nonniche_mapped, "Nonniche")) %>%
  left_join(mal_meta %>% select(cell, atlas_region), by = "cell")

missing_lineage <- setdiff(LINEAGE_GENES, unique(lineage_expr$gene))
if (length(missing_lineage) > 0) message("\nGenes de linaje ausentes del panel: ", paste(missing_lineage, collapse = ", "))

gene_family <- c(setNames(rep("Epithelial", length(EPI_MARKERS)), EPI_MARKERS),
                 setNames(rep("p-EMT", length(PEMT_MARKERS)), PEMT_MARKERS),
                 setNames(rep("Fibroblast", length(FIBRO_MARKERS)), FIBRO_MARKERS),
                 setNames(rep("Immune", length(IMMUNE_MARKERS)), IMMUNE_MARKERS))

dot_lineage <- lineage_expr %>%
  group_by(atlas_region, gene) %>%
  summarise(mean_expr = mean(expr), pct_expr = mean(expr > 0) * 100, n_cells = n_distinct(cell), .groups = "drop") %>%
  mutate(family = factor(gene_family[gene], levels = c("Epithelial", "p-EMT", "Fibroblast", "Immune")),
        gene = factor(gene, levels = LINEAGE_GENES[LINEAGE_GENES %in% unique(gene)]))
write.csv(dot_lineage, "TABLE_pEMT_lineage_markers_by_region.csv", row.names = FALSE)

p_lineage <- ggplot(dot_lineage, aes(x = atlas_region, y = gene, size = pct_expr, color = mean_expr)) +
  geom_point() +
  facet_grid(family ~ ., scales = "free_y", space = "free_y") +
  scale_x_discrete(limits = REGIONS_TO_SHOW) +
  scale_color_gradient(low = "grey88", high = "#B2182B", name = "Mean log-norm\nexpression") +
  scale_size(range = c(0.5, 10), limits = c(0, 100), name = "% cells\nexpressing") +
  theme_bw(base_size = 12) + theme(axis.text.x = element_text(angle = 30, hjust = 1),
                                   strip.text.y = element_text(angle = 0)) +
  labs(title = "Malignant cells -- lineage markers by atlas-region overlap",
      subtitle = "Epithelial markers persisting + p-EMT high in Fibroblasts region would support p-EMT; loss of keratins would not",
      x = NULL, y = NULL)
save_plot_multi(p_lineage, "figures_marker_expression/DOTPLOT_pEMT_lineage_markers_by_region", width = 9, height = 7)

# =============================================================================
# PARTE B -- malignancy_probability (scMalignantFinder) por region del atlas
# =============================================================================
if (!all(is.na(mal_meta$malignancy_probability))) {
  p_prob <- ggplot(mal_meta, aes(x = atlas_region, y = malignancy_probability, fill = atlas_region)) +
    geom_violin(alpha = 0.6, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.9, linewidth = 0.3, fatten = 2.5) +
    geom_jitter(width = 0.08, size = 0.5, alpha = 0.4, color = "black") +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40") +
    scale_x_discrete(limits = REGIONS_TO_SHOW) +
    theme_bw(base_size = 13) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
    labs(title = "scMalignantFinder probability, Malignant cells, by atlas region",
        subtitle = "Dashed line = classification threshold (0.5); low probability near the threshold suggests unreliable calls",
        x = NULL, y = "malignancy_probability")
  save_plot_multi(p_prob, "figures_marker_expression/VIOLIN_pEMT_malignancy_probability_by_region", width = 8, height = 6)

  prob_summary <- mal_meta %>% group_by(atlas_region) %>%
    summarise(median_prob = median(malignancy_probability, na.rm = TRUE),
             pct_below_0.7 = mean(malignancy_probability < 0.7, na.rm = TRUE) * 100, n = n())
  write.csv(prob_summary, "TABLE_pEMT_malignancy_probability_by_region.csv", row.names = FALSE)
  message("\n=== malignancy_probability por region (mediana, % por debajo de 0.7) ===")
  print(as.data.frame(prob_summary))
} else {
  message("\n(malignancy_probability no encontrada en los objetos -- PARTE B omitida. ",
          "Si esta columna tiene otro nombre en tu objeto, ajusta get_cell_meta() arriba.)")
}

# =============================================================================
# PARTE C -- score de confianza del mapeo, por region del atlas
# =============================================================================
if (!all(is.na(mal_meta$mapping_score))) {
  p_map <- ggplot(mal_meta, aes(x = atlas_region, y = mapping_score, fill = atlas_region)) +
    geom_violin(alpha = 0.6, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", alpha = 0.9, linewidth = 0.3, fatten = 2.5) +
    geom_jitter(width = 0.08, size = 0.5, alpha = 0.4, color = "black") +
    scale_x_discrete(limits = REGIONS_TO_SHOW) +
    theme_bw(base_size = 13) + theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none") +
    labs(title = "Reference-mapping confidence (predicted.atlas_subcluster.score), by atlas region",
        subtitle = "Low score in Fibroblasts/T cells/Mono-Macro would mean a forced projection, not biology",
        x = NULL, y = "predicted.atlas_subcluster.score")
  save_plot_multi(p_map, "figures_marker_expression/VIOLIN_pEMT_mapping_score_by_region", width = 8, height = 6)

  map_summary <- mal_meta %>% group_by(atlas_region) %>%
    summarise(median_score = median(mapping_score, na.rm = TRUE), n = n())
  write.csv(map_summary, "TABLE_pEMT_mapping_score_by_region.csv", row.names = FALSE)
  message("\n=== Score de mapeo por region (mediana) ===")
  print(as.data.frame(map_summary))
} else {
  message("\n(predicted.atlas_subcluster.score no encontrada -- PARTE C omitida. ",
          "Revisa colnames(niche_mapped@meta.data) para el nombre exacto de la columna de score en tu objeto.)")
}

# =============================================================================
# PARTE D -- cuantificacion: region x malignant/normal x grupo, celula Y paciente
# =============================================================================
# nivel de CELULA (lo que ya teniamos) --------------------------------------
cell_level <- cell_meta %>%
  filter(atlas_region %in% REGIONS_TO_SHOW) %>%
  count(niche_status, malignancy, atlas_region) %>%
  group_by(niche_status, malignancy) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
write.csv(cell_level, "TABLE_pEMT_quantification_by_cell.csv", row.names = FALSE)

p_cell <- ggplot(cell_level, aes(x = malignancy, y = pct, fill = atlas_region)) +
  geom_col(position = "stack", width = 0.7) +
  facet_wrap(~ niche_status, nrow = 1) +
  scale_fill_brewer(palette = "Set2", limits = REGIONS_TO_SHOW, name = "Atlas region") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Atlas-region composition by malignancy -- CELL level (pseudoreplicated)",
      x = NULL, y = "% of cells")
save_plot_multi(p_cell, "figures_marker_expression/BARPLOT_pEMT_quantification_by_cell", width = 12, height = 6)

# nivel de PACIENTE (el que hay que reportar) --------------------------------
if (!all(is.na(cell_meta$patient))) {
  patient_level <- cell_meta %>%
    filter(atlas_region %in% REGIONS_TO_SHOW) %>%
    count(patient, niche_status, malignancy, atlas_region) %>%
    group_by(patient, niche_status, malignancy) %>%
    mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
  write.csv(patient_level, "TABLE_pEMT_quantification_by_patient.csv", row.names = FALSE)

  n_patients <- n_distinct(cell_meta$patient)
  message("\nNiveles de '", PATIENT_COL, "' encontrados: ", n_patients,
          ifelse(n_patients != 6, paste0(" -- OJO: se esperaban 6 pacientes, revisa si '",
                                         PATIENT_COL, "' es el identificador correcto (alternativa: 'batch')."), " (coincide con 6 pacientes esperados)"))

  patient_mean <- patient_level %>%
    group_by(niche_status, malignancy, atlas_region) %>%
    summarise(mean_pct = mean(pct), sem_pct = sd(pct) / sqrt(n()), n_patients = n_distinct(patient), .groups = "drop")
  write.csv(patient_mean, "TABLE_pEMT_quantification_by_patient_mean.csv", row.names = FALSE)

  p_patient <- ggplot(patient_level, aes(x = atlas_region, y = pct, color = malignancy)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.6), size = 1.5, alpha = 0.6) +
    stat_summary(fun = mean, geom = "crossbar", position = position_dodge(0.6), width = 0.4, linewidth = 0.4) +
    facet_wrap(~ niche_status, nrow = 1) +
    scale_x_discrete(limits = REGIONS_TO_SHOW) +
    scale_color_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#00CFCF")) +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(title = "Atlas-region composition by malignancy -- PATIENT level",
        subtitle = paste0("One point per patient (n=", n_patients, "); bar = mean across patients"),
        x = NULL, y = "% of that patient's cells")
  save_plot_multi(p_patient, "figures_marker_expression/BARPLOT_pEMT_quantification_by_patient", width = 12, height = 6)
} else {
  message("\n(Columna de paciente '", PATIENT_COL, "' no encontrada -- PARTE D a nivel de paciente omitida. ",
          "Revisa colnames(niche_mapped@meta.data) y ajusta PATIENT_COL al principio del script.)")
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_pEMT_cell_metadata_full.csv")
message("  TABLE_pEMT_lineage_markers_by_region.csv")
message("  TABLE_pEMT_malignancy_probability_by_region.csv  (si disponible)")
message("  TABLE_pEMT_mapping_score_by_region.csv  (si disponible)")
message("  TABLE_pEMT_quantification_by_cell.csv")
message("  TABLE_pEMT_quantification_by_patient.csv / _mean.csv  (si disponible)")
message("  figures_marker_expression/DOTPLOT_pEMT_lineage_markers_by_region.*")
message("  figures_marker_expression/VIOLIN_pEMT_malignancy_probability_by_region.*")
message("  figures_marker_expression/VIOLIN_pEMT_mapping_score_by_region.*")
message("  figures_marker_expression/BARPLOT_pEMT_quantification_by_cell.*")
message("  figures_marker_expression/BARPLOT_pEMT_quantification_by_patient.*")
message("============================================================")
