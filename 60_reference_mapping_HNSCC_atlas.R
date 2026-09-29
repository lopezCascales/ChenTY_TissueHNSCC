# =============================================================================
# PROYECCION DE REFERENCIA -- Niche y Non Niche (tumor+immune) sobre el
# atlas HNSCC de Kroehling et al. 2026 (Commun Med, DOI 10.1038/s43856-026-01401-3)
# =============================================================================
# REFERENCIA: atlas integrado de 230.000+ celulas / 54 pacientes HNSCC HPV-
# negativo, deposito Zenodo DOI 10.5281/zenodo.14579515 (objeto Seurat v4.1.0).
#
# METODO: Seurat reference mapping (FindTransferAnchors + MapQuery), el
# workflow estandar de Seurat para proyectar un dataset propio sobre un
# atlas ya publicado y ver en que (sub)cluster de la referencia caen tus
# celulas -- mismo principio que usa Azimuth, pero aqui construyendo los
# anchors nosotros mismos porque este atlas no viene empaquetado como
# referencia Azimuth con indice Annoy precalculado.
#
# SE HACEN 2 PROYECCIONES POR SEPARADO (tal como pediste):
#   1) Niche     -- tumor + immune, solo celulas con sample=="Niche"
#   2) Non Niche -- tumor + immune, solo celulas con sample=="Nonniche"
#
# IMPORTANTE -- 2 COSAS QUE TIENES QUE CONFIRMAR TU (no puedo verificarlas
# desde aqui sin abrir el .rds del atlas yo misma):
#   A) El NOMBRE de la columna de metadata del atlas que tiene el
#      (sub)cluster/celltype -- el script te imprime colnames(atlas@meta.data)
#      completo ANTES de continuar, para que pongas el nombre correcto en
#      ATLAS_ANNOTATION_COL.
#   B) El metodo de NORMALIZACION que uso el atlas original (LogNormalize
#      estandar vs SCTransform) -- si el atlas se creo con SCTransform,
#      hay que cambiar NORM_METHOD a "SCT" y normalizar la query igual
#      (SCTransform en vez de NormalizeData). Revisa Command(atlas) o
#      Misc(atlas) para confirmarlo -- el script te ayuda a comprobarlo.

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("reference_atlas", showWarnings = FALSE)
dir.create("figures_reference_mapping", showWarnings = FALSE)

# =============================================================================
# PASO 0: apuntar al atlas ya descargado manualmente
# =============================================================================
# Descargado a mano desde https://zenodo.org/records/17880437 (la API de
# Zenodo daba 403/vacio de forma intermitente -- descarga manual via
# navegador, mas fiable). Archivo ya presente en la raiz de CellTyping:
atlas_path <- "202508_HPVnegHNSCCAtlas.rds"
stopifnot("No se encuentra el archivo del atlas -- confirma el nombre/ruta exactos" = file.exists(atlas_path))

# =============================================================================
# PASO 1: cargar el atlas e INSPECCIONAR sus metadatos -- PARA AQUI Y
# CONFIRMA la columna correcta antes de seguir
# =============================================================================
message("\nCargando el atlas (puede tardar varios minutos, es un objeto grande)...")
atlas <- readRDS(atlas_path)

message("\n=== Columnas de metadata disponibles en el atlas ===")
print(colnames(atlas@meta.data))

message("\n=== Reducciones disponibles (deberia haber 'pca' y 'umap') ===")
print(Reductions(atlas))

message("\n=== Normalizacion usada originalmente (revisa si dice SCTransform) ===")
print(Command(atlas))

# >>> AJUSTA ESTO tras revisar el output de arriba <<<
ATLAS_ANNOTATION_COL <- "atlas_classification"   # confirmado: clasificacion armonizada, cubre todo el atlas
NORM_METHOD <- "SCT"   # CORREGIDO: el assay "integrated" del atlas es de clase SCTAssay (integracion via
                        # SCTransform), aunque tambien exista un NormalizeData.RNA aparte para el assay RNA

stopifnot("ATLAS_ANNOTATION_COL no existe en el atlas -- revisa el listado de columnas de arriba y corrige" =
            ATLAS_ANNOTATION_COL %in% colnames(atlas@meta.data))

message("\nDistribucion de '", ATLAS_ANNOTATION_COL, "' en el atlas de referencia:")
print(table(atlas@meta.data[[ATLAS_ANNOTATION_COL]]))

# IMPORTANTE: el historial de comandos muestra "RunPCA.integrated" -- el
# PCA del atlas se calculo sobre el assay "integrated" (de FindIntegrationAnchors/
# IntegrateData), NO necesariamente sobre "RNA". Detectamos el assay real en
# vez de asumirlo, para que FindTransferAnchors proyecte sobre el mismo
# espacio de PCA que genero el atlas.
message("\n=== Assays disponibles en el atlas ===")
print(Assays(atlas))
pca_assay <- atlas[["pca"]]@assay.used
message("La reduccion 'pca' del atlas fue calculada sobre el assay: '", pca_assay, "'")
DefaultAssay(atlas) <- pca_assay

# =============================================================================
# PASO 1b: el UMAP original del atlas no guardo el modelo (return.model=TRUE
# no se uso al calcularlo) -- MapQuery lo necesita para proyectar celulas
# nuevas sobre ese mismo espacio. Se recalcula UNA VEZ (mismos dims que usa
# el mapeo, 1:30) y se cachea en disco para no repetirlo en corridas futuras.
# =============================================================================
UMAP_MODEL_CACHE <- "reference_atlas/atlas_with_umap_model.rds"
dir.create("reference_atlas", showWarnings = FALSE)

if (file.exists(UMAP_MODEL_CACHE)) {
  message("Cargando la version cacheada del atlas (con modelo UMAP ya calculado)...")
  atlas <- readRDS(UMAP_MODEL_CACHE)
} else {
  has_model <- !is.null(atlas[["umap"]]@misc$model)
  if (!has_model) {
    message("El UMAP del atlas no tiene un modelo guardado -- recalculando con return.model=TRUE. ",
            "Esto puede tardar varios minutos (solo se hace una vez, luego queda cacheado).")
    atlas <- RunUMAP(atlas, reduction = "pca", dims = 1:30, return.model = TRUE, reduction.name = "umap")
    saveRDS(atlas, UMAP_MODEL_CACHE)
    message("Guardado en ", UMAP_MODEL_CACHE, " -- las proximas corridas lo cargan directamente, sin recalcular.")
  } else {
    message("El UMAP del atlas ya tenia un modelo guardado -- no hace falta recalcular.")
  }
}

# =============================================================================
# PASO 2: cargar tus datos propios, fusionar tumor+immune, separar Niche/Nonniche
# =============================================================================
tumor  <- readRDS("Tumor_6samples_multiAnnotated.rds")
immune <- readRDS("Immune_6samples_consensusCelltype.rds")

DefaultAssay(tumor)  <- "RNA"
DefaultAssay(immune) <- "RNA"

tumor$compartment  <- "Tumor"
immune$compartment <- "Immune"
tumor$celltype_own  <- tumor$scMalignantFinder_prediction     # "Malignant" / "Normal"
immune$celltype_own <- immune$consensus_celltype

common_genes <- intersect(rownames(tumor), rownames(immune))
merged <- merge(tumor[common_genes, ], immune[common_genes, ], add.cell.ids = c("Tumor", "Immune"))
merged <- JoinLayers(merged)
merged <- SCTransform(merged, verbose = FALSE)   # SCT, para que coincida con el assay "integrated" (SCTAssay) del atlas

message("\nCelulas propias por niche:")
print(table(merged$sample))   # "sample" = Niche/Nonniche

query_niche    <- subset(merged, subset = sample == "Niche")
query_nonniche <- subset(merged, subset = sample == "Nonniche")

message("Niche: ", ncol(query_niche), " celulas (", sum(query_niche$compartment == "Tumor"), " tumor, ",
        sum(query_niche$compartment == "Immune"), " immune)")
message("Non Niche: ", ncol(query_nonniche), " celulas (", sum(query_nonniche$compartment == "Tumor"), " tumor, ",
        sum(query_nonniche$compartment == "Immune"), " immune)")

# =============================================================================
# PASO 3: funcion de mapeo de referencia (FindTransferAnchors + MapQuery)
# =============================================================================
map_to_atlas <- function(query_obj, query_label) {
  message("\n========== Mapeando ", query_label, " sobre el atlas ==========")

  anchors <- FindTransferAnchors(
    reference = atlas, query = query_obj,
    normalization.method = NORM_METHOD,
    reference.assay = "integrated", query.assay = "SCT",
    reference.reduction = "pca",
    dims = 1:30
  )

  query_mapped <- MapQuery(
    anchorset = anchors, query = query_obj, reference = atlas,
    refdata = list(atlas_subcluster = ATLAS_ANNOTATION_COL),
    reference.reduction = "pca", reduction.model = "umap"
  )

  message(query_label, ": distribucion de subclusters predichos del atlas:")
  print(table(query_mapped$predicted.atlas_subcluster))

  query_mapped
}

niche_mapped    <- map_to_atlas(query_niche,    "Niche")
nonniche_mapped <- map_to_atlas(query_nonniche, "Non Niche")

saveRDS(niche_mapped,    "reference_atlas/query_niche_mapped.rds")
saveRDS(nonniche_mapped, "reference_atlas/query_nonniche_mapped.rds")

# =============================================================================
# PASO 4: exportar tablas -- a que subcluster del atlas cae cada celula,
# cruzado con compartment (Tumor/Immune) y, para tumor, malignancy
# =============================================================================
export_mapping_table <- function(query_mapped, label) {
  df <- query_mapped@meta.data %>%
    dplyr::select(compartment, celltype_own, predicted.atlas_subcluster, predicted.atlas_subcluster.score) %>%
    tibble::rownames_to_column("cell_barcode")
  write.csv(df, paste0("TABLE_reference_mapping_", label, "_per_cell.csv"), row.names = FALSE)

  summary_tab <- df %>%
    count(compartment, celltype_own, predicted.atlas_subcluster) %>%
    arrange(compartment, celltype_own, desc(n))
  write.csv(summary_tab, paste0("TABLE_reference_mapping_", label, "_summary.csv"), row.names = FALSE)

  summary_tab
}

niche_summary    <- export_mapping_table(niche_mapped,    "niche")
nonniche_summary <- export_mapping_table(nonniche_mapped, "nonniche")

# =============================================================================
# PASO 5: figura -- UMAP de referencia (fondo gris) + celulas propias
# proyectadas, coloreadas por celltype_own, separadas Tumor/Immune
# =============================================================================
save_plot_multi <- function(p, filename_base, width = 12, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

plot_projection <- function(query_mapped, title_label) {
  p_tumor <- DimPlot(query_mapped, reduction = "ref.umap",
                      cells = colnames(query_mapped)[query_mapped$compartment == "Tumor"],
                      group.by = "celltype_own", pt.size = 0.6) +
    ggtitle(paste0(title_label, " -- Tumor (Malignant/Normal)")) +
    theme(legend.position = "bottom")

  p_immune <- DimPlot(query_mapped, reduction = "ref.umap",
                       cells = colnames(query_mapped)[query_mapped$compartment == "Immune"],
                       group.by = "celltype_own", pt.size = 0.6, label = TRUE, repel = TRUE) +
    ggtitle(paste0(title_label, " -- Immune (consensus_celltype)")) +
    theme(legend.position = "none")

  p_tumor | p_immune
}

p_niche_proj    <- plot_projection(niche_mapped,    "Niche")
p_nonniche_proj <- plot_projection(nonniche_mapped, "Non Niche")

save_plot_multi(p_niche_proj,    "figures_reference_mapping/PROJECTION_niche_on_atlas",    width = 14, height = 6)
save_plot_multi(p_nonniche_proj, "figures_reference_mapping/PROJECTION_nonniche_on_atlas",  width = 14, height = 6)

# --- Figura combinada: solo tumor, coloreada por predicted subcluster,
#     Niche vs Nonniche lado a lado, para ver si caen en distintos subclusters
p_niche_subclusters <- DimPlot(niche_mapped, reduction = "ref.umap",
                                cells = colnames(niche_mapped)[niche_mapped$compartment == "Tumor"],
                                group.by = "predicted.atlas_subcluster", pt.size = 0.6) +
  ggtitle("Niche -- Tumor, subcluster del atlas") + theme(legend.position = "none")

p_nonniche_subclusters <- DimPlot(nonniche_mapped, reduction = "ref.umap",
                                   cells = colnames(nonniche_mapped)[nonniche_mapped$compartment == "Tumor"],
                                   group.by = "predicted.atlas_subcluster", pt.size = 0.6) +
  ggtitle("Non Niche -- Tumor, subcluster del atlas") + theme(legend.position = "right")

p_tumor_subclusters_combined <- p_niche_subclusters | p_nonniche_subclusters
save_plot_multi(p_tumor_subclusters_combined, "figures_reference_mapping/PROJECTION_tumor_subclusters_niche_vs_nonniche",
                 width = 14, height = 6)

message("\n============================================================")
message("LISTO:")
message("  reference_atlas/query_niche_mapped.rds, query_nonniche_mapped.rds")
message("  TABLE_reference_mapping_niche_per_cell.csv / _summary.csv")
message("  TABLE_reference_mapping_nonniche_per_cell.csv / _summary.csv")
message("  figures_reference_mapping/PROJECTION_niche_on_atlas.*")
message("  figures_reference_mapping/PROJECTION_nonniche_on_atlas.*")
message("  figures_reference_mapping/PROJECTION_tumor_subclusters_niche_vs_nonniche.*")
message("============================================================")
