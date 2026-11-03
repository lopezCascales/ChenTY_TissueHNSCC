# =============================================================================
# ORTHOGONAL VALIDATION -- inferCNV -- CNV burden by atlas_region (p-EMT?)
# =============================================================================
# Point 1 from the external review (which we had left pending in
# script 77): if the "Malignant" cells that map to Fibroblasts/
# T cells/Mono-Macro-cDC-pDC in the Kroehling atlas harbor actual CNVs
# (with a burden similar to those that map to Epithelial cells), this serves as
# evidence that they are genuine tumor cells in a p-EMT state. If their CNV
# burden is low (similar to that of normal/reference cells), it suggests
# contamination or misclassification during reference mapping—regardless of
# what the `malignancy_probability` or `mapping_score` metrics indicate
# (as both are "circular" with respect to this question—they are based on
# gene expression, not on CNVs).
#
# Do not use the mapped objects (query_niche_mapped.rds / query_nonniche_mapped.rds)
# as input for the counts—they are no longer in memory (see discussion).
# Use the original objects (Tumor_afterCC / Immune_modulescores) directly,
# and cross-reference the result with the `atlas_region` table—which was already saved to disk
# by script 72 (TABLE_marker_expression_tumor_atlas_region_knn.csv)—as this does not
# depend on the mapped objects still being in memory.
#
# IMPORTANT -- RUNTIME: inferCNV::run() can take anywhere from
# ~30 minutes to several hours, depending on the number of cells and whether
# you use the HMM (RUN_HMM; slower, for subclone calling). By default, it runs
# ONLY on the 'niche-metastasis' group (where the pattern is strongest) --
# modify GROUP_FILTER below to run it on the other 3 groups or on all of them.
#
# Installation (one-time):
#   install.packages("BiocManager")
#   BiocManager::install("infercnv")
#   BiocManager::install("biomaRt")   # for the gene position file

library(Seurat)
library(infercnv)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(svglite)

# --- Defensa frente a enmascaramiento de verbos dplyr (Bioconductor/Matrix) ---
count     <- dplyr::count
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange

setwd(".")   # AJUSTA a tu ruta real

# =============================================================================
# EDITABLE CONFIGURATION
# =============================================================================
# Group(s) on which to run inferCNV. We begin with only "niche-metastasis"
# (the strongest pattern in script 77); add "Niche - nonmetastasis",
# "Nonniche - metastasis", and "Nonniche - nonmetastasis" to expand the scope.

GROUP_FILTER <- c("Niche - metastasis")

RUN_HMM  <- FALSE   # TRUE = tambien llama subclones (mucho mas lento)
NCORES   <- 4       # ajusta a los cores disponibles en el servidor
CUTOFF   <- 0.1      # estandar para datos 10x (ver documentacion infercnv)

# Celltypes del objeto immune que se usan como REFERENCIA "normal" para
# inferCNV (deben ser tipos claramente no malignos y con n razonable).
# Niveles reales confirmados en celltype_new_15types (ver conversacion):
# Monocyte14, Monocyte16, Bcell, NKcell, y subtipos T (esquema Masopust/
# SingleR): Th17, Th1, Th2, nsCD4, Th1_17, Tfh, nCD4, mTreg, nCD8, nTreg,
# nsCD8. Se incluyen todos (menos NA) -- todos son inmunes, claramente no
# malignos, y mas celulas de referencia = baseline mas estable.
REFERENCE_CELLTYPES <- c("Monocyte14", "Monocyte16", "Bcell", "NKcell",
                          "Th17", "Th1", "Th2", "nsCD4", "Th1_17", "Tfh",
                          "nCD4", "mTreg", "nCD8", "nTreg", "nsCD8")

OUT_DIR <- "infercnv_output"
dir.create(OUT_DIR, showWarnings = FALSE)
dir.create("figures_infercnv", showWarnings = FALSE)

save_plot_multi <- function(plot_obj, filename_base, width = 7, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), plot = plot_obj, width = width, height = height,
         device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), plot = plot_obj, width = width, height = height,
         device = svglite::svglite)
  ggsave(paste0(filename_base, ".tiff"), plot = plot_obj, width = width, height = height,
         dpi = dpi, compression = "lzw")
}

# =============================================================================
# PASO 1 -- CARGA DE OBJETOS Y TABLA DE ATLAS_REGION (del script 72)
# =============================================================================
tumor  <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")

DefaultAssay(tumor)  <- "RNA"
DefaultAssay(immune) <- "RNA"

message("Columnas de metadata en tumor:")
print(colnames(tumor@meta.data))
message("\nColumnas de metadata en immune:")
print(colnames(immune@meta.data))

# AJUSTA estos nombres de columna si difieren de lo visto en scripts previos
NICHE_COL_TUMOR  <- "sample"    # revisa: deberia contener "Niche"/"Nonniche"
STATUS_COL_TUMOR <- "status"    # "metastasis"/"nonmetastasis"
CELLTYPE_COL_IMMUNE <- "celltype_new_15types"

message("\nNiveles de ", NICHE_COL_TUMOR, " en tumor: ",
        paste(unique(as.character(tumor@meta.data[[NICHE_COL_TUMOR]])), collapse = ", "))
message("Niveles de ", STATUS_COL_TUMOR, " en tumor: ",
        paste(unique(as.character(tumor@meta.data[[STATUS_COL_TUMOR]])), collapse = ", "))
message("Niveles de ", CELLTYPE_COL_IMMUNE, " en immune: ",
        paste(unique(as.character(immune@meta.data[[CELLTYPE_COL_IMMUNE]])), collapse = ", "))

atlas_region_table <- read.csv("TABLE_marker_expression_tumor_atlas_region_knn.csv",
                                row.names = 1, stringsAsFactors = FALSE)
message("\nFilas en TABLE_marker_expression_tumor_atlas_region_knn.csv: ", nrow(atlas_region_table))
print(head(atlas_region_table))
# La tabla tiene columnas niche / atlas_region / purity y los barcodes como
# nombres de fila (no trae malignancy: eso se toma del objeto tumor, mas abajo).

# =============================================================================
# PASO 2 -- SUBSET DE CELULAS OBSERVACION (tumor, grupo(s) elegido(s))
# =============================================================================
tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data[[NICHE_COL_TUMOR]]), " - ",
                                       as.character(tumor@meta.data[[STATUS_COL_TUMOR]]))

cells_obs <- colnames(tumor)[tumor@meta.data$niche_group %in% GROUP_FILTER]
message("\nCelulas tumor en el/los grupo(s) ", paste(GROUP_FILTER, collapse = ", "),
        ": ", length(cells_obs))
tumor_sub <- subset(tumor, cells = cells_obs)

# =============================================================================
# PASO 3 -- SUBSET DE CELULAS REFERENCIA (immune, celltypes "normales")
# =============================================================================
labels_immune <- as.character(immune@meta.data[[CELLTYPE_COL_IMMUNE]])
ref_present <- intersect(REFERENCE_CELLTYPES, unique(labels_immune))
if (length(ref_present) == 0) {
  stop("Ninguno de REFERENCE_CELLTYPES coincide con los niveles de ", CELLTYPE_COL_IMMUNE,
       " -- revisa los nombres exactos arriba y ajusta REFERENCE_CELLTYPES.")
}
if (length(ref_present) < length(REFERENCE_CELLTYPES)) {
  message("AVISO -- no encontrados en immune: ",
          paste(setdiff(REFERENCE_CELLTYPES, ref_present), collapse = ", "))
}
cells_ref <- colnames(immune)[labels_immune %in% ref_present]
message("Celulas de referencia (normal): ", length(cells_ref),
        " -- tipos usados: ", paste(ref_present, collapse = ", "))
immune_sub <- subset(immune, cells = cells_ref)

# =============================================================================
# PASO 4 -- MATRIZ DE COUNTS COMBINADA (observacion + referencia)
# =============================================================================
common_genes <- intersect(rownames(tumor_sub), rownames(immune_sub))
message("Genes comunes tumor/immune: ", length(common_genes))

counts_obs <- GetAssayData(tumor_sub[common_genes, ],  layer = "counts")
counts_ref <- GetAssayData(immune_sub[common_genes, ], layer = "counts")
counts_all <- cbind(counts_obs, counts_ref)
message("Matriz combinada: ", nrow(counts_all), " genes x ", ncol(counts_all), " celulas")

# --- Fichero de anotacion (cell -> grupo) ------------------------------------
annot_df <- data.frame(
  cell  = c(colnames(counts_obs), colnames(counts_ref)),
  group = c(rep("tumor_obs", ncol(counts_obs)),
            as.character(immune_sub@meta.data[[CELLTYPE_COL_IMMUNE]][match(colnames(counts_ref), colnames(immune_sub))]))
)
annot_file <- file.path(OUT_DIR, "annotations_file.txt")
write.table(annot_df, annot_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# =============================================================================
# PASO 5 -- FICHERO DE POSICIONES GENICAS (gene_order_file), via biomaRt
# =============================================================================
gene_order_file <- file.path(OUT_DIR, "gene_order_file.txt")

# Opcion preferida: fichero oficial de posiciones hg38 (GENCODE v27) del Broad,
# el mismo que usan los tutoriales de inferCNV (simbolos HGNC, 4 columnas, sin
# cabecera). Si ya lo bajaste a mano, guardalo como infercnv_output/gene_order_file.txt
# y este paso se salta. biomaRt queda solo como plan B.
if (!file.exists(gene_order_file)) {
  message("\nDescargando hg38_gencode_v27.txt del Broad...")
  try(download.file("https://data.broadinstitute.org/Trinity/CTAT/cnv/hg38_gencode_v27.txt",
                    gene_order_file, mode = "wb", quiet = TRUE), silent = TRUE)
  if (file.exists(gene_order_file) && file.info(gene_order_file)$size < 1000) {
    file.remove(gene_order_file)   # descarga fallida/vacia
  }
}

if (!file.exists(gene_order_file)) {
  message("\nGenerando gene_order_file con biomaRt (requiere conexion a internet)...")
  ok <- tryCatch({
    library(biomaRt)
    mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
    genes_needed <- rownames(counts_all)
    pos <- getBM(attributes = c("hgnc_symbol", "chromosome_name", "start_position", "end_position"),
                 filters = "hgnc_symbol", values = genes_needed, mart = mart)
    pos <- pos %>%
      filter(chromosome_name %in% c(as.character(1:22), "X", "Y")) %>%
      mutate(chromosome_name = paste0("chr", chromosome_name)) %>%
      distinct(hgnc_symbol, .keep_all = TRUE) %>%
      arrange(chromosome_name, start_position)
    write.table(pos[, c("hgnc_symbol", "chromosome_name", "start_position", "end_position")],
                gene_order_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    message("gene_order_file.txt generado: ", nrow(pos), " genes con posicion.")
    TRUE
  }, error = function(e) {
    message("ERROR generando gene_order_file via biomaRt: ", conditionMessage(e))
    FALSE
  })
  if (!ok) {
    stop("No se pudo generar gene_order_file automaticamente.\n",
         "Descarga manualmente un fichero de ejemplo gencode de inferCNV, p.ej.:\n",
         "  https://data.broadinstitute.org/Trinity/CTAT/cnv/\n",
         "  (gencode_v19_gene_pos.txt para hg19, o el equivalente hg38)\n",
         "y guardalo como: ", gene_order_file)
  }
} else {
  message("gene_order_file ya existe, reutilizando: ", gene_order_file)
}

# Filtra counts a solo los genes con posicion conocida (inferCNV lo exige)
genes_with_pos <- read.table(gene_order_file, sep = "\t", stringsAsFactors = FALSE)$V1
counts_all <- counts_all[rownames(counts_all) %in% genes_with_pos, ]
message("Genes usados tras filtrar por gene_order_file: ", nrow(counts_all))

# =============================================================================
# PASO 6 -- CREAR Y CORRER inferCNV
# =============================================================================
infercnv_rds <- file.path(OUT_DIR, "infercnv_obj_final.rds")

if (file.exists(infercnv_rds)) {
  # Reanudable: si ya corrio (y guardo el objeto), no se repite la parte lenta.
  # Borra infercnv_obj_final.rds si quieres forzar una nueva corrida.
  message("\nEncontrado ", infercnv_rds, " -- se reutiliza, NO se vuelve a correr infercnv::run()")
  infercnv_obj <- readRDS(infercnv_rds)
} else {
  infercnv_obj <- CreateInfercnvObject(
    raw_counts_matrix = as.matrix(counts_all),
    annotations_file   = annot_file,
    gene_order_file    = gene_order_file,
    ref_group_names    = ref_present
  )

  message("\n=== Corriendo infercnv::run() -- esto puede tardar bastante ===")
  infercnv_obj <- infercnv::run(
    infercnv_obj,
    cutoff              = CUTOFF,
    out_dir             = OUT_DIR,
    cluster_by_groups   = TRUE,
    denoise             = TRUE,
    HMM                 = RUN_HMM,
    num_threads         = NCORES,
    output_format       = "pdf"
  )

  saveRDS(infercnv_obj, infercnv_rds)
}

# =============================================================================
# PASO 7 -- PUNTUACION DE CARGA CNV POR CELULA (calculo directo)
# =============================================================================
# (infercnv::add_to_seurat() daba "Cell names ... do not match" porque el
# output de inferCNV incluye ademas las celulas de referencia y descarta
# algunas celulas de baja cobertura, asi que no coincide con el objeto Seurat.)
#
# Se calcula directamente sobre la matriz final de inferCNV (tras denoise),
# donde 1 = copia neutra. Por celula:
#   cnv_mean_abs_dev = media de |x - 1| sobre todos los genes   (score principal)
#   cnv_mean_sq_dev  = media de (x - 1)^2                       (penaliza mas los eventos grandes)
#   cnv_prop_altered = proporcion de genes con |x - 1| > 0.05
# Se calcula tambien para las celulas de REFERENCIA (immune): dan la linea
# base de "no hay CNV", imprescindible para interpretar los valores.
expr_cnv <- infercnv_obj@expr.data
obs_idx  <- unlist(infercnv_obj@observation_grouped_cell_indices)
dev_mat  <- abs(expr_cnv - 1)

cnv_scores <- data.frame(
  cell             = colnames(expr_cnv),
  cnv_mean_abs_dev = colMeans(dev_mat),
  cnv_mean_sq_dev  = colMeans((expr_cnv - 1)^2),
  cnv_prop_altered = colMeans(dev_mat > 0.05),
  set              = ifelse(seq_len(ncol(expr_cnv)) %in% obs_idx, "tumor_obs", "reference"),
  stringsAsFactors = FALSE
)
message("\nCelulas con score CNV: ", sum(cnv_scores$set == "tumor_obs"), " tumor (de ",
        length(cells_obs), " de entrada) + ", sum(cnv_scores$set == "reference"), " referencia")
message("Celulas tumor presentes en el output de inferCNV: ",
        sum(cells_obs %in% cnv_scores$cell), " / ", length(cells_obs))

cnv_meta <- cnv_scores %>% filter(set == "tumor_obs") %>% select(-set)
ref_scores <- cnv_scores %>% filter(set == "reference") %>%
  mutate(atlas_region = "Reference (immune)", malignancy = "Reference") %>%
  select(-set)

write.csv(cnv_scores, "TABLE_inferCNV_per_cell_scores.csv", row.names = FALSE)
cnv_cols <- c("cnv_mean_abs_dev", "cnv_mean_sq_dev", "cnv_prop_altered")

# =============================================================================
# PASO 8 -- CRUCE CON atlas_region + malignancy, Y COMPARACION
# =============================================================================
# Los barcodes de las tablas de atlas_region / script 77 vienen del objeto mapeado,
# donde el merge les antepuso "Tumor_" (p.ej. Tumor_X167_PT_Densetum_33_metast);
# en el objeto tumor original e inferCNV son X167_PT_Densetum_33_metast. Se quita
# el prefijo para que crucen.
strip_prefix <- function(x) sub("^Tumor_", "", x)

atlas_df <- atlas_region_table %>%
  rownames_to_column("cell") %>%
  mutate(cell = strip_prefix(cell)) %>%
  select(cell, atlas_region)

# Malignant / Normal: del objeto tumor (columna celltype_own si existe; si no,
# la prediccion directa de scMalignantFinder).
mal_col <- intersect(c("celltype_own", "scMalignantFinder_prediction"),
                      colnames(tumor_sub@meta.data))[1]
if (!is.na(mal_col)) {
  message("\nMalignancy tomada del objeto tumor, columna: ", mal_col)
  mal_df0 <- tumor_sub@meta.data %>%
    rownames_to_column("cell") %>%
    transmute(cell, malignancy = as.character(.data[[mal_col]]))
} else {
  # El objeto tumor original no trae esa columna (celltype_own se añadio en el
  # reference mapping, script 60). Se toma de la tabla que escribio el script 77
  # (TABLE_pEMT_cell_metadata_full.csv: columnas cell, malignancy, ...).
  f77 <- "TABLE_pEMT_cell_metadata_full.csv"
  if (!file.exists(f77)) {
    stop("No hay columna de malignancy en el objeto tumor y tampoco existe ", f77,
         ". Revisa colnames(tumor@meta.data) impreso arriba y pasame el nombre correcto.")
  }
  message("\nMalignancy tomada de ", f77, " (columna 'malignancy', de celltype_own)")
  mal_df0 <- read.csv(f77, stringsAsFactors = FALSE) %>%
    mutate(cell = strip_prefix(cell)) %>%
    select(cell, malignancy) %>%
    distinct(cell, .keep_all = TRUE)
}
print(table(mal_df0$malignancy, useNA = "ifany"))

merged_df <- cnv_meta %>%
  inner_join(atlas_df, by = "cell") %>%
  inner_join(mal_df0,  by = "cell")

message("\nCelulas tras cruzar CNV score + atlas_region + malignancy: ", nrow(merged_df),
        " (de ", nrow(cnv_meta), " con score CNV)")
if (nrow(merged_df) == 0) {
  message("Ejemplo barcodes inferCNV:  ", paste(head(cnv_meta$cell, 2), collapse = " | "))
  message("Ejemplo barcodes atlas:     ", paste(head(atlas_df$cell, 2), collapse = " | "))
  message("Ejemplo barcodes malignancy:", paste(head(mal_df0$cell, 2), collapse = " | "))
  stop("El cruce dio 0 celulas: los barcodes no coinciden (ver ejemplos arriba).")
}
write.csv(merged_df, "TABLE_inferCNV_x_atlas_region_malignancy.csv", row.names = FALSE)

# Para figura y resumen, se añade la linea base de las celulas de referencia
plot_df <- bind_rows(merged_df, ref_scores)

score_col <- "cnv_mean_abs_dev"   # score principal; cambia a cnv_mean_sq_dev / cnv_prop_altered si quieres
{
  message("Usando columna de score CNV: ", score_col)

  # --- Resumen por region x malignancy ---------------------------------------
  summary_cnv <- plot_df %>%
    group_by(atlas_region, malignancy) %>%
    summarise(median_cnv_score = median(.data[[score_col]], na.rm = TRUE),
              mean_cnv_score   = mean(.data[[score_col]], na.rm = TRUE),
              n = n(), .groups = "drop")
  write.csv(summary_cnv, "TABLE_inferCNV_score_summary_by_region.csv", row.names = FALSE)
  print(summary_cnv)

  # --- Test: Malignant-Epithelial vs Malignant-Fibroblasts/T cells/Myeloid ---
  mal_df <- merged_df %>% filter(malignancy == "Malignant")
  ref_region <- "Epithelial"
  other_regions <- setdiff(unique(mal_df$atlas_region), ref_region)
  pvals_region <- sapply(other_regions, function(r) {
    x <- mal_df[[score_col]][mal_df$atlas_region == r]
    y <- mal_df[[score_col]][mal_df$atlas_region == ref_region]
    if (length(x) < 3 || length(y) < 3) return(NA_real_)
    wilcox.test(x, y)$p.value
  })
  # Mismo test contra la REFERENCIA inmune (linea base sin CNV): si Malignant-X no se
  # distingue de la referencia, esas celulas no tienen carga de CNV detectable.
  ref_vals <- ref_scores[[score_col]]
  pvals_ref <- sapply(unique(mal_df$atlas_region), function(r) {
    x <- mal_df[[score_col]][mal_df$atlas_region == r]
    if (length(x) < 3) return(NA_real_)
    wilcox.test(x, ref_vals)$p.value
  })
  pval_table <- data.frame(
    atlas_region = other_regions,
    p_vs_Epithelial_malignant = pvals_region,
    padj_vs_Epithelial_malignant = p.adjust(pvals_region, method = "BH"))
  pval_ref_table <- data.frame(
    atlas_region = names(pvals_ref),
    p_vs_reference = pvals_ref,
    padj_vs_reference = p.adjust(pvals_ref, method = "BH"))
  write.csv(pval_table, "TABLE_inferCNV_pvalues_vs_Epithelial_malignant.csv", row.names = FALSE)
  write.csv(pval_ref_table, "TABLE_inferCNV_pvalues_vs_reference_malignant.csv", row.names = FALSE)
  message("\np-valores (Malignant, vs Epithelial-Malignant, carga CNV):")
  print(pval_table)
  message("\np-valores (Malignant, vs referencia inmune, carga CNV):")
  print(pval_ref_table)

  # --- Figura: violin de score CNV por region, split malignant/normal/referencia ---
  plot_df$atlas_region <- factor(plot_df$atlas_region,
    levels = c("Reference (immune)", setdiff(sort(unique(plot_df$atlas_region)), "Reference (immune)")))
  p_cnv <- ggplot(plot_df, aes(x = atlas_region, y = .data[[score_col]], fill = malignancy)) +
    geom_violin(position = position_dodge(0.8), scale = "width", alpha = 0.7, trim = TRUE) +
    geom_boxplot(position = position_dodge(0.8), width = 0.12, outlier.shape = NA, alpha = 0.9) +
    labs(title = "Carga de CNV (inferCNV) -- celulas tumor por atlas_region",
         subtitle = paste0("Columna: ", score_col,
                            " -- p-valores vs Epithelial (solo Malignant) en tabla adjunta"),
         x = NULL, y = score_col) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot_multi(p_cnv, "figures_infercnv/VIOLIN_inferCNV_score_by_region",
                   width = 8, height = 6)
}

# =============================================================================
# PARTE B -- FRACCION DE CELULAS CON CNV POR ENCIMA DE LA REFERENCIA
# =============================================================================
# La mediana oculta una subpoblacion con CNV fuerte (el heatmap es bimodal). Aqui
# se fija un umbral = percentil 95 de las celulas de referencia (por construccion
# ~5% de la referencia lo supera) y se cuenta que fraccion de cada region x
# malignancy lo supera. Si una region es solo ruido/contaminacion, deberia quedar
# cerca del 5%; con CNV real, claramente por encima.
binom_p <- function(k, n) {
  if (n >= 3) binom.test(k, n, p = 0.05, alternative = "greater")$p.value else NA_real_
}

frac_df <- bind_rows(lapply(c("cnv_mean_abs_dev", "cnv_mean_sq_dev"), function(sc) {
  thr <- as.numeric(quantile(ref_scores[[sc]], 0.95, na.rm = TRUE))
  merged_df %>%
    mutate(high_cnv = .data[[sc]] > thr) %>%
    group_by(atlas_region, malignancy) %>%
    summarise(n_cells = dplyr::n(), n_high = sum(high_cnv),
              pct_high = 100 * mean(high_cnv), .groups = "drop") %>%
    rowwise() %>%
    mutate(p_binom_vs_5pct = binom_p(n_high, n_cells)) %>%
    ungroup() %>%
    mutate(score = sc, threshold_ref_p95 = thr,
           padj_binom = p.adjust(p_binom_vs_5pct, method = "BH"))
}))
write.csv(frac_df, "TABLE_inferCNV_fraction_above_reference_p95.csv", row.names = FALSE)
message("\nFraccion de celulas por encima del p95 de la referencia (cnv_mean_abs_dev):")
print(as.data.frame(frac_df %>% filter(score == "cnv_mean_abs_dev") %>% arrange(malignancy, desc(pct_high))))

p_frac <- ggplot(frac_df %>% filter(score == "cnv_mean_abs_dev"),
                 aes(x = atlas_region, y = pct_high, fill = malignancy)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 5, linetype = "dashed") +
  labs(title = "Celulas con CNV por encima del p95 de la referencia inmune",
       subtitle = "Linea discontinua = 5% (nivel esperado sin CNV). Score: cnv_mean_abs_dev",
       x = NULL, y = "% de celulas") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot_multi(p_frac, "figures_infercnv/BARPLOT_inferCNV_fraction_above_reference_p95",
                width = 8, height = 5.5)

# =============================================================================
# PARTE C -- SUBCLUSTERS DE inferCNV (tumor_obs_s1...) x atlas_region
# =============================================================================
# Que subcluster es el del CNV fuerte y en que region del atlas cae.
sub_cells <- tryCatch({
  grp <- infercnv_obj@tumor_subclusters$subclusters[["tumor_obs"]]
  all_cols  <- colnames(expr_cnv)
  obs_cells <- all_cols[obs_idx]
  build <- function(mapper) bind_rows(lapply(names(grp), function(s) {
    data.frame(cell = mapper(grp[[s]]), subcluster = s, stringsAsFactors = FALSE)
  }))
  # los indices pueden ser nombres, indices globales o relativos al grupo observacion
  cand <- list(
    build(function(i) if (is.character(i)) i else all_cols[i]),
    build(function(i) if (is.character(i)) i else obs_cells[i])
  )
  hit <- sapply(cand, function(d) mean(d$cell %in% cnv_meta$cell))
  message("\nSubclusters: coincidencia de barcodes (mapeo global / relativo): ",
          paste(round(hit, 3), collapse = " / "))
  if (max(hit) < 0.95) stop("no se pudo mapear subclusters a barcodes") else cand[[which.max(hit)]]
}, error = function(e) {
  message("AVISO -- no se pudieron extraer los subclusters de inferCNV: ", conditionMessage(e))
  NULL
})

if (!is.null(sub_cells)) {
  sub_df <- merged_df %>% inner_join(sub_cells, by = "cell")
  thr_abs <- as.numeric(quantile(ref_scores$cnv_mean_abs_dev, 0.95, na.rm = TRUE))

  sub_summary <- sub_df %>%
    group_by(subcluster) %>%
    summarise(n = dplyr::n(),
              median_cnv_score = median(cnv_mean_abs_dev),
              pct_above_ref_p95 = 100 * mean(cnv_mean_abs_dev > thr_abs),
              pct_malignant = 100 * mean(malignancy == "Malignant"), .groups = "drop") %>%
    arrange(desc(median_cnv_score))
  write.csv(sub_summary, "TABLE_inferCNV_subclusters_summary.csv", row.names = FALSE)
  message("\nResumen por subcluster de inferCNV (ordenado por carga CNV):")
  print(as.data.frame(sub_summary))

  sub_x_region <- sub_df %>% count(subcluster, atlas_region, malignancy)
  write.csv(sub_x_region, "TABLE_inferCNV_subclusters_x_atlas_region.csv", row.names = FALSE)

  sub_df$subcluster <- factor(sub_df$subcluster, levels = sub_summary$subcluster)
  p_sub <- ggplot(sub_df, aes(x = subcluster, fill = atlas_region)) +
    geom_bar(position = "fill") +
    labs(title = "Composicion por atlas_region de cada subcluster de inferCNV",
         subtitle = "Subclusters ordenados de mayor a menor carga de CNV (mediana cnv_mean_abs_dev)",
         x = NULL, y = "Proporcion de celulas") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot_multi(p_sub, "figures_infercnv/BARPLOT_inferCNV_subclusters_x_atlas_region",
                  width = 9, height = 5.5)
}

# =============================================================================
# PARTE D -- DETECCION DE DOUBLETS (scDblFinder) x atlas_region
# =============================================================================
# Prueba directa de la hipotesis de contaminacion: ¿las malignant que solapan con
# Fibroblasts/T cells/Mono-Macro son doublets con mas frecuencia? Se corre sobre
# TODO el objeto tumor, por muestra (orig.ident), y se cruza con las 1997 celulas
# de la tabla de atlas_region (los 4 grupos niche x status).
# Instalacion: BiocManager::install(c("scDblFinder", "SingleCellExperiment"))
# Aviso: si las celulas contaminantes son muchas y forman su propio cluster,
# scDblFinder puede verlas como singlets; un resultado negativo no descarta
# contaminacion, uno positivo si la apoya.
if (requireNamespace("scDblFinder", quietly = TRUE) &&
    requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    "orig.ident" %in% colnames(tumor@meta.data)) {

  sce_t <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = GetAssayData(tumor, layer = "counts")))
  set.seed(1)
  sce_t <- scDblFinder::scDblFinder(sce_t, samples = as.character(tumor@meta.data$orig.ident))
  dbl_df <- data.frame(cell = colnames(sce_t),
                       dbl_score = sce_t$scDblFinder.score,
                       dbl_class = as.character(sce_t$scDblFinder.class),
                       stringsAsFactors = FALSE)

  f77_all <- "TABLE_pEMT_cell_metadata_full.csv"
  mal_all <- if (!is.na(mal_col)) {
    tumor@meta.data %>% rownames_to_column("cell") %>%
      transmute(cell, malignancy = as.character(.data[[mal_col]]))
  } else if (file.exists(f77_all)) {
    read.csv(f77_all, stringsAsFactors = FALSE) %>%
      mutate(cell = strip_prefix(cell)) %>% select(cell, malignancy) %>%
      distinct(cell, .keep_all = TRUE)
  } else NULL

  dbl_x <- dbl_df %>% inner_join(atlas_df, by = "cell")
  if (!is.null(mal_all)) dbl_x <- dbl_x %>% inner_join(mal_all, by = "cell")
  write.csv(dbl_x, "TABLE_scDblFinder_x_atlas_region.csv", row.names = FALSE)

  grp_cols <- intersect(c("atlas_region", "malignancy"), colnames(dbl_x))
  dbl_summary <- dbl_x %>%
    group_by(across(all_of(grp_cols))) %>%
    summarise(n = dplyr::n(), n_doublet = sum(dbl_class == "doublet"),
              pct_doublet = 100 * mean(dbl_class == "doublet"),
              median_dbl_score = median(dbl_score), .groups = "drop")
  write.csv(dbl_summary, "TABLE_scDblFinder_summary_by_region.csv", row.names = FALSE)
  message("\nDoublets (scDblFinder) por atlas_region x malignancy -- todas las celulas con atlas_region:")
  print(as.data.frame(dbl_summary))

  p_dbl <- ggplot(dbl_summary, aes(x = atlas_region, y = pct_doublet,
                                    fill = if ("malignancy" %in% grp_cols) malignancy else "all")) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    labs(title = "% de doublets (scDblFinder) por atlas_region", x = NULL,
         y = "% doublets", fill = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot_multi(p_dbl, "figures_infercnv/BARPLOT_scDblFinder_by_region", width = 8, height = 5.5)
} else {
  message("\nPARTE D omitida: falta scDblFinder/SingleCellExperiment (o la columna orig.ident).")
  message("Instala con: BiocManager::install(c('scDblFinder', 'SingleCellExperiment'))")
}

message("\n============================================================")
message("LISTO:")
message("  ", OUT_DIR, "/  (output completo de infercnv::run(), incluye heatmap)")
message("  TABLE_inferCNV_per_cell_scores.csv")
message("  TABLE_inferCNV_x_atlas_region_malignancy.csv")
message("  TABLE_inferCNV_score_summary_by_region.csv")
message("  TABLE_inferCNV_pvalues_vs_Epithelial_malignant.csv")
message("  TABLE_inferCNV_pvalues_vs_reference_malignant.csv")
message("  figures_infercnv/VIOLIN_inferCNV_score_by_region.pdf/.svg/.tiff")
message("  TABLE_inferCNV_fraction_above_reference_p95.csv + figures_infercnv/BARPLOT_inferCNV_fraction_above_reference_p95.*")
message("  TABLE_inferCNV_subclusters_summary.csv / _x_atlas_region.csv + figures_infercnv/BARPLOT_inferCNV_subclusters_x_atlas_region.*")
message("  TABLE_scDblFinder_x_atlas_region.csv / _summary_by_region.csv + figures_infercnv/BARPLOT_scDblFinder_by_region.*")
message("============================================================")
message("\nPara extender a los otros grupos niche x status, cambia GROUP_FILTER")
message("arriba y vuelve a correr el script (cada grupo es una corrida completa).")
