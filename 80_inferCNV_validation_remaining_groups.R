# =============================================================================
# VALIDACION ORTOGONAL -- inferCNV en los OTROS grupos niche x status
# =============================================================================
# Continuacion del script 78 (que corrio solo "Niche - metastasis"). Aqui se
# repite exactamente el mismo analisis (misma referencia inmune, mismos
# parametros, mismo score cnv_mean_abs_dev) para los otros tres grupos:
#   "Niche - nonmetastasis", "Nonniche - metastasis", "Nonniche - nonmetastasis"
# y al final se combinan los cuatro grupos.
#
# Por que: tras el script 79 y el cruce muestra x atlas_region se vio que las
# Malignant que caen en regiones no epiteliales se concentran en el bloque de
# muestras X209-X219 (mezcla de metastasis y no-metastasis), y que ~91% de las
# celulas en region Fibroblasts se llaman Malignant en TODOS los bloques. La
# pregunta ahora es si esas celulas tienen CNV en cualquier grupo, no solo en
# niche-metastasis.
#
# DIFERENCIAS CON EL 78
#   * Cada grupo escribe en su propia carpeta (infercnv_output_<grupo>/) y sus
#     tablas/figuras llevan el sufijo del grupo -> NO pisa los resultados del 78.
#   * Reanudable por grupo: si existe infercnv_output_<grupo>/infercnv_obj_final.rds
#     se reutiliza y solo se recalculan scores/tablas.
#   * El umbral "CNV alto" (p95 de la referencia) se calcula POR GRUPO, porque
#     cada corrida de inferCNV tiene su propia escala.
#   * Se añade el desglose por MUESTRA (orig.ident): imprescindible porque las
#     celulas no epiteliales-Malignant vienen de pocas muestras (pseudoreplicacion).
#   * Parte final: combina los 4 grupos (incluye los resultados del 78 si sus
#     ficheros siguen en disco y corresponden a Niche - metastasis).
#   * No hay parte de doublets (ya hecha en el 79).
#
# TIEMPO: son 3 corridas completas de infercnv::run() (cada una de decenas de
# minutos a horas). Puedes lanzarlas por separado con GROUPS_TO_RUN.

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
rename    <- dplyr::rename

setwd(".")   # AJUSTA a tu ruta real (la carpeta CellTyping)

# =============================================================================
# CONFIGURACION EDITABLE
# =============================================================================
GROUPS_TO_RUN <- c("Niche - nonmetastasis",
                   "Nonniche - metastasis",
                   "Nonniche - nonmetastasis")

RUN_HMM <- FALSE   # TRUE = tambien llama subclones (mucho mas lento)
NCORES  <- 4
CUTOFF  <- 0.1

REFERENCE_CELLTYPES <- c("Monocyte14", "Monocyte16", "Bcell", "NKcell",
                         "Th17", "Th1", "Th2", "nsCD4", "Th1_17", "Tfh",
                         "nCD4", "mTreg", "nCD8", "nTreg", "nsCD8")

NICHE_COL_TUMOR     <- "sample"
STATUS_COL_TUMOR    <- "status"
CELLTYPE_COL_IMMUNE <- "celltype_new_15types"
SAMPLE_COL_TUMOR    <- "orig.ident"

# Resultados del script 78 (Niche - metastasis), para la parte combinada.
GROUP_78 <- "Niche - metastasis"
OUT_DIR_78 <- "infercnv_output"   # carpeta del 78 (aqui tambien esta gene_order_file.txt)

dir.create("figures_infercnv", showWarnings = FALSE)

save_plot_multi <- function(plot_obj, filename_base, width = 7, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), plot = plot_obj, width = width, height = height,
         device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), plot = plot_obj, width = width, height = height,
         device = svglite::svglite)
  ggsave(paste0(filename_base, ".tiff"), plot = plot_obj, width = width, height = height,
         dpi = dpi, compression = "lzw")
}

strip_prefix <- function(x) sub("^Tumor_", "", x)
tag_of <- function(g) gsub("[^A-Za-z0-9]+", "_", g)
binom_p <- function(k, n) {
  if (n >= 3) binom.test(k, n, p = 0.05, alternative = "greater")$p.value else NA_real_
}

# =============================================================================
# PASO 1 -- CARGA (una sola vez para todos los grupos)
# =============================================================================
tumor  <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")
DefaultAssay(tumor)  <- "RNA"
DefaultAssay(immune) <- "RNA"

tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data[[NICHE_COL_TUMOR]]), " - ",
                                      as.character(tumor@meta.data[[STATUS_COL_TUMOR]]))
message("Celulas tumor por grupo:")
print(table(tumor@meta.data$niche_group))

bad <- setdiff(GROUPS_TO_RUN, unique(tumor@meta.data$niche_group))
if (length(bad) > 0) {
  stop("Grupos no encontrados en niche_group: ", paste(bad, collapse = ", "),
       "\nDisponibles: ", paste(unique(tumor@meta.data$niche_group), collapse = ", "))
}

# --- atlas_region (script 72) ---
atlas_region_table <- read.csv("TABLE_marker_expression_tumor_atlas_region_knn.csv",
                               row.names = 1, stringsAsFactors = FALSE)
atlas_df <- atlas_region_table %>%
  rownames_to_column("cell") %>%
  mutate(cell = strip_prefix(cell)) %>%
  select(cell, atlas_region)

# --- Malignant / Normal ---
mal_col <- intersect(c("celltype_own", "scMalignantFinder_prediction"),
                     colnames(tumor@meta.data))[1]
if (!is.na(mal_col)) {
  message("Malignancy tomada del objeto tumor, columna: ", mal_col)
  mal_df0 <- tumor@meta.data %>%
    rownames_to_column("cell") %>%
    transmute(cell, malignancy = as.character(.data[[mal_col]]))
} else {
  f77 <- "TABLE_pEMT_cell_metadata_full.csv"
  if (!file.exists(f77)) {
    stop("No hay columna de malignancy en el objeto tumor y tampoco existe ", f77)
  }
  message("Malignancy tomada de ", f77)
  mal_df0 <- read.csv(f77, stringsAsFactors = FALSE) %>%
    mutate(cell = strip_prefix(cell)) %>%
    select(cell, malignancy) %>%
    distinct(cell, .keep_all = TRUE)
}

sample_df <- tumor@meta.data %>%
  rownames_to_column("cell") %>%
  transmute(cell, sample = as.character(.data[[SAMPLE_COL_TUMOR]]),
            niche_group = niche_group)

# --- Referencia inmune (comun a todos los grupos) ---
labels_immune <- as.character(immune@meta.data[[CELLTYPE_COL_IMMUNE]])
ref_present <- intersect(REFERENCE_CELLTYPES, unique(labels_immune))
if (length(ref_present) == 0) stop("Ninguno de REFERENCE_CELLTYPES coincide con ", CELLTYPE_COL_IMMUNE)
cells_ref  <- colnames(immune)[labels_immune %in% ref_present]
immune_sub <- subset(immune, cells = cells_ref)
message("Celulas de referencia: ", length(cells_ref))

common_genes <- intersect(rownames(tumor), rownames(immune_sub))
counts_ref   <- GetAssayData(immune_sub[common_genes, ], layer = "counts")
ref_labels   <- as.character(immune_sub@meta.data[[CELLTYPE_COL_IMMUNE]][match(colnames(counts_ref), colnames(immune_sub))])
message("Genes comunes tumor/immune: ", length(common_genes))

# --- gene_order_file (reutiliza el del script 78) ---
gene_order_src <- file.path(OUT_DIR_78, "gene_order_file.txt")
if (!file.exists(gene_order_src)) {
  message("Descargando hg38_gencode_v27.txt del Broad...")
  dir.create(OUT_DIR_78, showWarnings = FALSE)
  try(download.file("https://data.broadinstitute.org/Trinity/CTAT/cnv/hg38_gencode_v27.txt",
                    gene_order_src, mode = "wb", quiet = TRUE), silent = TRUE)
}
if (!file.exists(gene_order_src) || file.info(gene_order_src)$size < 1000) {
  stop("Falta ", gene_order_src, ". Copia hg38_gencode_v27.txt ahi (ver script 78).")
}
genes_with_pos <- read.table(gene_order_src, sep = "\t", stringsAsFactors = FALSE)$V1

# =============================================================================
# FUNCION: corre inferCNV + scores + tablas + figuras para UN grupo
# =============================================================================
run_group <- function(g) {
  tag <- tag_of(g)
  out_dir <- paste0("infercnv_output_", tag)
  dir.create(out_dir, showWarnings = FALSE)
  message("\n", strrep("=", 70), "\nGRUPO: ", g, "  (", out_dir, ")\n", strrep("=", 70))

  cells_obs <- colnames(tumor)[tumor@meta.data$niche_group == g]
  message("Celulas tumor en el grupo: ", length(cells_obs))
  counts_obs <- GetAssayData(tumor[common_genes, cells_obs], layer = "counts")
  counts_all <- cbind(counts_obs, counts_ref)
  counts_all <- counts_all[rownames(counts_all) %in% genes_with_pos, ]
  message("Matriz combinada: ", nrow(counts_all), " genes x ", ncol(counts_all), " celulas")

  annot_df <- data.frame(cell = colnames(counts_all),
                         group = c(rep("tumor_obs", ncol(counts_obs)), ref_labels))
  annot_file <- file.path(out_dir, "annotations_file.txt")
  write.table(annot_df, annot_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  gene_order_file <- file.path(out_dir, "gene_order_file.txt")
  file.copy(gene_order_src, gene_order_file, overwrite = TRUE)

  # --- inferCNV (reanudable) ---
  rds_file <- file.path(out_dir, "infercnv_obj_final.rds")
  if (file.exists(rds_file)) {
    message("Encontrado ", rds_file, " -- se reutiliza")
    infercnv_obj <- readRDS(rds_file)
  } else {
    infercnv_obj <- CreateInfercnvObject(
      raw_counts_matrix = as.matrix(counts_all),
      annotations_file  = annot_file,
      gene_order_file   = gene_order_file,
      ref_group_names   = ref_present
    )
    infercnv_obj <- infercnv::run(
      infercnv_obj,
      cutoff            = CUTOFF,
      out_dir           = out_dir,
      cluster_by_groups = TRUE,
      denoise           = TRUE,
      HMM               = RUN_HMM,
      num_threads       = NCORES,
      output_format     = "pdf"
    )
    saveRDS(infercnv_obj, rds_file)
  }

  # --- Scores por celula (igual que el 78) ---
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
  write.csv(cnv_scores, paste0("TABLE_inferCNV_", tag, "_per_cell_scores.csv"), row.names = FALSE)

  cnv_meta   <- cnv_scores %>% filter(set == "tumor_obs") %>% select(-set)
  ref_scores <- cnv_scores %>% filter(set == "reference") %>%
    mutate(atlas_region = "Reference (immune)", malignancy = "Reference") %>% select(-set)
  message("Celulas tumor con score: ", nrow(cnv_meta), " / ", length(cells_obs))

  merged_df <- cnv_meta %>%
    inner_join(atlas_df, by = "cell") %>%
    inner_join(mal_df0,  by = "cell") %>%
    left_join(sample_df %>% select(cell, sample), by = "cell")
  message("Tras cruzar atlas_region + malignancy: ", nrow(merged_df))
  if (nrow(merged_df) == 0) stop("El cruce dio 0 celulas en el grupo ", g)

  thr_abs <- as.numeric(quantile(ref_scores$cnv_mean_abs_dev, 0.95, na.rm = TRUE))
  thr_sq  <- as.numeric(quantile(ref_scores$cnv_mean_sq_dev,  0.95, na.rm = TRUE))
  merged_df <- merged_df %>%
    mutate(group = g,
           high_cnv = cnv_mean_abs_dev > thr_abs,
           thr_ref_p95 = thr_abs)
  write.csv(merged_df, paste0("TABLE_inferCNV_", tag, "_x_atlas_region_malignancy.csv"), row.names = FALSE)

  score_col <- "cnv_mean_abs_dev"
  plot_df <- bind_rows(merged_df, ref_scores)

  # --- Resumen + tests ---
  summary_cnv <- plot_df %>%
    group_by(atlas_region, malignancy) %>%
    summarise(median_cnv_score = median(.data[[score_col]], na.rm = TRUE),
              mean_cnv_score   = mean(.data[[score_col]], na.rm = TRUE),
              n = dplyr::n(), .groups = "drop")
  write.csv(summary_cnv, paste0("TABLE_inferCNV_", tag, "_score_summary_by_region.csv"), row.names = FALSE)
  message("\nResumen CNV por region x malignancy (", g, "):")
  print(as.data.frame(summary_cnv))

  mal_df <- merged_df %>% filter(malignancy == "Malignant")
  other_regions <- setdiff(unique(mal_df$atlas_region), "Epithelial")
  pv_epi <- sapply(other_regions, function(r) {
    x <- mal_df[[score_col]][mal_df$atlas_region == r]
    y <- mal_df[[score_col]][mal_df$atlas_region == "Epithelial"]
    if (length(x) < 3 || length(y) < 3) NA_real_ else wilcox.test(x, y)$p.value
  })
  pv_ref <- sapply(unique(mal_df$atlas_region), function(r) {
    x <- mal_df[[score_col]][mal_df$atlas_region == r]
    if (length(x) < 3) NA_real_ else wilcox.test(x, ref_scores[[score_col]])$p.value
  })
  tests <- bind_rows(
    data.frame(atlas_region = other_regions, comparison = "vs Epithelial-Malignant",
               p = as.numeric(pv_epi), stringsAsFactors = FALSE),
    data.frame(atlas_region = names(pv_ref), comparison = "vs reference (immune)",
               p = as.numeric(pv_ref), stringsAsFactors = FALSE)
  ) %>% group_by(comparison) %>% mutate(padj = p.adjust(p, method = "BH")) %>% ungroup() %>%
    mutate(group = g)
  write.csv(tests, paste0("TABLE_inferCNV_", tag, "_tests_Malignant.csv"), row.names = FALSE)
  message("\nTests (Malignant) en ", g, ":")
  print(as.data.frame(tests))

  # --- Fraccion por encima del p95 de la referencia ---
  frac_df <- bind_rows(lapply(c("cnv_mean_abs_dev", "cnv_mean_sq_dev"), function(sc) {
    thr <- if (sc == "cnv_mean_abs_dev") thr_abs else thr_sq
    merged_df %>%
      mutate(high = .data[[sc]] > thr) %>%
      group_by(atlas_region, malignancy) %>%
      summarise(n_cells = dplyr::n(), n_high = sum(high),
                pct_high = 100 * mean(high), .groups = "drop") %>%
      rowwise() %>% mutate(p_binom_vs_5pct = binom_p(n_high, n_cells)) %>% ungroup() %>%
      mutate(score = sc, threshold_ref_p95 = thr, group = g,
             padj_binom = p.adjust(p_binom_vs_5pct, method = "BH"))
  }))
  write.csv(frac_df, paste0("TABLE_inferCNV_", tag, "_fraction_above_reference_p95.csv"), row.names = FALSE)
  message("\nFraccion > p95 referencia (cnv_mean_abs_dev) en ", g, ":")
  print(as.data.frame(frac_df %>% filter(score == "cnv_mean_abs_dev") %>%
                        arrange(malignancy, desc(pct_high))))

  # --- Desglose por MUESTRA ---
  per_sample <- merged_df %>%
    group_by(sample, atlas_region, malignancy) %>%
    summarise(n_cells = dplyr::n(), n_high = sum(high_cnv), pct_high = 100 * mean(high_cnv),
              median_cnv_score = median(cnv_mean_abs_dev), .groups = "drop") %>%
    mutate(group = g)
  write.csv(per_sample, paste0("TABLE_inferCNV_", tag, "_fraction_high_by_sample.csv"), row.names = FALSE)

  # --- Figuras del grupo ---
  plot_df$atlas_region <- factor(plot_df$atlas_region,
    levels = c("Reference (immune)", setdiff(sort(unique(plot_df$atlas_region)), "Reference (immune)")))
  p_cnv <- ggplot(plot_df, aes(x = atlas_region, y = .data[[score_col]], fill = malignancy)) +
    geom_violin(position = position_dodge(0.8), scale = "width", alpha = 0.7, trim = TRUE) +
    geom_boxplot(position = position_dodge(0.8), width = 0.12, outlier.shape = NA, alpha = 0.9) +
    labs(title = paste0("Carga de CNV (inferCNV) -- ", g), x = NULL, y = score_col) +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot_multi(p_cnv, paste0("figures_infercnv/VIOLIN_inferCNV_", tag), width = 8, height = 6)

  p_frac <- ggplot(frac_df %>% filter(score == "cnv_mean_abs_dev"),
                   aes(x = atlas_region, y = pct_high, fill = malignancy)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    geom_hline(yintercept = 5, linetype = "dashed") +
    labs(title = paste0("Celulas con CNV > p95 de la referencia inmune -- ", g),
         subtitle = "Linea discontinua = 5% (esperado sin CNV)", x = NULL, y = "% de celulas") +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot_multi(p_frac, paste0("figures_infercnv/BARPLOT_inferCNV_fraction_high_", tag),
                  width = 8, height = 5.5)

  # --- Subclusters inferCNV x atlas_region ---
  sub_cells <- tryCatch({
    grp <- infercnv_obj@tumor_subclusters$subclusters[["tumor_obs"]]
    all_cols  <- colnames(expr_cnv)
    obs_cells <- all_cols[obs_idx]
    build <- function(mapper) bind_rows(lapply(names(grp), function(s) {
      data.frame(cell = mapper(grp[[s]]), subcluster = s, stringsAsFactors = FALSE)
    }))
    cand <- list(build(function(i) if (is.character(i)) i else all_cols[i]),
                 build(function(i) if (is.character(i)) i else obs_cells[i]))
    hit <- sapply(cand, function(d) mean(d$cell %in% cnv_meta$cell))
    if (max(hit) < 0.95) stop("no se pudo mapear subclusters a barcodes")
    cand[[which.max(hit)]]
  }, error = function(e) {
    message("AVISO -- subclusters no disponibles en ", g, ": ", conditionMessage(e)); NULL
  })
  if (!is.null(sub_cells)) {
    sub_df <- merged_df %>% inner_join(sub_cells, by = "cell")
    sub_summary <- sub_df %>%
      group_by(subcluster) %>%
      summarise(n = dplyr::n(), median_cnv_score = median(cnv_mean_abs_dev),
                pct_above_ref_p95 = 100 * mean(cnv_mean_abs_dev > thr_abs),
                pct_malignant = 100 * mean(malignancy == "Malignant"), .groups = "drop") %>%
      arrange(desc(median_cnv_score)) %>% mutate(group = g)
    write.csv(sub_summary, paste0("TABLE_inferCNV_", tag, "_subclusters_summary.csv"), row.names = FALSE)
    write.csv(sub_df %>% count(subcluster, atlas_region, malignancy),
              paste0("TABLE_inferCNV_", tag, "_subclusters_x_atlas_region.csv"), row.names = FALSE)
    message("\nSubclusters (", g, "), ordenados por carga CNV:")
    print(as.data.frame(sub_summary))
    sub_df$subcluster <- factor(sub_df$subcluster, levels = sub_summary$subcluster)
    p_sub <- ggplot(sub_df, aes(x = subcluster, fill = atlas_region)) +
      geom_bar(position = "fill") +
      labs(title = paste0("Composicion por atlas_region de cada subcluster -- ", g),
           x = NULL, y = "Proporcion de celulas") +
      theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot_multi(p_sub, paste0("figures_infercnv/BARPLOT_inferCNV_subclusters_", tag),
                    width = 9, height = 5.5)
  }

  list(merged = merged_df, ref_scores = ref_scores, tests = tests, frac = frac_df,
       per_sample = per_sample)
}

# =============================================================================
# PASO 2 -- CORRER LOS GRUPOS (uno tras otro; un fallo no tira los demas)
# =============================================================================
results <- list()
for (g in GROUPS_TO_RUN) {
  res <- tryCatch(run_group(g), error = function(e) {
    message("\nERROR en el grupo ", g, ": ", conditionMessage(e),
            "\n(se continua con el siguiente; relanza el script para reintentar, ",
            "los grupos terminados se reutilizan)")
    NULL
  })
  if (!is.null(res)) results[[g]] <- res
}

# =============================================================================
# PARTE FINAL -- COMBINAR LOS GRUPOS (incluye el 78 si esta en disco)
# =============================================================================
# Resultados del 78 (Niche - metastasis): solo se usan si los ficheros existen Y
# las celulas corresponden realmente a ese grupo (el 78 se puede haber relanzado
# con otro GROUP_FILTER y haber pisado sus propias tablas).
f78_cells  <- "TABLE_inferCNV_x_atlas_region_malignancy.csv"
f78_scores <- "TABLE_inferCNV_per_cell_scores.csv"
if (!GROUP_78 %in% names(results) && file.exists(f78_cells) && file.exists(f78_scores)) {
  d78 <- read.csv(f78_cells, stringsAsFactors = FALSE)
  s78 <- read.csv(f78_scores, stringsAsFactors = FALSE)
  grp_of_cells <- sample_df$niche_group[match(d78$cell, sample_df$cell)]
  if (nrow(d78) > 0 && mean(grp_of_cells == GROUP_78, na.rm = TRUE) > 0.95) {
    thr78 <- as.numeric(quantile(s78$cnv_mean_abs_dev[s78$set == "reference"], 0.95, na.rm = TRUE))
    d78 <- d78 %>%
      left_join(sample_df %>% select(cell, sample), by = "cell") %>%
      mutate(group = GROUP_78, high_cnv = cnv_mean_abs_dev > thr78, thr_ref_p95 = thr78)
    results[[GROUP_78]] <- list(merged = d78)
    message("\nIncluidos los resultados del script 78 (", GROUP_78, "): ", nrow(d78), " celulas")
  } else {
    message("\nAVISO -- los ficheros del 78 no corresponden a ", GROUP_78, "; no se incluyen.")
  }
}

if (length(results) > 0) {
  all_df <- bind_rows(lapply(results, function(r) {
    r$merged %>% select(cell, group, sample, atlas_region, malignancy,
                        cnv_mean_abs_dev, thr_ref_p95, high_cnv)
  }))
  write.csv(all_df, "TABLE_inferCNV_ALLGROUPS_per_cell.csv", row.names = FALSE)

  comb <- all_df %>%
    group_by(group, atlas_region, malignancy) %>%
    summarise(n_cells = dplyr::n(), n_high = sum(high_cnv), pct_high = 100 * mean(high_cnv),
              .groups = "drop") %>%
    rowwise() %>% mutate(p_binom_vs_5pct = binom_p(n_high, n_cells)) %>% ungroup() %>%
    mutate(padj_binom = p.adjust(p_binom_vs_5pct, method = "BH"))
  write.csv(comb, "TABLE_inferCNV_ALLGROUPS_fraction_high.csv", row.names = FALSE)
  message("\n=== Malignant: % celulas con CNV > p95 referencia, por grupo x region ===")
  print(as.data.frame(comb %>% filter(malignancy == "Malignant") %>%
                        arrange(atlas_region, group)))

  # Por muestra (Malignant): cuantas muestras aportan cada region y si tienen CNV
  by_sample <- all_df %>%
    filter(malignancy == "Malignant") %>%
    group_by(group, sample, atlas_region) %>%
    summarise(n_cells = dplyr::n(), n_high = sum(high_cnv), pct_high = 100 * mean(high_cnv),
              .groups = "drop")
  write.csv(by_sample, "TABLE_inferCNV_ALLGROUPS_Malignant_by_sample.csv", row.names = FALSE)

  # Resumen "por muestra" de las regiones no epiteliales: mediana de pct_high entre
  # muestras con >= 5 celulas (evita que 1-2 muestras dominen).
  by_sample_summary <- by_sample %>%
    filter(n_cells >= 5) %>%
    group_by(atlas_region) %>%
    summarise(n_samples = dplyr::n_distinct(sample),
              median_pct_high_across_samples = median(pct_high),
              min_pct_high = min(pct_high), max_pct_high = max(pct_high),
              .groups = "drop") %>%
    arrange(desc(median_pct_high_across_samples))
  write.csv(by_sample_summary, "TABLE_inferCNV_ALLGROUPS_Malignant_sample_level_summary.csv",
            row.names = FALSE)
  message("\n=== Nivel de muestra (Malignant, muestras con >=5 celulas en la region) ===")
  print(as.data.frame(by_sample_summary))

  # Figuras combinadas
  p_comb <- ggplot(comb, aes(x = atlas_region, y = pct_high, fill = malignancy)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    geom_hline(yintercept = 5, linetype = "dashed") +
    facet_wrap(~ group) +
    labs(title = "Celulas con CNV > p95 de la referencia inmune, por grupo",
         subtitle = "Umbral calculado por grupo. Linea discontinua = 5%", x = NULL,
         y = "% de celulas") +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  save_plot_multi(p_comb, "figures_infercnv/BARPLOT_inferCNV_ALLGROUPS_fraction_high",
                  width = 11, height = 7)

  p_samp <- ggplot(by_sample %>% filter(n_cells >= 3),
                   aes(x = atlas_region, y = sample, fill = pct_high)) +
    geom_tile(color = "white") +
    geom_text(aes(label = n_cells), size = 2.8) +
    scale_fill_gradient(low = "grey95", high = "firebrick", limits = c(0, 100)) +
    labs(title = "Malignant: % celulas con CNV alto por muestra x atlas_region",
         subtitle = "Numero = celulas en la casilla (solo casillas con >= 3)", x = NULL, y = NULL,
         fill = "% alto") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  save_plot_multi(p_samp, "figures_infercnv/HEATMAP_inferCNV_Malignant_sample_x_region",
                  width = 8, height = 6.5)
}

message("\n============================================================")
message("LISTO (grupos completados: ", paste(names(results), collapse = ", "), ")")
message("  infercnv_output_<grupo>/            output completo de cada corrida")
message("  TABLE_inferCNV_<grupo>_*.csv         scores, tests, fraccion > p95, por muestra, subclusters")
message("  TABLE_inferCNV_ALLGROUPS_*.csv       combinado (per_cell, fraction_high, by_sample, sample_level_summary)")
message("  figures_infercnv/*_<grupo>.*         violin, barplot, subclusters por grupo")
message("  figures_infercnv/BARPLOT_inferCNV_ALLGROUPS_fraction_high.* y HEATMAP_inferCNV_Malignant_sample_x_region.*")
message("============================================================")
