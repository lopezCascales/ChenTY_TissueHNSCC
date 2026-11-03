# =============================================================================
# DOBLETES (scDblFinder) CON TUMOR + IMMUNE JUNTOS -- por atlas_region x malignancy
# =============================================================================
# Sustituye la PARTE D del script 78, que tenia dos problemas:
#   (1) corria solo sobre el objeto tumor, con ~40-190 celulas por muestra (los
#       warnings "very low numbers of cells" lo confirman) => poca sensibilidad;
#   (2) en un objeto solo-tumor, los "companeros" heterotipicos de un doblete
#       tumor+inmune/estroma estan infrarrepresentados.
#
# Aqui se juntan las celulas del objeto tumor y del objeto immune (que vienen de
# las mismas muestras 10x) y se corre scDblFinder en dos modos:
#   MODO "per_sample" (recomendado): por muestra (orig.ident), con tumor+immune
#                      juntos => mas celulas por captura y companeros reales.
#   MODO "pooled" (analisis de sensibilidad): todas las celulas en una sola
#                      corrida, sin separar por muestra. Ojo: genera dobletes
#                      artificiales entre muestras distintas, que fisicamente no
#                      pueden darse; sirve solo para comprobar robustez.
#
# IMPORTANTE -- como leer los resultados: el % absoluto de dobletes que devuelve
# scDblFinder depende de la tasa esperada (dbr, por defecto ~1% por cada 1000
# celulas), asi que NO es una tasa real. Lo informativo es la comparacion
# RELATIVA entre regiones (p.ej. Malignant-Fibroblasts vs Malignant-Epithelial)
# y la distribucion del score (que no depende de dbr). Por eso se calculan
# tests sobre ambos.
#
# Instalacion (si falta): BiocManager::install(c("scDblFinder", "SingleCellExperiment"))

library(Seurat)
library(SingleCellExperiment)
library(scDblFinder)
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

setwd(".")   # AJUSTA a tu ruta real

# =============================================================================
# CONFIGURACION EDITABLE
# =============================================================================
MIN_COUNTS <- 200     # celulas con menos UMIs se excluyen (warning "extremely low read counts")
DBR        <- NULL    # tasa esperada de dobletes; NULL = automatica (~1% por 1000 celulas)
SEED       <- 1

dir.create("figures_scDblFinder", showWarnings = FALSE)

save_plot_multi <- function(plot_obj, filename_base, width = 7, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), plot = plot_obj, width = width, height = height,
         device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), plot = plot_obj, width = width, height = height,
         device = svglite::svglite)
  ggsave(paste0(filename_base, ".tiff"), plot = plot_obj, width = width, height = height,
         dpi = dpi, compression = "lzw")
}

# Los barcodes de las tablas de atlas_region / script 77 vienen del objeto mapeado,
# donde el merge les antepuso "Tumor_"; en los objetos originales no lo llevan.
strip_prefix <- function(x) sub("^Tumor_", "", x)

# =============================================================================
# PASO 1 -- CARGA Y MATRIZ DE COUNTS COMBINADA (tumor + immune)
# =============================================================================
tumor  <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")
DefaultAssay(tumor)  <- "RNA"
DefaultAssay(immune) <- "RNA"

common_genes <- intersect(rownames(tumor), rownames(immune))
counts_t <- GetAssayData(tumor,  layer = "counts")[common_genes, ]
counts_i <- GetAssayData(immune, layer = "counts")[common_genes, ]
message("Genes comunes: ", length(common_genes),
        " | celulas tumor: ", ncol(counts_t), " | celulas immune: ", ncol(counts_i))

# Barcodes repetidos entre objetos (no deberia pasar): se renombran los de immune
dup <- intersect(colnames(counts_t), colnames(counts_i))
cell_id_i <- colnames(counts_i)
if (length(dup) > 0) {
  message("AVISO -- ", length(dup), " barcodes aparecen en tumor e immune; se renombran los de immune.")
  cell_id_i[cell_id_i %in% dup] <- paste0("IMM__", cell_id_i[cell_id_i %in% dup])
}

meta_all <- bind_rows(
  data.frame(cell_id = colnames(counts_t), cell = colnames(counts_t), compartment = "Tumor",
             sample = as.character(tumor@meta.data$orig.ident),
             immune_celltype = NA_character_,
             n_counts = Matrix::colSums(counts_t), stringsAsFactors = FALSE),
  data.frame(cell_id = cell_id_i, cell = colnames(counts_i), compartment = "Immune",
             sample = as.character(immune@meta.data$orig.ident),
             immune_celltype = as.character(immune@meta.data$celltype_new_15types),
             n_counts = Matrix::colSums(counts_i), stringsAsFactors = FALSE)
)
colnames(counts_i) <- cell_id_i
counts_all <- cbind(counts_t, counts_i)
stopifnot(identical(colnames(counts_all), meta_all$cell_id))

message("\nCelulas por muestra x compartimento (revisa que las muestras coincidan):")
print(table(meta_all$sample, meta_all$compartment))

# --- Filtro de celulas con muy pocas cuentas ---------------------------------
keep <- meta_all$n_counts >= MIN_COUNTS
message("\nCelulas excluidas por tener < ", MIN_COUNTS, " UMIs: ", sum(!keep),
        " (de ", length(keep), ")")
meta_all   <- meta_all[keep, ]
counts_all <- counts_all[, keep]

# =============================================================================
# PASO 2 -- scDblFinder: por muestra y pooled
# =============================================================================
run_dbl <- function(counts, samples = NULL) {
  sce <- SingleCellExperiment(assays = list(counts = counts))
  set.seed(SEED)
  # Se silencian solo los avisos de deprecacion de xgboost (inocuos); el resto se mantiene
  sce <- withCallingHandlers(
    scDblFinder(sce, samples = samples, dbr = DBR, verbose = FALSE),
    warning = function(w) {
      if (grepl("deprecat|removed from this function|invalid function arguments",
                conditionMessage(w), ignore.case = TRUE)) invokeRestart("muffleWarning")
    })
  data.frame(cell_id = colnames(sce),
             score = sce$scDblFinder.score,
             class = as.character(sce$scDblFinder.class),
             stringsAsFactors = FALSE)
}

message("\n=== scDblFinder MODO per_sample (tumor + immune por muestra) ===")
r_sample <- run_dbl(counts_all, samples = meta_all$sample) %>%
  rename(score_per_sample = score, class_per_sample = class)

message("\n=== scDblFinder MODO pooled (todas las celulas, sin separar por muestra) ===")
r_pooled <- run_dbl(counts_all, samples = NULL) %>%
  rename(score_pooled = score, class_pooled = class)

res <- meta_all %>%
  left_join(r_sample, by = "cell_id") %>%
  left_join(r_pooled, by = "cell_id")
write.csv(res, "TABLE_scDblFinder_v2_per_cell.csv", row.names = FALSE)

message("\nConcordancia entre modos (todas las celulas):")
print(table(per_sample = res$class_per_sample, pooled = res$class_pooled))

# Tasa por muestra x compartimento (modo per_sample)
rate_sample <- res %>%
  group_by(sample, compartment) %>%
  summarise(n = dplyr::n(), n_doublet = sum(class_per_sample == "doublet"),
            pct_doublet = 100 * mean(class_per_sample == "doublet"), .groups = "drop")
write.csv(rate_sample, "TABLE_scDblFinder_v2_rate_by_sample.csv", row.names = FALSE)
message("\nDobletes por muestra x compartimento (per_sample):")
print(as.data.frame(rate_sample))

# =============================================================================
# PASO 3 -- CRUCE CON atlas_region + malignancy (solo celulas tumor)
# =============================================================================
atlas_region_table <- read.csv("TABLE_marker_expression_tumor_atlas_region_knn.csv",
                                row.names = 1, stringsAsFactors = FALSE)
atlas_df <- atlas_region_table %>%
  rownames_to_column("cell") %>%
  mutate(cell = strip_prefix(cell)) %>%
  select(cell, atlas_region)

f77 <- "TABLE_pEMT_cell_metadata_full.csv"
if (!file.exists(f77)) stop("Falta ", f77, " (escrito por el script 77): hace falta para Malignant/Normal.")
mal_all <- read.csv(f77, stringsAsFactors = FALSE) %>%
  mutate(cell = strip_prefix(cell)) %>%
  select(cell, malignancy) %>%
  distinct(cell, .keep_all = TRUE)

tum <- res %>%
  filter(compartment == "Tumor") %>%
  inner_join(atlas_df, by = "cell") %>%
  inner_join(mal_all,  by = "cell")
message("\nCelulas tumor con atlas_region + malignancy: ", nrow(tum))
if (nrow(tum) == 0) stop("El cruce dio 0 celulas: revisa los barcodes (strip_prefix).")
write.csv(tum, "TABLE_scDblFinder_v2_tumor_x_atlas_region.csv", row.names = FALSE)

summ <- tum %>%
  group_by(atlas_region, malignancy) %>%
  summarise(n = dplyr::n(),
            pct_doublet_per_sample = 100 * mean(class_per_sample == "doublet"),
            pct_doublet_pooled     = 100 * mean(class_pooled == "doublet"),
            median_score_per_sample = median(score_per_sample),
            median_score_pooled     = median(score_pooled), .groups = "drop")
write.csv(summ, "TABLE_scDblFinder_v2_summary_by_region.csv", row.names = FALSE)
message("\nDobletes por atlas_region x malignancy (celulas tumor, los 4 grupos):")
print(as.data.frame(summ))

# Linea base: celulas immune por tipo (deberian ser en su mayoria singlets)
imm_base <- res %>%
  filter(compartment == "Immune") %>%
  mutate(immune_celltype = ifelse(is.na(immune_celltype), "NA", immune_celltype)) %>%
  group_by(immune_celltype) %>%
  summarise(n = dplyr::n(),
            pct_doublet_per_sample = 100 * mean(class_per_sample == "doublet"),
            median_score_per_sample = median(score_per_sample), .groups = "drop") %>%
  arrange(desc(n))
write.csv(imm_base, "TABLE_scDblFinder_v2_immune_baseline.csv", row.names = FALSE)
message("\nLinea base (celulas immune por tipo):")
print(as.data.frame(imm_base))

# =============================================================================
# PASO 4 -- TESTS: cada region (solo Malignant) vs Epithelial-Malignant
# =============================================================================
mal <- tum %>% filter(malignancy == "Malignant")
ref_region <- "Epithelial"
regions_test <- setdiff(unique(mal$atlas_region), ref_region)

test_region <- function(r, class_col, score_col) {
  x <- mal[mal$atlas_region == r, ]
  y <- mal[mal$atlas_region == ref_region, ]
  if (nrow(x) < 5 || nrow(y) < 5) return(data.frame(atlas_region = r, n = nrow(x),
                                                     p_fisher = NA_real_, p_wilcox_score = NA_real_))
  tab <- matrix(c(sum(x[[class_col]] == "doublet"), sum(x[[class_col]] != "doublet"),
                  sum(y[[class_col]] == "doublet"), sum(y[[class_col]] != "doublet")),
                nrow = 2, byrow = TRUE)
  data.frame(atlas_region = r, n = nrow(x),
             pct_doublet = 100 * mean(x[[class_col]] == "doublet"),
             pct_doublet_epithelial = 100 * mean(y[[class_col]] == "doublet"),
             p_fisher = fisher.test(tab)$p.value,
             p_wilcox_score = wilcox.test(x[[score_col]], y[[score_col]])$p.value)
}

tests <- bind_rows(
  bind_rows(lapply(regions_test, test_region, "class_per_sample", "score_per_sample")) %>%
    mutate(mode = "per_sample"),
  bind_rows(lapply(regions_test, test_region, "class_pooled", "score_pooled")) %>%
    mutate(mode = "pooled")
) %>%
  group_by(mode) %>%
  mutate(padj_fisher = p.adjust(p_fisher, "BH"),
         padj_wilcox_score = p.adjust(p_wilcox_score, "BH")) %>%
  ungroup()
write.csv(tests, "TABLE_scDblFinder_v2_tests_vs_Epithelial_malignant.csv", row.names = FALSE)
message("\nTests (Malignant, cada region vs Epithelial-Malignant):")
print(as.data.frame(tests))

# =============================================================================
# PASO 5 -- FIGURAS
# =============================================================================
plot_pct <- summ %>%
  pivot_longer(c(pct_doublet_per_sample, pct_doublet_pooled),
               names_to = "mode", values_to = "pct_doublet") %>%
  mutate(mode = recode(mode, pct_doublet_per_sample = "per_sample (recomendado)",
                       pct_doublet_pooled = "pooled (sensibilidad)"))
p_pct <- ggplot(plot_pct, aes(x = atlas_region, y = pct_doublet, fill = malignancy)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  facet_wrap(~ mode) +
  labs(title = "% de celulas clasificadas como doblete (scDblFinder, tumor + immune)",
       subtitle = "El % absoluto depende de la tasa esperada (dbr); comparar entre regiones, no con una tasa real",
       x = NULL, y = "% doublets", fill = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot_multi(p_pct, "figures_scDblFinder/BARPLOT_scDblFinder_v2_pct_by_region", width = 11, height = 5.5)

# Score (no depende de dbr), con las celulas immune como referencia
imm_scores <- res %>% filter(compartment == "Immune") %>%
  transmute(atlas_region = "Immune (referencia)", malignancy = "Reference",
            score_per_sample, score_pooled)
plot_score <- bind_rows(tum %>% select(atlas_region, malignancy, score_per_sample, score_pooled),
                        imm_scores) %>%
  pivot_longer(c(score_per_sample, score_pooled), names_to = "mode", values_to = "score") %>%
  mutate(mode = recode(mode, score_per_sample = "per_sample (recomendado)",
                       score_pooled = "pooled (sensibilidad)"))
p_score <- ggplot(plot_score, aes(x = atlas_region, y = score, fill = malignancy)) +
  geom_boxplot(position = position_dodge(0.8), outlier.size = 0.4, width = 0.7) +
  facet_wrap(~ mode) +
  labs(title = "Score de doblete (scDblFinder) por atlas_region",
       subtitle = "Independiente de la tasa esperada; immune = referencia",
       x = NULL, y = "scDblFinder.score", fill = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot_multi(p_score, "figures_scDblFinder/BOXPLOT_scDblFinder_v2_score_by_region", width = 11, height = 5.5)

message("\n============================================================")
message("LISTO:")
message("  TABLE_scDblFinder_v2_per_cell.csv")
message("  TABLE_scDblFinder_v2_rate_by_sample.csv")
message("  TABLE_scDblFinder_v2_tumor_x_atlas_region.csv")
message("  TABLE_scDblFinder_v2_summary_by_region.csv")
message("  TABLE_scDblFinder_v2_immune_baseline.csv")
message("  TABLE_scDblFinder_v2_tests_vs_Epithelial_malignant.csv")
message("  figures_scDblFinder/BARPLOT_scDblFinder_v2_pct_by_region.pdf/.svg/.tiff")
message("  figures_scDblFinder/BOXPLOT_scDblFinder_v2_score_by_region.pdf/.svg/.tiff")
message("============================================================")
