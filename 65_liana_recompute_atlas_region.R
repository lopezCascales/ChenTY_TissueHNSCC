# =============================================================================
# LIANA (CellPhoneDB) -- recalculado sobre los objetos YA MAPEADOS al atlas
# =============================================================================
# En vez de reusar las tablas LIANA viejas (agregadas por par de celltype,
# sin poder cruzar con la region del atlas), se recalcula liana DIRECTAMENTE
# sobre niche_mapped, usando un grouping que ya incorpora la region del
# atlas para Tumor:
#   - Tumor-Epithelial     (celulas tumor que cayeron en "Epithelial")
#   - Tumor-Nonepithelial  (celulas tumor que cayeron en T cells/Myeloid/
#                            Fibroblasts -- la dispersion "rara" del atlas)
#   - consensus_celltype   (Masopust) para TODAS las celulas immune (Bcell,
#                            Monocyte14/16, TRM, TEX_int, etc.)
#
# Se replica el mismo split que tus tablas originales (meta_niche /
# nonmeta_niche), pero ahora DENTRO de niche_mapped (status ya esta en sus
# metadatos), para comparacion directa.
#
# Metodo: solo "cellphonedb" dentro de liana (coincide con tus tablas
# originales, "Liana_cellphonedb_..."), para mantener runtime razonable --
# liana por defecto corre varios metodos a la vez, mucho mas lento.

library(Seurat)
library(SingleCellExperiment)
library(liana)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

dir.create("figures_liana", showWarnings = FALSE)
dir.create("liana_results", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 10, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

PVAL_CUTOFF <- 0.05

# =============================================================================
# PASO 1: cargar niche_mapped y construir el grouping atlas-informado
# =============================================================================
niche_mapped <- readRDS("reference_atlas/query_niche_mapped.rds")

niche_mapped$liana_group <- ifelse(
  niche_mapped$compartment == "Tumor",
  ifelse(niche_mapped$predicted.atlas_subcluster == "Epithelial",
         "Tumor-Epithelial", "Tumor-Nonepithelial"),
  as.character(niche_mapped$celltype_own)   # consensus_celltype (Masopust) para immune
)

message("Distribucion de liana_group (todas las celulas de Niche):")
print(table(niche_mapped$liana_group))

# =============================================================================
# PASO 2: funcion para correr liana (cellphonedb) sobre un subset
# =============================================================================
run_liana_cellphonedb <- function(seurat_subset, label) {
  message("\n========== LIANA (cellphonedb) -- ", label, " (", ncol(seurat_subset), " celulas) ==========")
  Idents(seurat_subset) <- seurat_subset$liana_group
  DefaultAssay(seurat_subset) <- "RNA"

  # IMPORTANTE: convertir el assay a clase "Assay" legacy NO fue suficiente
  # (confirmado -- el error persiste). El problema esta en GetAssayData()
  # de SeuratObject en si (el argumento slot ya no existe, sea cual sea la
  # clase del assay). Solucion robusta: convertir a SingleCellExperiment,
  # que liana tambien soporta nativamente y que usa assay() (de
  # SummarizedExperiment), no GetAssayData() -- evita el problema de raiz
  # en vez de intentar rodearlo.
  seurat_subset[["RNA"]] <- as(seurat_subset[["RNA"]], "Assay")   # se mantiene por si acaso, no estorba
  sce_subset <- as.SingleCellExperiment(seurat_subset)

  res <- liana_wrap(sce_subset, method = c("cellphonedb"), resource = "Consensus",
                     idents_col = "liana_group")
  # IMPORTANTE: con UN solo metodo, liana_wrap() devuelve la tabla
  # DIRECTAMENTE (un tibble), no una lista con $cellphonedb dentro -- eso
  # solo ocurre si se piden varios metodos a la vez. res YA es la tabla.
  res_df <- res
  res_df$condition <- label

  message("Columnas devueltas por liana para '", label, "': ", paste(colnames(res_df), collapse = ", "))

  saveRDS(res, paste0("liana_results/liana_raw_", label, ".rds"))
  write.csv(res_df, paste0("liana_results/TABLE_liana_cellphonedb_", label, ".csv"), row.names = FALSE)
  res_df
}

# =============================================================================
# PASO 3: correr para metastasis y nonmetastasis DENTRO de Niche (mismo
# split que tus tablas originales)
# =============================================================================
niche_meta_cells    <- colnames(niche_mapped)[niche_mapped$status == "metastasis"]
niche_nonmeta_cells <- colnames(niche_mapped)[niche_mapped$status == "nonmetastasis"]

liana_meta    <- run_liana_cellphonedb(subset(niche_mapped, cells = niche_meta_cells),    "meta_niche_atlasRegion")
liana_nonmeta <- run_liana_cellphonedb(subset(niche_mapped, cells = niche_nonmeta_cells), "nonmeta_niche_atlasRegion")

liana_all <- bind_rows(liana_meta, liana_nonmeta)
write.csv(liana_all, "liana_results/TABLE_liana_cellphonedb_atlasRegion_combined.csv", row.names = FALSE)

# =============================================================================
# PASO 4: Tumor-Epithelial vs Tumor-Nonepithelial -- ¿tienen socios/ligandos
# distintos? (la pregunta original, ahora respondida via liana real)
# =============================================================================
message("\nColumnas devueltas por liana (revisar nombre exacto de p-valor):")
print(colnames(liana_all))

# NOTA: liana_wrap(method="cellphonedb") devuelve columnas propias de
# liana (normalmente incluye pvalue -- puede variar ligeramente segun
# version del paquete). Se detecta automaticamente; si falla, mirar el
# listado de arriba y fijar pval_col a mano.
pval_col <- intersect(c("pvalue", "cellphonedb.pvalue", "pval"), colnames(liana_all))[1]
if (is.na(pval_col)) stop("No se encontro columna de p-valor en el output de liana -- revisa colnames(liana_all) arriba y ajusta pval_col a mano.")
message("Usando columna de p-valor: ", pval_col)

tumor_region_pairs <- liana_all %>%
  filter((source %in% c("Tumor-Epithelial", "Tumor-Nonepithelial")) |
         (target %in% c("Tumor-Epithelial", "Tumor-Nonepithelial"))) %>%
  filter(.data[[pval_col]] < PVAL_CUTOFF)

write.csv(tumor_region_pairs, "liana_results/TABLE_liana_Tumor_epithelial_vs_nonepithelial_pairs.csv", row.names = FALSE)

message("\nN interacciones significativas, Tumor-Epithelial vs Tumor-Nonepithelial:")
print(table(
  ifelse(tumor_region_pairs$source %in% c("Tumor-Epithelial", "Tumor-Nonepithelial"),
         tumor_region_pairs$source, tumor_region_pairs$target),
  tumor_region_pairs$condition
))

# --- Bcell, con el grouping actualizado (consensus_celltype ya incluye Bcell) --
bcell_pairs_new <- liana_all %>%
  filter(source == "Bcell" | target == "Bcell") %>%
  filter(.data[[pval_col]] < PVAL_CUTOFF)
write.csv(bcell_pairs_new, "liana_results/TABLE_liana_Bcell_pairs_atlasRegion.csv", row.names = FALSE)

message("\nN interacciones Bcell significativas (grouping actualizado): ", nrow(bcell_pairs_new))

message("\n============================================================")
message("LISTO:")
message("  liana_results/TABLE_liana_cellphonedb_atlasRegion_combined.csv")
message("  liana_results/TABLE_liana_Tumor_epithelial_vs_nonepithelial_pairs.csv")
message("  liana_results/TABLE_liana_Bcell_pairs_atlasRegion.csv")
message("  liana_results/liana_raw_meta_niche_atlasRegion.rds / nonmeta_niche_atlasRegion.rds")
message("============================================================")
