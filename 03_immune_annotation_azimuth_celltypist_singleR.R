# =============================================================================
# IMMUNE CELL ANNOTATION -- Azimuth vs CellTypist vs SingleR (HPCA/Monaco/Blueprint)
# =============================================================================
# Prioridad baja segun tu mensaje, pero aqui tienes el esqueleto completo
# para correr las 3 aproximaciones y comparar resultados.
#
# Instalacion (una sola vez):
#   install.packages("BiocManager")
#   BiocManager::install(c("SingleR","celldex","SingleCellExperiment"))
#   remotes::install_github("satijalab/azimuth")   # o install.packages("Azimuth") si esta en CRAN
#   # CellTypist es Python -> se llama via reticulate (ver seccion B)

library(Seurat)
library(SingleR)
library(celldex)
library(SingleCellExperiment)
library(dplyr)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

sObj <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")
DefaultAssay(sObj) <- "RNA"

print(colnames(sObj@meta.data))

# Tu anotacion de referencia actual (15 celltypes, la que quieres contrastar
# contra Azimuth/CellTypist/SingleR):
CELLTYPE_COL <- "celltype_new_15types"
# Tambien existen "celltype" (subtipos Th asignados por umbral de module
# score: Treg/TH1/TH17/...) y "celltype_new_4types" (version mas gruesa),
# por si prefieres comparar contra esos en vez de, o ademas de, los 15 tipos.

GROUP_COL <- "status"   # metastasis / nonmetastasis, por si quieres cruzar
                         # la concordancia entre metodos tambien por grupo

# -----------------------------------------------------------------------
# A) Azimuth (Seurat)
# -----------------------------------------------------------------------
library(Azimuth)

# Elige la referencia mas cercana a tu tejido; "pbmcref" es sangre periferica,
# pero si tienes celulas infiltrantes de tumor puede que quieras otra
# referencia mas especifica si esta disponible.
sObj <- RunAzimuth(sObj, reference = "pbmcref")
# Las predicciones quedan en sObj$predicted.celltype.l1 / .l2 / .l3

# -----------------------------------------------------------------------
# B) CellTypist (via reticulate)
# -----------------------------------------------------------------------
library(reticulate)

# Setup (una sola vez), SIN conda -- usando pixi:
#   curl -fsSL https://pixi.sh/install.sh | bash        # si no tienes pixi
#   pixi init celltypist_env && cd celltypist_env
#   pixi add python=3.10
#   pixi add --pypi celltypist scanpy anndata
#   # El interprete de python queda en: celltypist_env/.pixi/envs/default/bin/python
#
# Si ya usaste el mismo pixi.toml del script 02 (que incluye celltypist),
# puedes apuntar directamente a esa ruta y saltarte este bloque.

use_python("~/LABMEMBERS/TSAIYING/TUMOR/.pixi/envs/default/bin/python",
           required = TRUE)   # <-- ajusta a la ruta real de tu entorno pixi

# IMPORTANTE: convert = FALSE evita que reticulate auto-convierta objetos
# Python (como el array numpy de adata$X) a objetos R en cuanto se accede
# con $. Sin esto, "adata$X" deja de ser un array numpy real y pierde sus
# metodos (.copy(), .setflags(), etc.), que es la causa raiz del error
# "ValueError: output array is read-only" / "$ operator is invalid for
# atomic vectors" que aparece si se intenta arreglar esto desde el lado R.
sc <- import("scanpy",     convert = FALSE)
ad <- import("anndata",    convert = FALSE)
np <- import("numpy",      convert = FALSE)
ct <- import("celltypist", convert = FALSE)

counts <- GetAssayData(sObj, layer = "counts")
mat    <- t(as.matrix(counts))

adata <- ad$AnnData(X = np$array(mat, dtype = "float32"))
adata$obs_names <- colnames(counts)
adata$var_names <- rownames(counts)

# Ahora adata$X sigue siendo un objeto Python de verdad, asi que esto
# funciona:
adata$X <- adata$X$copy()

sc$pp$normalize_total(adata, target_sum = 1e4)
sc$pp$log1p(adata)

# Modelo dedicado a inmune: "Immune_All_Low.pkl" (subtipos finos) o
# "Immune_All_High.pkl" (lineages amplios). Se descarga automaticamente
# la primera vez con: celltypist$models$download_models()
model <- ct$models$Model$load(model = "Immune_All_Low.pkl")
pred  <- ct$annotate(adata, model = model, majority_voting = TRUE)

# pred es un objeto Python (por convert = FALSE); aqui es donde SI
# queremos convertir a R, solo el resultado final que necesitamos:
majority_labels <- py_to_r(pred$predicted_labels$majority_voting$to_numpy())
sObj$celltypist_label <- as.character(majority_labels)

# -----------------------------------------------------------------------
# C) SingleR + celldex (HPCA, Monaco, Blueprint)
# -----------------------------------------------------------------------
sce <- as.SingleCellExperiment(sObj)

ref_hpca      <- celldex::HumanPrimaryCellAtlasData()
ref_monaco    <- celldex::MonacoImmuneData()      # el mas fino para subtipos inmunes
ref_blueprint <- celldex::BlueprintEncodeData()

pred_hpca      <- SingleR(test = sce, ref = ref_hpca,      labels = ref_hpca$label.main)
pred_monaco    <- SingleR(test = sce, ref = ref_monaco,    labels = ref_monaco$label.main)
pred_blueprint <- SingleR(test = sce, ref = ref_blueprint, labels = ref_blueprint$label.main)

sObj$singleR_hpca      <- pred_hpca$labels
sObj$singleR_monaco    <- pred_monaco$labels
sObj$singleR_blueprint <- pred_blueprint$labels

# -----------------------------------------------------------------------
# C2) Masopust-based celltyping (marker-score argmax)
# -----------------------------------------------------------------------
# Mismas firmas de Masopust et al. 2026 usadas en el script de violines
# (04_immune_markers_violins_overlap_ADAPTED.R). Aqui se usan para asignar
# a cada celula la firma con el score mas alto, como un "celltyping" mas,
# comparable a Azimuth/CellTypist/SingleR.

immune_sigs <- list(
  # Table 1
  "T naive"          = c("CCR7","SELL","CD27","CD28","IL7R","ITGAL"),
  "T effector"       = c("GZMB","PRF1","IFNG","CD40LG"),
  "T activated"      = c("CD69","IL2RA","MKI67","HLA-DRA","CD38"),
  "T memory"         = c("ITGAL","FAS","CD58","ITGA4"),
  # Table 2
  "CD8 SLEC"         = c("KLRG1","IL7R","TCF7","TBX21","CX3CR1","CD27","CD57"),
  "CD8 MPEC"         = c("IL7R","CD27","KLRG1","TCF7","TBX21","CXCR3"),
  "CD8 LLEC"         = c("KLRG1","IL7R","CX3CR1","GZMB"),
  # Table 3
  "CD4 TH1"          = c("CXCR3","TBX21","IFNG"),
  "CD4 TH2"          = c("GATA3","IL4","IL5","IL13","PTGDR2"),
  "CD4 TH17"         = c("RORC","IL17A","CCR6"),
  "CD4 Treg"         = c("FOXP3","IL2RA","IL7R","CTLA4","TNFRSF18"),
  "CD4 TFH"          = c("CXCR5","BCL6","PDCD1","ICOS"),
  # Table 4
  "TCM"              = c("SELL","CCR7","CD27","IL7R","TCF7"),
  "TEM"              = c("CX3CR1","GZMB","PRF1"),
  "TRM"              = c("CD69","ITGAE","ITGA1","CXCR6","KLF2"),
  "TSCM"             = c("FAS","CCR7","CD27","CD28","IL7R","SELL"),
  # Table 5
  "TPEX"             = c("PDCD1","TOX","TCF7","BCL6","SLAMF6","CXCR3",
                          "LEF1","CD28","ENTPD1","XCL1","CXCR5"),
  "TEX-int"          = c("PDCD1","TOX","HAVCR2","TBX21","GZMB","PRF1",
                          "IFNG","CX3CR1"),
  "TEX-term"         = c("PDCD1","TOX","HAVCR2","GZMB","ENTPD1","CD101",
                          "TCF7","SLAMF6"),
  # Table 6
  "MAIT"             = c("CD161","KLRB1","SLC4A10"),
  "gamma-delta T"    = c("TRDC","TRGC1","TRGC2","KLRD1"),
  "NKT"              = c("CD3E","NCAM1","KLRB1","NKG7"),
  "NK cells"         = c("NCAM1","FCGR3A","GNLY","NKG7","KLRD1",
                          "KLRB1","PRF1","GZMB")
)

# IMPORTANTE -- REPRODUCIBILIDAD: AddModuleScore() elige genes control al
# azar (via sample()) dentro de cada bin de expresion. Sin fijar una
# semilla, cada corrida de este script puede dar scores ligeramente
# distintos, lo que puede cambiar el argmax (masopust_celltype) de
# celulas "al limite" entre categorias -- y eso se propaga en cascada a
# consensus_celltype, composicion por grupo, y los dotplots de
# significancia. set.seed() aqui hace que el resultado sea identico en
# cada corrida.
set.seed(1234)

message("\nCalculando module scores para celltyping Masopust...")
for (sig_name in names(immune_sigs)) {
  genes_ok <- immune_sigs[[sig_name]][immune_sigs[[sig_name]] %in% rownames(sObj)]
  if (length(genes_ok) < 2) next
  col_name <- paste0("masopustScore_", gsub("[^A-Za-z0-9]", "_", sig_name))
  sObj <- AddModuleScore(sObj, features = list(genes_ok), nbin = 19, name = col_name)
}

masopust_score_cols <- grep("^masopustScore_.*1$", colnames(sObj@meta.data), value = TRUE)
names(masopust_score_cols) <- gsub("^masopustScore_|1$", "", masopust_score_cols) %>%
  gsub("_", " ", .) %>% trimws()

# Se escalan (z-score) los scores antes del argmax, porque firmas con
# distinto numero de genes/tipo de gen no son directamente comparables en
# escala cruda -- sin escalar, las firmas mas "ruidosas" tienden a dominar.
score_mat   <- sObj@meta.data[, masopust_score_cols, drop = FALSE]
score_mat_z <- scale(as.matrix(score_mat))
colnames(score_mat_z) <- names(masopust_score_cols)

sObj$masopust_celltype       <- names(masopust_score_cols)[apply(score_mat_z, 1, which.max)]
sObj$masopust_celltype_score <- apply(score_mat_z, 1, max)

message("Distribucion celltyping Masopust:")
print(table(sObj$masopust_celltype))

# -----------------------------------------------------------------------
# D) Tabla comparativa entre metodos + tu anotacion de referencia (15 celltypes)
# -----------------------------------------------------------------------
comp_cols <- c(CELLTYPE_COL, "predicted.celltype.l2", "celltypist_label",
               "singleR_hpca", "singleR_monaco", "singleR_blueprint",
               "masopust_celltype")
comp_cols <- comp_cols[comp_cols %in% colnames(sObj@meta.data)]

comp <- sObj@meta.data[, c(comp_cols, GROUP_COL)]
write.csv(comp, "TABLE_immune_annotation_comparison.csv")

# Tablas de acuerdo (cross-tab) para cada par de metodos, con
# CELLTYPE_COL (tu referencia actual) siempre como primera columna de cada
# tabla, para que sea facil leer "cuanto coincide el metodo X con lo que ya
# tenias".
dir.create("annotation_agreement_tables", showWarnings = FALSE)
pairs <- combn(comp_cols, 2, simplify = FALSE)
pairs <- lapply(pairs, function(p) {
  if (CELLTYPE_COL %in% p && p[1] != CELLTYPE_COL) rev(p) else p
})
for (pair in pairs) {
  tab <- table(comp[[pair[1]]], comp[[pair[2]]])
  fn  <- sprintf("annotation_agreement_tables/TABLE_agreement_%s_vs_%s.csv",
                 pair[1], pair[2])
  write.csv(tab, fn)
}

# -----------------------------------------------------------------------
# E) Acuerdo global (% de celulas donde cada metodo coincide con tu
#    referencia CELLTYPE_COL), en total y por status (metastasis/nonmeta)
# -----------------------------------------------------------------------
# IMPORTANTE: cada metodo usa su propio vocabulario de etiquetas
# (Azimuth: "CD4 TCM", "Treg"...; CellTypist: sus propias clases;
# SingleR/celldex: "T cells", "CD8+ T-cells"...; Masopust: "CD4 TH1",
# "TRM", "NK cells"...; tu celltype_new_15types: el tuyo propio). Una
# comparacion por igualdad EXACTA de texto (como la de abajo) va a marcar
# como "desacuerdo" cosas que en realidad son el mismo tipo celular con
# otro nombre. Antes de confiar en el % de acuerdo, arma un diccionario de
# equivalencias y remapea las etiquetas a una nomenclatura comun. Ejemplo
# de arranque (ajusta a tus categorias reales):
#
# label_map <- c(
#   "CD4 TH1" = "Th1", "CD4 TH17" = "Th17", "CD4 TFH" = "Tfh",
#   "CD4 Treg" = "Treg", "CD4 TH2" = "Th2",
#   "NK cells" = "NK", "MAIT" = "MAIT", "gamma-delta T" = "gdT",
#   "T naive" = "Naive T", "T memory" = "Memory T"
# )
# comp$masopust_celltype_mapped <- dplyr::recode(comp$masopust_celltype, !!!label_map)
# # repite para las demas columnas antes de calcular agreement

other_cols <- setdiff(comp_cols, CELLTYPE_COL)

agreement_overall <- sapply(other_cols, function(cc) {
  mean(as.character(comp[[CELLTYPE_COL]]) == as.character(comp[[cc]]),
       na.rm = TRUE)
})

agreement_by_status <- comp %>%
  group_by(.data[[GROUP_COL]]) %>%
  summarise(across(all_of(other_cols),
                    ~ mean(as.character(.x) == as.character(.data[[CELLTYPE_COL]]),
                           na.rm = TRUE)))

write.csv(data.frame(method = names(agreement_overall),
                      pct_agreement_with_reference = round(agreement_overall*100, 1)),
          "TABLE_agreement_overall_pct.csv", row.names = FALSE)
write.csv(agreement_by_status, "TABLE_agreement_by_status_pct.csv", row.names = FALSE)

saveRDS(sObj, "Immune_6samples_multiAnnotated.rds")
message("Listo:")
message("  TABLE_immune_annotation_comparison.csv")
message("  TABLE_agreement_overall_pct.csv")
message("  TABLE_agreement_by_status_pct.csv")
message("  annotation_agreement_tables/  (cross-tabs por par de metodos)")
message("  Immune_6samples_multiAnnotated.rds")

# =============================================================================
# F) FIGURAS DE COMPARACION DE CELLTYPING (PDF + SVG + TIFF, vectoriales)
# =============================================================================
library(ggplot2)
library(svglite)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(tidyr)
library(tibble)

dir.create("figures_celltyping_comparison", showWarnings = FALSE)

# --- Helpers para exportar cada figura en los 3 formatos -------------------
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

# -----------------------------------------------------------------------
# F1) Heatmap de acuerdo por pares -- TODOS los metodos entre si
#     (incluye la referencia CELLTYPE_COL como un metodo mas)
# -----------------------------------------------------------------------
all_methods <- comp_cols
agree_mat <- matrix(NA_real_, nrow = length(all_methods), ncol = length(all_methods),
                     dimnames = list(all_methods, all_methods))
for (i in all_methods) for (j in all_methods) {
  agree_mat[i, j] <- mean(as.character(comp[[i]]) == as.character(comp[[j]]),
                           na.rm = TRUE) * 100
}

draw_agree_ht <- function() {
  draw(
    Heatmap(
      agree_mat, name = "% agreement",
      col = colorRamp2(c(0, 50, 100), c("#377EB8", "white", "#E41A1C")),
      cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(sprintf("%.0f", agree_mat[i, j]), x, y, gp = gpar(fontsize = 9))
      },
      cluster_rows = TRUE, cluster_columns = TRUE,
      row_names_gp = gpar(fontsize = 10), column_names_gp = gpar(fontsize = 10),
      column_title = "Pairwise %% label agreement across celltyping methods",
      column_title_gp = gpar(fontsize = 12, fontface = "bold")
    )
  )
}
save_heatmap_multi(draw_agree_ht,
                    "figures_celltyping_comparison/HEATMAP_pairwise_agreement",
                    width = 9, height = 8)

# -----------------------------------------------------------------------
# F2) Heatmap tipo "confusion matrix" -- cada metodo vs tu referencia
#     (normalizado por fila: % de cada celltype de referencia que cada
#     metodo asigna a cada una de sus propias etiquetas)
# -----------------------------------------------------------------------
for (cc in other_cols) {
  tab     <- table(comp[[CELLTYPE_COL]], comp[[cc]])
  tab_pct <- prop.table(tab, margin = 1) * 100
  df <- as.data.frame(tab_pct)
  colnames(df) <- c("reference", "method_label", "pct")

  # N total de celulas de cada celltype de referencia (el denominador de
  # cada fila, ya que el heatmap esta normalizado por fila) -- se anade
  # al nombre de la fila para que se vea junto al porcentaje.
  row_n <- rowSums(tab)
  df <- df %>%
    mutate(reference_n = paste0(as.character(reference), " (n=", row_n[as.character(reference)], ")"))

  # Reordenamos el factor para que conserve el orden original de "reference"
  df$reference_n <- factor(df$reference_n,
                            levels = paste0(levels(df$reference), " (n=", row_n[levels(df$reference)], ")"))

  p_conf <- ggplot(df, aes(x = method_label, y = reference_n, fill = pct)) +
    geom_tile(color = "white") +
    geom_text(aes(label = ifelse(pct > 0, sprintf("%.0f", pct), "")), size = 2.5) +
    scale_fill_gradient(low = "white", high = "#D94801", name = "% of\nreference\ncelltype") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title  = element_text(face = "bold", size = 11)) +
    labs(title = paste0(CELLTYPE_COL, " vs ", cc), x = cc,
         y = paste0(CELLTYPE_COL, " (n celulas por fila)"))

  save_ggplot_multi(p_conf,
    sprintf("figures_celltyping_comparison/HEATMAP_confusion_%s_vs_%s", CELLTYPE_COL, cc),
    width = 9, height = 7)
}

# -----------------------------------------------------------------------
# F3) Barplot apilado -- composicion celular (%) segun cada metodo
# -----------------------------------------------------------------------
comp_long <- comp %>%
  dplyr::select(all_of(comp_cols)) %>%
  mutate(across(everything(), as.character)) %>%
  mutate(cell_id = dplyr::row_number()) %>%
  pivot_longer(-cell_id, names_to = "method", values_to = "label")

comp_prop <- comp_long %>%
  count(method, label) %>%
  group_by(method) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup()

p_comp <- ggplot(comp_prop, aes(x = method, y = pct, fill = label)) +
  geom_col(position = "stack", width = 0.7, color = "white", linewidth = 0.2) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "right",
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 8)) +
  labs(title = "Cell type composition by annotation method",
       x = NULL, y = "% of cells", fill = "Cell type")

save_ggplot_multi(p_comp, "figures_celltyping_comparison/BARPLOT_composition_by_method",
                   width = 10, height = 7)

# -----------------------------------------------------------------------
# F4) (Opcional) Diagrama de flujo (alluvial/Sankey) entre metodos
#     Requiere: install.packages("ggalluvial")
# -----------------------------------------------------------------------
if (requireNamespace("ggalluvial", quietly = TRUE)) {
  library(ggalluvial)

  alluvial_cols <- c(CELLTYPE_COL, "masopust_celltype", "celltypist_label", "singleR_monaco")
  alluvial_cols <- alluvial_cols[alluvial_cols %in% colnames(comp)]

  if (length(alluvial_cols) >= 2) {
    df_alluvial <- comp %>%
      dplyr::select(all_of(alluvial_cols)) %>%
      dplyr::count(dplyr::across(dplyr::everything()), name = "freq")

    p_alluvial <- ggplot(df_alluvial,
                          aes(axis1 = .data[[alluvial_cols[1]]],
                              axis2 = .data[[alluvial_cols[min(2, length(alluvial_cols))]]],
                              y = freq)) +
      geom_alluvium(aes(fill = .data[[alluvial_cols[1]]]), width = 1/8) +
      geom_stratum(width = 1/8, fill = "grey90", color = "grey40") +
      geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.3) +
      scale_x_discrete(limits = alluvial_cols[1:min(2, length(alluvial_cols))],
                        expand = c(.05, .05)) +
      theme_minimal(base_size = 10) +
      theme(legend.position = "none") +
      labs(title = "Cell type flow across annotation methods", y = "N cells")

    save_ggplot_multi(p_alluvial,
                       "figures_celltyping_comparison/ALLUVIAL_celltype_flow",
                       width = 12, height = 8)
  }
} else {
  message("(Opcional) install.packages('ggalluvial') para generar tambien ",
          "el diagrama de flujo entre metodos.")
}

message("\nFiguras guardadas en ./figures_celltyping_comparison/ (.pdf + .svg + .tiff):")
message("  HEATMAP_pairwise_agreement")
message("  HEATMAP_confusion_", CELLTYPE_COL, "_vs_*  (uno por cada metodo)")
message("  BARPLOT_composition_by_method")
message("  ALLUVIAL_celltype_flow  (si ggalluvial esta instalado)")

# =============================================================================
# G) HEATMAP COMPARATIVO POR METODO -- Overall + metastasis + nonmetastasis
# =============================================================================
# El barplot de composicion (F3) y el alluvial (F4) se vuelven ilegibles
# cuando hay muchas categorias de celltype con colores parecidos. Este
# heatmap es la alternativa: un heatmap por metodo, filas = celltypes de
# ESE metodo (con su propio vocabulario), columnas = Overall / metastasis
# / nonmetastasis, valores normalizados 0-1 por fila (dividido por el
# maximo de esa fila) para que se vea claramente en que grupo esta
# enriquecido cada celltype, con el mismo estilo de escala azul-blanco-rojo
# 0-1 y clustering de filas que un heatmap de scores tipico.

for (cc in comp_cols) {
  overall_tab <- comp %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp)) %>%
    count(.label_tmp) %>%
    mutate(pct = n / sum(n) * 100, group = "Overall") %>%
    rename(label = .label_tmp)

  by_status_tab <- comp %>%
    mutate(.label_tmp = as.character(.data[[cc]]),
           .label_tmp = ifelse(is.na(.label_tmp), "Unassigned", .label_tmp),
           .status_tmp = as.character(.data[[GROUP_COL]])) %>%
    count(.status_tmp, .label_tmp) %>%
    group_by(.status_tmp) %>%
    mutate(pct = n / sum(n) * 100) %>%
    ungroup() %>%
    rename(label = .label_tmp, group = .status_tmp)

  df_method <- bind_rows(overall_tab %>% dplyr::select(label, group, pct),
                          by_status_tab %>% dplyr::select(label, group, pct))

  mat_method <- df_method %>%
    pivot_wider(names_from = group, values_from = pct, values_fill = 0) %>%
    column_to_rownames("label") %>%
    as.matrix()

  col_order <- c("Overall", "metastasis", "nonmetastasis")
  col_order <- col_order[col_order %in% colnames(mat_method)]
  mat_method <- mat_method[, col_order, drop = FALSE]
  mat_method <- mat_method[order(-rowSums(mat_method)), , drop = FALSE]  # mas abundantes arriba

  # --- G-raw) Heatmap SIN normalizar -- el % real de composicion, para
  #     leer directamente cual celltype es mayoritario en terminos
  #     absolutos (a diferencia del heatmap normalizado de abajo, que
  #     reescala cada fila 0-1 y por tanto NO sirve para comparar
  #     magnitudes absolutas entre celltypes)
  draw_ht_raw <- function() {
    draw(Heatmap(
      mat_method, name = "% of cells\n(real, sin\nnormalizar)",
      col = colorRamp2(c(0, max(mat_method) / 2, max(mat_method)),
                        c("white", "#FEE08B", "#E41A1C")),
      cluster_columns = FALSE,
      cluster_rows = FALSE,   # ya ordenado por abundancia, no por clustering
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 10, fontface = "bold"),
      column_title = paste0(cc, " -- composicion real (% sin normalizar)"),
      column_title_gp = gpar(fontsize = 12, fontface = "bold"),
      cell_fun = function(j, i, x, y, width, height, fill) {
        v <- mat_method[i, j]
        if (v > 0) grid.text(sprintf("%.0f", v), x, y, gp = gpar(fontsize = 7))
      },
      rect_gp = gpar(col = "white", lwd = 0.5)
    ))
  }
  save_heatmap_multi(draw_ht_raw,
    sprintf("figures_celltyping_comparison/HEATMAP_composition_RAW_%s", cc),
    width = 6, height = max(5, 0.22 * nrow(mat_method) + 2))

  # Normalizacion por fila (0-1), SOLO para el heatmap de abajo (patrones
  # de enriquecimiento relativo): sin esto, celltypes raros (pocas
  # celulas) quedarian invisibles al lado de los mas abundantes. OJO: en
  # este heatmap normalizado, un valor de 1 NO significa "mayoria" en
  # terminos absolutos, solo "el grupo donde ese celltype concreto es
  # relativamente mas frecuente". Para leer magnitudes absolutas, usa el
  # heatmap RAW de arriba.
  mat_norm <- t(apply(mat_method, 1, function(r) {
    if (max(r) == 0) return(r)
    r / max(r)
  }))
  colnames(mat_norm) <- colnames(mat_method)
  mat_norm <- mat_norm[order(-apply(mat_method, 1, sum)), , drop = FALSE]  # mas abundantes arriba

  draw_ht_method <- function() {
    draw(Heatmap(
      mat_norm, name = "% normalizado\n(0-1 por fila)",
      col = colorRamp2(c(0, 0.5, 1), c("#2166AC", "white", "#B2182B")),
      cluster_columns = FALSE,
      cluster_rows = TRUE,
      row_names_gp = gpar(fontsize = 8),
      column_names_gp = gpar(fontsize = 10, fontface = "bold"),
      column_title = paste0(cc, " -- composicion por celltype, normalizada"),
      column_title_gp = gpar(fontsize = 12, fontface = "bold"),
      rect_gp = gpar(col = "white", lwd = 0.5)
    ))
  }
  save_heatmap_multi(draw_ht_method,
    sprintf("figures_celltyping_comparison/HEATMAP_composition_normalized_%s", cc),
    width = 6, height = max(5, 0.22 * nrow(mat_norm) + 2))
}

message("\nHeatmaps comparativos por metodo guardados:")
message("  figures_celltyping_comparison/HEATMAP_composition_RAW_*.pdf/.svg/.tiff")
message("    (% real sin normalizar -- usa este para ver la mayoria absoluta)")
message("  figures_celltyping_comparison/HEATMAP_composition_normalized_*.pdf/.svg/.tiff")
message("    (normalizado 0-1 por fila -- usa este solo para patrones de enriquecimiento relativo)")
message("  (uno de cada por metodo: ", paste(comp_cols, collapse = ", "), ")")

# Sugerencia: como recomienda tu busqueda, quedate con tu anotacion actual
# (celltype_new_15types, basada en SingleR) si CellTypist y Azimuth
# coinciden razonablemente con ella en las poblaciones mayoritarias (mira
# TABLE_agreement_overall_pct.csv); si divergen mucho en subtipos concretos
# (revisa los cross-tabs en annotation_agreement_tables/), esos son los que
# vale la pena revisar a mano celula por celula.
