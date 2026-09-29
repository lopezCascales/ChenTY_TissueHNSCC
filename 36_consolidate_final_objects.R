# =============================================================================
# CONSOLIDAR OBJETOS FINALES -- TUMOR e IMMUNE, con todas las variables
# de agrupacion ya calculadas, listos para reusar sin recalcular nada
# =============================================================================
# Este script NO recalcula ningun celltyping/module score/DE -- solo carga
# los objetos ya anotados por scripts anteriores, les anade las columnas de
# agrupacion (group4, niche_group, niche_status_malig, group6) que hasta
# ahora se recalculaban dentro de cada script individual, y guarda un unico
# .rds "final" por compartimento.

library(Seurat)
library(dplyr)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

NICHE_COL     <- "sample"                        # "Niche" / "Nonniche"
STATUS_COL    <- "status"                        # "metastasis" / "nonmetastasis"
MALIGNANT_COL <- "scMalignantFinder_prediction"  # "Malignant" / "Normal" (solo tumor)

# =============================================================================
# TUMOR
# =============================================================================
tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

stopifnot(all(c(NICHE_COL, STATUS_COL, MALIGNANT_COL) %in% colnames(tumor@meta.data)))

# group4: malignancy x status (4 niveles)
tumor@meta.data$group4 <- paste0(as.character(tumor@meta.data[[MALIGNANT_COL]]), " - ",
                                  as.character(tumor@meta.data[[STATUS_COL]]))
group4_levels <- c("Malignant - metastasis", "Malignant - nonmetastasis",
                    "Normal - metastasis",    "Normal - nonmetastasis")
tumor@meta.data$group4 <- factor(tumor@meta.data$group4,
                                  levels = group4_levels[group4_levels %in% unique(tumor@meta.data$group4)])

# niche_group: niche x status (4 niveles)
tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data[[NICHE_COL]]), " - ",
                                       as.character(tumor@meta.data[[STATUS_COL]]))
niche_group_levels <- c("Niche - metastasis", "Niche - nonmetastasis",
                         "Nonniche - metastasis", "Nonniche - nonmetastasis")
tumor@meta.data$niche_group <- factor(tumor@meta.data$niche_group,
                                       levels = niche_group_levels[niche_group_levels %in% unique(tumor@meta.data$niche_group)])

# niche_status_malig: niche x status x malignancy (hasta 8 niveles)
tumor@meta.data$niche_status_malig <- paste0(
  as.character(tumor@meta.data[[NICHE_COL]]), " - ",
  as.character(tumor@meta.data[[STATUS_COL]]), " - ",
  as.character(tumor@meta.data[[MALIGNANT_COL]])
)

# group6: niche completo x status x malignancy DENTRO de Niche; solo
# niche x status (sin dividir por malignidad) para Nonniche
niche_val  <- as.character(tumor@meta.data[[NICHE_COL]])
status_val <- as.character(tumor@meta.data[[STATUS_COL]])
malig_val  <- as.character(tumor@meta.data[[MALIGNANT_COL]])
tumor@meta.data$group6 <- ifelse(
  niche_val == "Niche",
  paste0("Niche - ", status_val, " - ", malig_val),
  paste0(niche_val, " - ", status_val)
)
group6_levels <- c(
  "Niche - metastasis - Malignant", "Niche - metastasis - Normal",
  "Niche - nonmetastasis - Malignant", "Niche - nonmetastasis - Normal",
  "Nonniche - metastasis", "Nonniche - nonmetastasis"
)
tumor@meta.data$group6 <- factor(tumor@meta.data$group6,
                                  levels = group6_levels[group6_levels %in% unique(tumor@meta.data$group6)])

message("=== TUMOR -- columnas de agrupacion anadidas ===")
message("group4:"); print(table(tumor@meta.data$group4))
message("niche_group:"); print(table(tumor@meta.data$niche_group))
message("niche_status_malig:"); print(table(tumor@meta.data$niche_status_malig))
message("group6:"); print(table(tumor@meta.data$group6))

saveRDS(tumor, "Tumor_FINAL_annotated.rds")
message("Guardado: Tumor_FINAL_annotated.rds\n")

# =============================================================================
# IMMUNE
# =============================================================================
# Se parte de Immune_6samples_consensusCelltype.rds (script 14), que ya
# incluye Azimuth/CellTypist/SingleR/Masopust (script 03) + consensus_celltype
# (script 14). Si en tu carpeta esta en otra ruta (p.ej. notClassified/TUMOR/),
# ajusta la linea de abajo.
immune <- readRDS("Immune_6samples_consensusCelltype.rds")

stopifnot(all(c(NICHE_COL, STATUS_COL) %in% colnames(immune@meta.data)))

# niche_group: niche x status (4 niveles) -- unica variable de agrupacion
# compuesta que aplica al compartimento immune (no hay malignancy aqui)
immune@meta.data$niche_group <- paste0(as.character(immune@meta.data[[NICHE_COL]]), " - ",
                                        as.character(immune@meta.data[[STATUS_COL]]))
immune@meta.data$niche_group <- factor(immune@meta.data$niche_group,
                                        levels = niche_group_levels[niche_group_levels %in% unique(immune@meta.data$niche_group)])

message("=== IMMUNE -- columnas de agrupacion anadidas ===")
message("niche_group:"); print(table(immune@meta.data$niche_group))
if ("consensus_celltype" %in% colnames(immune@meta.data)) {
  message("consensus_celltype (top 10):")
  print(head(sort(table(immune@meta.data$consensus_celltype), decreasing = TRUE), 10))
}

saveRDS(immune, "Immune_FINAL_annotated.rds")
message("Guardado: Immune_FINAL_annotated.rds\n")

# =============================================================================
# RESUMEN
# =============================================================================
message("============================================================")
message("LISTO. A partir de ahora, cualquier script nuevo puede simplemente:")
message('  tumor  <- readRDS("Tumor_FINAL_annotated.rds")')
message('  immune <- readRDS("Immune_FINAL_annotated.rds")')
message("sin necesidad de recalcular group4/niche_group/niche_status_malig/group6,")
message("ni de re-derivar consensus_celltype -- ya estan todas las columnas dentro.")
message("============================================================")
message("\nColumnas de metadata disponibles ahora:")
message("\nTUMOR:")
print(colnames(tumor@meta.data))
message("\nIMMUNE:")
print(colnames(immune@meta.data))
