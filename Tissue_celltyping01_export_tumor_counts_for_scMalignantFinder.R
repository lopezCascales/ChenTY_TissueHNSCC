# =============================================================================
# EXPORT TUMOR COUNTS -> matrix/features/barcodes/metadata for scMalignantFinder
# =============================================================================
# Corre esto en R, en el mismo servidor donde tienes el .rds del tumor.
# Solo exporta la matriz cruda (counts) + metadata; no necesita paquetes
# de Python ni conversion directa a h5ad (eso se hace en el script 02, en
# Python, para evitar dependencias tipo SeuratDisk que a veces fallan con
# objetos Seurat v5).

library(Seurat)
library(Matrix)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

sObj <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")

# --- Revisa el nombre real de la columna de celltype en tu metadata ---
print(colnames(sObj@meta.data))
CELLTYPE_COL <- "CelltypeBEDB"   # <-- ajusta si el nombre real es distinto

# scMalignantFinder recomienda correr sobre un subset biologicamente
# relevante (p.ej. solo celulas epiteliales/tumorales). Como en este
# dataset "en principio" todas deberian ser celulas tumorales, por
# defecto se exportan TODAS las celulas. Si quieres restringir primero
# a un compartimento (p.ej. epitelial), descomenta y ajusta:
#
# sObj <- subset(sObj, subset = get(CELLTYPE_COL) %in% c("Epithelial", "Tumor"))

DefaultAssay(sObj) <- "RNA"

 [1] "orig.ident"         "nCount_RNA"         "nFeature_RNA"      
 [4] "percentMT"          "percentRIBO"        "sample"            
 [7] "batch"              "status"             "cells"             
[10] "RNA_snn_res.0.8"    "seurat_clusters"    "S.Score"           
[13] "G2M.Score"          "Phase"              "old.ident"         
[16] "CC.Difference"      "nCount_SCT"         "nFeature_SCT"      
[19] "SCT_snn_res.0.8"    "singleRlabels_main" "singleRlabels_fine"
> 
DefaultAssay(sObj) <- "RNA"

# Seurat v5: los counts crudos viven en el layer "counts"
counts <- GetAssayData(sObj, layer = "counts")  # genes x celulas

dir.create("scMalignantFinder_input", showWarnings = FALSE)

writeMM(counts, file.path("scMalignantFinder_input", "matrix.mtx"))
write.table(rownames(counts),
            file.path("scMalignantFinder_input", "features.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(colnames(counts),
            file.path("scMalignantFinder_input", "barcodes.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
write.csv(sObj@meta.data,
          file.path("scMalignantFinder_input", "metadata.csv"))

message("Exportado a ./scMalignantFinder_input/ :")
message("  matrix.mtx  (", nrow(counts), " genes x ", ncol(counts), " celulas)")
message("  features.tsv, barcodes.tsv, metadata.csv")
NULL
Exportado a ./scMalignantFinder_input/ :
  matrix.mtx  (24370 genes x 1997 celulas)
  features.tsv, barcodes.tsv, metadata.csv
