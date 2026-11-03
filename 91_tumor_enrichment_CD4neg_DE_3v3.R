# =============================================================================
# 91_tumor_enrichment_CD4neg_DE_3v3.R
# Enriquecimiento de celulas tumorales (CD3-CD4-CD8-) y DE meta vs nonmeta por niche,
# con criterio de concordancia a nivel de paciente (3 vs 3).
#
#  (1) Conteos tras quitar contaminacion inmune (reproduce 329/480 y 375/435):
#        A = "Tumor cell" (CD3-CD4-CD8-, script 73)
#        B = A + region de atlas "Epithelial" (script 72)  [sensibilidad, ver Numbat]
#  (2) limma celula a celula, meta vs nonmeta, DENTRO de Niche y DENTRO de Nonniche
#  (3) Concordancia por paciente: un gen solo califica como up/down si el signo del
#      cambio es el mismo en TODAS las parejas paciente-meta x paciente-nonmeta (3x3 = 9)
#  (la proyeccion UMAP sobre el atlas sin celulas T esta en 92_UMAP_projection_without_Tcells.R)
#
# Uso (desde CellTyping):   source("91_tumor_enrichment_CD4neg_DE_3v3.R")
# Variables de entorno opcionales:
#   PATIENT_COL  (defecto "orig.ident")   columna con el paciente en los objetos mapeados
#   TUMOR_DEF    ("A" o "B", defecto "A") definicion de celula tumoral para el DE
#   MIN_CELLS    (defecto 5)              celulas minimas por paciente y grupo
# Requiere: TABLE_CD3CD4CD8_per_cell.csv (73), reference_atlas/query_*_mapped.rds (60)
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(limma); library(ggplot2) })
count <- dplyr::count; select <- dplyr::select; filter <- dplyr::filter

PATIENT_COL <- Sys.getenv("PATIENT_COL", "orig.ident")
TUMOR_DEF   <- Sys.getenv("TUMOR_DEF", "A")
MIN_CELLS   <- as.integer(Sys.getenv("MIN_CELLS", "5"))
CUTOFFpadj <- 0.05; CUTOFFfc <- log2(1.1)
dir.create("DE_results", showWarnings = FALSE)

cls <- read.csv("TABLE_CD3CD4CD8_per_cell.csv", stringsAsFactors = FALSE)
reg_file <- "TABLE_marker_expression_tumor_atlas_region_knn.csv"
cls$atlas_region <- NA_character_
if (file.exists(reg_file)) {
  reg <- read.csv(reg_file, stringsAsFactors = FALSE)
  cls$atlas_region <- reg$atlas_region[match(cls$cell, reg$cell)]
}
cls$tumorA <- cls$classification == "Tumor cell"
cls$tumorB <- cls$tumorA & !is.na(cls$atlas_region) & cls$atlas_region == "Epithelial"

# ---- (1) conteos ----------------------------------------------------------------
cnt <- cls %>% group_by(niche, status) %>%
  summarise(total = n(), A_tumor_CD3neg_CD4neg_CD8neg = sum(tumorA),
            B_A_y_atlas_Epithelial = sum(tumorB), .groups = "drop")
message("\n=== (1) Celulas tumorales tras quitar contaminacion inmune ===")
print(as.data.frame(cnt), row.names = FALSE)
write.csv(cnt, "TABLE_tumor_enrichment_counts.csv", row.names = FALSE)

# ---- objetos mapeados -----------------------------------------------------------
objs <- list(Niche = readRDS("reference_atlas/query_niche_mapped.rds"),
             Nonniche = readRDS("reference_atlas/query_nonniche_mapped.rds"))
if (!PATIENT_COL %in% colnames(objs$Niche@meta.data))
  stop("No existe la columna '", PATIENT_COL, "'. Columnas disponibles: ",
       paste(colnames(objs$Niche@meta.data), collapse = ", "), "  -> PATIENT_COL=<columna>")

# ---- (2)+(3) DE por niche con concordancia 3 vs 3 -------------------------------
run_niche <- function(nm) {
  o <- objs[[nm]]; DefaultAssay(o) <- "RNA"
  keepc <- cls$cell[cls$niche == nm & cls[[paste0("tumor", TUMOR_DEF)]]]
  keepc <- intersect(keepc, colnames(o))
  o <- subset(o, cells = keepc)
  md <- o@meta.data; md$patient <- as.character(md[[PATIENT_COL]])
  md$grp <- ifelse(md$status == "metastasis", "meta", "nonmeta")
  pt <- md %>% count(patient, grp)
  message("\n=== ", nm, ": celulas por paciente y grupo (definicion ", TUMOR_DEF, ") ===")
  print(as.data.frame(pt), row.names = FALSE)
  ok <- pt %>% filter(n >= MIN_CELLS)
  pm <- ok$patient[ok$grp == "meta"]; pn <- ok$patient[ok$grp == "nonmeta"]
  message("pacientes meta: ", length(pm), " | nonmeta: ", length(pn),
          if (length(pm) != 3 || length(pn) != 3) "   <-- NO es 3 vs 3, revisa PATIENT_COL/MIN_CELLS" else "")
  o <- NormalizeData(o, verbose = FALSE)
  X <- GetAssayData(o, layer = "data")
  pct <- Matrix::rowMeans(GetAssayData(o, layer = "counts") > 0)
  genes <- names(pct)[pct >= 0.1]
  X <- X[genes, , drop = FALSE]

  grp <- factor(md$grp, levels = c("nonmeta", "meta"))
  fit <- eBayes(lmFit(as.matrix(X), model.matrix(~ grp)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  res <- data.frame(gene = rownames(tt), limma_logFC = tt$logFC, limma_pval = tt$P.Value,
                    limma_padj = tt$adj.P.Val, stringsAsFactors = FALSE)

  # media por paciente (expresion log-normalizada)
  pmean <- sapply(c(pm, pn), function(p) Matrix::rowMeans(X[, md$patient == p, drop = FALSE]))
  colnames(pmean) <- c(pm, pn)
  diffs <- sapply(pm, function(a) sapply(pn, function(b) pmean[, a] - pmean[, b]), simplify = "array")
  # diffs: gen x (pn) x (pm)  -> se aplana a gen x 9 parejas
  dmat <- matrix(diffs, nrow = nrow(pmean))
  rownames(dmat) <- rownames(pmean)
  res$n_pairs_total <- ncol(dmat)
  res$n_pairs_up    <- rowSums(dmat > 0)
  res$n_pairs_down  <- rowSums(dmat < 0)
  res$concordant_up   <- res$n_pairs_up   == ncol(dmat)
  res$concordant_down <- res$n_pairs_down == ncol(dmat)
  for (p in colnames(pmean)) res[[paste0("mean_", p)]] <- pmean[res$gene, p]
  res$sig_limma <- res$limma_padj < CUTOFFpadj & abs(res$limma_logFC) > CUTOFFfc
  res$qualifies <- res$sig_limma & ((res$limma_logFC > 0 & res$concordant_up) |
                                    (res$limma_logFC < 0 & res$concordant_down))
  res$direction <- ifelse(!res$qualifies, "NS/no concordante",
                          ifelse(res$limma_logFC > 0, "Up_meta", "Down_meta"))
  message(nm, ": n cells meta = ", sum(md$grp == "meta"), ", nonmeta = ", sum(md$grp == "nonmeta"),
          " | limma significativos: ", sum(res$sig_limma),
          " | concordantes 3v3: ", sum(res$qualifies),
          " (Up_meta ", sum(res$direction == "Up_meta"), ", Down_meta ", sum(res$direction == "Down_meta"), ")")
  base <- paste0("tumorCD4neg_", nm, "_meta_vs_nonmeta_def", TUMOR_DEF)
  write.csv(res %>% arrange(limma_padj), file.path("DE_results", paste0("TABLE_limma_", base, "_3v3.csv")), row.names = FALSE)
  write.csv(res %>% filter(qualifies) %>% arrange(limma_padj),
            file.path("DE_results", paste0("TABLE_limma_", base, "_3v3_concordant_only.csv")), row.names = FALSE)
  res
}
de <- lapply(names(objs), run_niche); names(de) <- names(objs)

# (la proyeccion UMAP sobre el atlas esta en 92_UMAP_projection_without_Tcells.R)
message("\nLISTO: TABLE_tumor_enrichment_counts.csv, DE_results/TABLE_limma_tumorCD4neg_*_3v3*.csv")
