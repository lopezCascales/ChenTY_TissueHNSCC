# =============================================================================
# 93_CD4_TCR_segment_usage.R
# Adaptacion de clonalAnalysis.R (seccion 5b) a las celulas CD4+ de HNSCC.
# IMPORTANTE: los datos son conteos de EXPRESION GENICA (SORT-seq 3'), no secuencias
# VDJ/CDR3. Por tanto NO se puede calcular tamano de clonotipo (Fig. 6F de Cancer Res).
# Lo que si se mide, como proxy descriptivo, en CD4+ T (CD3+CD4+CD8-) por niche x status:
#   - % de celulas con TRAC/TRBC detectado
#   - % de celulas con >=1 segmento TRBV / TRAV detectado
#   - uso de segmentos V (frecuencia relativa) y su diversidad Shannon por paciente
# Comparacion meta vs nonmeta a nivel de PACIENTE, un grafico para Niche y otro para Nonniche.
# Uso (desde CellTyping):  source("93_CD4_TCR_segment_usage.R")
# Requiere: TCRreceptors.txt (tabulado, sin cabecera: ENSG, simbolo, cadena),
#           reference_atlas/query_*_mapped.rds. Variables: PATIENT_COL (defecto orig.ident)
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(vegan) })
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count
PATIENT_COL <- Sys.getenv("PATIENT_COL", "orig.ident")
MIN_V_COUNTS <- 5   # conteos TRBV minimos por paciente para calcular Shannon

tcr <- read.delim("TCRreceptors.txt", header = FALSE, sep = "\t", strip.white = TRUE,
                  col.names = c("EnsemblID", "Symbol", "Chain"), stringsAsFactors = FALSE)
getcells <- function(path, niche) {
  o <- readRDS(path); DefaultAssay(o) <- "RNA"
  m <- GetAssayData(o, assay = "RNA", layer = "counts")
  pk <- function(g) { g <- intersect(g, rownames(m)); if (!length(g)) rep(FALSE, ncol(m)) else Matrix::colSums(m[g, , drop = FALSE] > 0) > 0 }
  cd3 <- pk(c("CD3D", "CD3E")); cd4 <- pk("CD4"); cd8 <- pk(c("CD8A", "CD8B"))
  keep <- which(cd3 & cd4 & !cd8)
  tg <- intersect(tcr$Symbol, rownames(m))
  message(niche, ": CD4 T (CD3+CD4+CD8-) = ", length(keep), " | genes TCR en el panel: ", length(tg))
  tm <- as.matrix(m[tg, keep, drop = FALSE])
  md <- o@meta.data[keep, ]
  list(meta = data.frame(cell = rownames(md), niche = niche, status = md$status, compartment = md$compartment,
                         patient = as.character(md[[PATIENT_COL]]), stringsAsFactors = FALSE), mat = tm)
}
L <- list(getcells("reference_atlas/query_niche_mapped.rds", "Niche"),
          getcells("reference_atlas/query_nonniche_mapped.rds", "Nonniche"))
meta <- bind_rows(lapply(L, `[[`, "meta"))
tg_all <- sort(unique(unlist(lapply(L, function(x) rownames(x$mat)))))
mat <- matrix(0, length(tg_all), nrow(meta), dimnames = list(tg_all, meta$cell)); k <- 0
for (x in L) { mat[rownames(x$mat), colnames(x$mat)] <- x$mat }
chain <- tcr$Chain[match(rownames(mat), tcr$Symbol)]
isC   <- grepl("^TR[ABDG]C", rownames(mat)); isTRBV <- grepl("^TRBV", rownames(mat)); isTRAV <- grepl("^TRAV", rownames(mat))
cat("Genes TCR detectados (>0 en alguna CD4 T):", paste(rownames(mat)[rowSums(mat) > 0], collapse = ", "), "\n")

meta$TRAC_or_TRBC <- colSums(mat[rownames(mat) %in% c("TRAC", "TRBC1", "TRBC2"), , drop = FALSE] > 0) > 0
meta$n_TRBV <- colSums(mat[isTRBV, , drop = FALSE] > 0); meta$n_TRAV <- colSums(mat[isTRAV, , drop = FALSE] > 0)
meta$TRBV_detected <- meta$n_TRBV > 0; meta$TRAV_detected <- meta$n_TRAV > 0
meta$group <- paste(meta$niche, ifelse(meta$status == "metastasis", "metastasis", "nonmetastasis"))
write.csv(cbind(meta, t(mat)), "TABLE_CD4_TCR_segments_per_cell.csv", row.names = FALSE)

grp <- meta %>% group_by(niche, status) %>%
  summarise(n_CD4T = n(), n_pacientes = n_distinct(patient), pct_TRAC_TRBC = round(100 * mean(TRAC_or_TRBC), 1),
            pct_TRBV = round(100 * mean(TRBV_detected), 1), pct_TRAV = round(100 * mean(TRAV_detected), 1), .groups = "drop")
print(as.data.frame(grp), row.names = FALSE); write.csv(grp, "TABLE_CD4_TCR_segments_by_group.csv", row.names = FALSE)

# por paciente
pat <- meta %>% group_by(niche, status, patient) %>%
  summarise(n_CD4T = n(), pct_TRAC_TRBC = 100 * mean(TRAC_or_TRBC), pct_TRBV = 100 * mean(TRBV_detected), .groups = "drop")
shan <- sapply(seq_len(nrow(pat)), function(i) {
  cells <- meta$cell[meta$niche == pat$niche[i] & meta$status == pat$status[i] & meta$patient == pat$patient[i]]
  v <- rowSums(mat[isTRBV, cells, drop = FALSE]); if (sum(v) < MIN_V_COUNTS) NA_real_ else diversity(v, "shannon") })
pat$Shannon_TRBV <- shan
write.csv(pat, "TABLE_CD4_TCR_segments_by_patient.csv", row.names = FALSE); print(as.data.frame(pat), row.names = FALSE)

# test a nivel de paciente por niche (con 3 vs 3 el p exacto minimo de Wilcoxon es 0.1)
for (nm in c("Niche", "Nonniche")) for (v in c("pct_TRAC_TRBC", "pct_TRBV", "Shannon_TRBV")) {
  g <- pat %>% filter(niche == nm, !is.na(.data[[v]]))
  if (length(unique(g$status)) == 2 && all(table(g$status) >= 2))
    message(nm, " | ", v, ": Wilcoxon por paciente p = ", signif(wilcox.test(g[[v]] ~ g$status)$p.value, 3),
            " (n meta = ", sum(g$status == "metastasis"), ", nonmeta = ", sum(g$status == "nonmetastasis"), ")")
}

# graficos: uno para Niche y otro para Nonniche
for (v in c("pct_TRAC_TRBC", "pct_TRBV", "Shannon_TRBV")) {
  d <- pat %>% filter(!is.na(.data[[v]]))
  if (nrow(d) == 0) { message("Sin datos para ", v, ": no se dibuja"); next }
  p <- ggplot(d, aes(status, .data[[v]], fill = status)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.5) + geom_point(size = 2.5, shape = 21, color = "black") +
    scale_fill_manual(values = c(metastasis = "#E41A1C", nonmetastasis = "#00CFCF"), guide = "none") +
    facet_wrap(~ niche) + theme_classic(base_size = 12) + theme(strip.background = element_blank()) +
    labs(x = NULL, y = v, title = paste0("CD4+ T (CD3+CD4+CD8-): ", v, " por paciente"))
  ggsave(paste0("TCR_CD4_", v, "_por_paciente.pdf"), p, width = 7, height = 4.5, device = cairo_pdf)
}
message("\nLISTO: TABLE_CD4_TCR_segments_*.csv, TCR_CD4_*_por_paciente.pdf")
