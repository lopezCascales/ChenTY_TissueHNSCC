# =============================================================================
# 99_check_filters_CD4pos_CD4neg.R
# Diagnostico del filtro del script 97: ¿que celulas CD4+ (immune) y CD4- (tumor) han pasado y por que?
# Para cada celula combina: fate (97) + region del atlas (kNN sobre el UMAP, como 98) + genes de control
#   (PTPRC = pan-immune; panel epitelial ampliado; fibroblasto; endotelial; n genes inmunes) con deteccion counts>0.
# Responde a: (a) cuantas CD4+ conservadas siguen siendo epiteliales/fibroblasto/endotelio por region o por genes,
#             (b) cuantas pasan "por los pelos" (n_epi = 1 o 2 de 10), (c) que CD4- conservadas son realmente inmunes.
# Salidas (carpeta check_filters<TAG>/): TABLE_check_per_cell.csv, TABLE_CD4pos_kept_by_region.csv,
#   TABLE_CD4pos_nepi_vs_fate.csv, TABLE_CD4pos_suspects.csv, TABLE_CD4neg_by_region.csv,
#   TABLE_CD4neg_nimm_vs_fate.csv, FIG_region_by_group_fate.pdf, FIG_PTPRC_by_region.pdf, FIG_nepi_CD4pos_by_region.pdf
# Variables: TAG (defecto "", = TAG de 97/98).
# Uso (desde CellTyping):  Sys.setenv(TAG=""); source("99_check_filters_CD4pos_CD4neg.R")
# Requiere: TABLE_CD4_filter_per_cell<TAG>.csv (97), reference_atlas/query_*_mapped.rds y atlas_*_light.rds
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(ggplot2) })
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count

TAG <- Sys.getenv("TAG", "")
OUTD <- paste0("check_filters", TAG); dir.create(OUTD, showWarnings = FALSE)
cells <- read.csv(paste0("TABLE_CD4_filter_per_cell", TAG, ".csv"), stringsAsFactors = FALSE)
message("celulas: ", nrow(cells)); print(table(cells$CD4grp, cells$fate))

EPI_EXT <- c("KRT5", "KRT14", "KRT17", "KRT15", "KRT19", "KRT8", "KRT18", "EPCAM", "SFN", "S100A2", "KRT6A", "KRT16", "KRT1", "KRT10", "PERP")
FIB     <- c("COL1A1", "COL1A2", "DCN", "LUM")
ENDO    <- c("PECAM1", "VWF", "CLDN5")
IMM     <- c("CD3E", "CD3D", "TRAC", "NCAM1", "NCR1", "CD19", "IGHM", "LYZ", "CD14", "FCGR3A", "CD74", "HLA-DRA", "HLA-DPB1", "CPA3", "TPSAB1", "CTSG")
EPI10   <- c("KRT5", "KRT14", "KRT17", "KRT15", "KRT19", "KRT8", "KRT18", "EPCAM", "SFN", "S100A2")   # panel del filtro de 97
genes   <- unique(c("PTPRC", "CD4", EPI_EXT, FIB, ENDO, IMM))

# ---- deteccion de genes de control por celula (sin fusionar los objetos) ---------------
getdet <- function(path) {
  o <- readRDS(path); DefaultAssay(o) <- "RNA"
  if (inherits(o[["RNA"]], "Assay5")) o <- JoinLayers(o, assay = "RNA")
  m <- GetAssayData(o, assay = "RNA", layer = "counts"); g <- intersect(genes, rownames(m))
  D <- t(as.matrix(m[g, , drop = FALSE] > 0))
  e <- Embeddings(o, "ref.umap")[, 1:2]
  data.frame(cell = colnames(o), D, UMAP_1 = e[, 1], UMAP_2 = e[, 2], nCount = Matrix::colSums(m), check.names = FALSE)
}
dd <- bind_rows(getdet("reference_atlas/query_niche_mapped.rds"), getdet("reference_atlas/query_nonniche_mapped.rds"))
dd <- dd[!duplicated(dd$cell), ]
x <- cells %>% inner_join(dd, by = "cell")
message("celulas con deteccion: ", nrow(x))
nz <- function(g) { g <- intersect(g, colnames(x)); if (!length(g)) rep(0, nrow(x)) else rowSums(x[, g, drop = FALSE]) }
x$n_epi_chk <- nz(EPI10); x$n_epi_ext <- nz(EPI_EXT); x$n_fib <- nz(FIB); x$n_endo <- nz(ENDO); x$n_imm_chk <- nz(IMM)
x$PTPRC <- if ("PTPRC" %in% colnames(x)) x$PTPRC == 1 else NA

# ---- region del atlas (kNN, k = 15) -------------------------------------------------
am <- readRDS("reference_atlas/atlas_metadata_light.rds"); au <- readRDS("reference_atlas/atlas_umap_light.rds")
atlas <- as.data.frame(au[rownames(am), 1:2]); colnames(atlas) <- c("UMAP_1", "UMAP_2"); atlas$cl <- am$atlas_classification
if (requireNamespace("FNN", quietly = TRUE)) {
  nn <- FNN::get.knnx(as.matrix(atlas[, 1:2]), as.matrix(x[, c("UMAP_1", "UMAP_2")]), k = 15)$nn.index
  x$region <- apply(nn, 1, function(i) names(sort(table(atlas$cl[i]), decreasing = TRUE))[1])
} else { message("instala FNN: install.packages('FNN')"); x$region <- NA_character_ }
x$region_group <- ifelse(x$region %in% c("Epithelial", "Fibroblasts", "Endothelial", "Muscle"), "no inmune", "inmune")

write.csv(x %>% select(cell, niche, status, batch, CD4grp, fate, n_epi, n_epi_chk, n_epi_ext, n_fib, n_endo, n_imm, n_imm_chk, PTPRC, nCount, region, region_group),
          file.path(OUTD, "TABLE_check_per_cell.csv"), row.names = FALSE)

# ============================ CD4+ ======================================================
pos <- x %>% filter(CD4grp == "CD4+")
cat("\n=== CD4+ CONSERVADAS por region del atlas: % con PTPRC, genes epiteliales/fibro/endo ===\n")
pk <- pos %>% filter(fate == "kept") %>% group_by(region) %>%
  summarise(n = n(), pct = round(100 * n() / nrow(pos %>% filter(fate == "kept")), 1),
            pct_PTPRC = round(100 * mean(PTPRC, na.rm = TRUE), 1),
            pct_nepi_1o2 = round(100 * mean(n_epi %in% 1:2), 1), mean_nepi_ext = round(mean(n_epi_ext), 2),
            pct_fib_ge1 = round(100 * mean(n_fib >= 1), 1), pct_endo_ge1 = round(100 * mean(n_endo >= 1), 1),
            median_nCount = median(nCount), .groups = "drop") %>% arrange(desc(n))
print(as.data.frame(pk), row.names = FALSE); write.csv(pk, file.path(OUTD, "TABLE_CD4pos_kept_by_region.csv"), row.names = FALSE)

cat("\n=== CD4+: n genes epiteliales (de 10) vs destino. ¿Cuantas pasan con 1 o 2? ===\n")
ne <- pos %>% count(n_epi, fate) %>% pivot_wider(names_from = fate, values_from = n, values_fill = 0) %>% arrange(n_epi)
print(as.data.frame(ne), row.names = FALSE); write.csv(ne, file.path(OUTD, "TABLE_CD4pos_nepi_vs_fate.csv"), row.names = FALSE)

# sospechosas: conservadas, sin PTPRC, y (region no inmune o >=1 gen epitelial/fibro/endo)
sus <- pos %>% filter(fate == "kept", !PTPRC, (region_group == "no inmune" | n_epi >= 1 | n_fib >= 1 | n_endo >= 1))
cat("\nCD4+ conservadas SOSPECHOSAS (sin PTPRC y con region no inmune o gen epitelial/fibro/endo): ", nrow(sus), " de ", sum(pos$fate == "kept"), "\n")
print(as.data.frame(sus %>% count(niche, status, batch, name = "n")), row.names = FALSE)
write.csv(sus %>% select(cell, niche, status, batch, n_epi, n_epi_ext, n_fib, n_endo, PTPRC, region), file.path(OUTD, "TABLE_CD4pos_suspects.csv"), row.names = FALSE)

# ============================ CD4- ======================================================
neg <- x %>% filter(CD4grp == "CD4-")
cat("\n=== CD4- por region del atlas y destino: n, % con PTPRC, mediana n genes inmunes ===\n")
nr <- neg %>% group_by(region, fate) %>% summarise(n = n(), pct_PTPRC = round(100 * mean(PTPRC, na.rm = TRUE), 1),
        median_n_imm = median(n_imm), .groups = "drop") %>% arrange(region, fate)
print(as.data.frame(nr), row.names = FALSE); write.csv(nr, file.path(OUTD, "TABLE_CD4neg_by_region.csv"), row.names = FALSE)
cat("\n=== CD4-: n genes inmunes (de la lista) vs destino ===\n")
ni <- neg %>% count(n_imm, fate) %>% pivot_wider(names_from = fate, values_from = n, values_fill = 0) %>% arrange(n_imm)
print(as.data.frame(ni), row.names = FALSE); write.csv(ni, file.path(OUTD, "TABLE_CD4neg_nimm_vs_fate.csv"), row.names = FALSE)

# ============================ figuras ===================================================
reg_cols <- c("T cells" = "#AAB8E8", "Epithelial" = "#F2A9A0", "Myeloid" = "#A8D8A8", "Immune/Myeloid" = "#A8D8A8", "Fibroblasts" = "#E8EDA0",
              "B cells" = "#FFD199", "Mast" = "#EFC2DE", "Endothelial" = "#C9B8DC", "Muscle" = "#D3D3D3")
xr <- x %>% mutate(grp = paste(CD4grp, fate))
p1 <- ggplot(xr, aes(grp, fill = region)) + geom_bar(position = "fill") + scale_fill_manual(values = reg_cols, name = "Region\n(atlas)") +
  scale_y_continuous(labels = scales::percent) + theme_classic(base_size = 11) + labs(x = NULL, y = "% de celulas", title = "Region del atlas por grupo y destino del filtro")
ggsave(file.path(OUTD, "FIG_region_by_group_fate.pdf"), p1, width = 7, height = 4.5, device = cairo_pdf)
p2 <- ggplot(xr %>% filter(!is.na(PTPRC)) %>% group_by(grp, region) %>% summarise(pct = 100 * mean(PTPRC), n = n(), .groups = "drop"),
             aes(region, pct, fill = region)) + geom_col() + geom_text(aes(label = n), vjust = -0.3, size = 3) +
  facet_wrap(~ grp, ncol = 2) + scale_fill_manual(values = reg_cols, guide = "none") + theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank()) + labs(x = NULL, y = "% con PTPRC detectado", title = "PTPRC por region (numero = celulas)")
ggsave(file.path(OUTD, "FIG_PTPRC_by_region.pdf"), p2, width = 9, height = 7, device = cairo_pdf)
p3 <- ggplot(pos %>% filter(fate == "kept"), aes(region, fill = factor(n_epi))) + geom_bar(position = "stack") +
  scale_fill_manual(values = c("0" = "grey85", "1" = "#FDB863", "2" = "#E66101"), name = "n genes\nepiteliales") +
  theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) + labs(x = NULL, y = "CD4+ conservadas", title = "CD4+ conservadas: n genes epiteliales por region")
ggsave(file.path(OUTD, "FIG_nepi_CD4pos_by_region.pdf"), p3, width = 7, height = 4.5, device = cairo_pdf)
message("\nLISTO: ", OUTD, "/ (tablas + 3 figuras). Mira sobre todo TABLE_CD4pos_kept_by_region.csv y TABLE_CD4pos_suspects.csv")

# =============================================================================
# MARCADORES: ¿que genes de contaminacion se detectan y en que niche?
#   % de celulas con el gen detectado (counts>0) por CD4grp x destino x niche (y x status),
#   y test Fisher Niche vs Nonniche (BH dentro de cada CD4grp x destino; solo si >=10 celulas por niche).
# Paneles: Pan-immune (PTPRC), Epithelial (15), Fibroblast (4), Endothelial (3), lista inmune del 97 (16).
# Salidas: TABLE_markers_detection.csv (largo), TABLE_markers_niche_vs_nonniche.csv (tests),
#          TABLE_markers_detection_niche_status.csv (ancho, 4 columnas), FIG_markers_heatmap_kept.pdf
# =============================================================================
gp <- data.frame(gene = c("PTPRC", EPI_EXT, FIB, ENDO, IMM),
                 panel = rep(c("Pan-immune", "Epithelial", "Fibroblast", "Endothelial", "Immune list (97)"),
                             c(1, length(EPI_EXT), length(FIB), length(ENDO), length(IMM))), stringsAsFactors = FALSE)
gp <- gp[gp$gene %in% colnames(x) & !duplicated(gp$gene), ]
lg <- x %>% select(cell, CD4grp, fate, niche, status, all_of(gp$gene)) %>%
  pivot_longer(all_of(gp$gene), names_to = "gene", values_to = "det") %>% mutate(det = as.integer(det)) %>%
  left_join(gp, by = "gene")

det_tab <- lg %>% group_by(CD4grp, fate, niche, panel, gene) %>% summarise(n_cells = n_distinct(cell), pct = round(100 * mean(det), 1), .groups = "drop")
write.csv(det_tab, file.path(OUTD, "TABLE_markers_detection.csv"), row.names = FALSE)

det_ns <- lg %>% mutate(ns = paste(niche, status)) %>% group_by(CD4grp, fate, panel, gene, ns) %>% summarise(pct = round(100 * mean(det), 1), .groups = "drop") %>%
  pivot_wider(names_from = ns, values_from = pct)
write.csv(det_ns, file.path(OUTD, "TABLE_markers_detection_niche_status.csv"), row.names = FALSE)

tests <- lg %>% group_by(CD4grp, fate, panel, gene) %>% group_modify(~ {
  a <- .x$det[.x$niche == "Niche"]; b <- .x$det[.x$niche == "Nonniche"]
  if (length(a) < 10 || length(b) < 10) return(data.frame(n_niche = length(a), n_nonniche = length(b), pct_niche = NA, pct_nonniche = NA, diff = NA, pval = NA))
  p <- tryCatch(fisher.test(matrix(c(sum(a), length(a) - sum(a), sum(b), length(b) - sum(b)), 2))$p.value, error = function(e) NA_real_)
  data.frame(n_niche = length(a), n_nonniche = length(b), pct_niche = round(100 * mean(a), 1), pct_nonniche = round(100 * mean(b), 1),
             diff = round(100 * (mean(a) - mean(b)), 1), pval = p)
}) %>% ungroup() %>% group_by(CD4grp, fate) %>% mutate(padj = p.adjust(pval, "BH")) %>% ungroup() %>% arrange(CD4grp, fate, padj)
write.csv(tests, file.path(OUTD, "TABLE_markers_niche_vs_nonniche.csv"), row.names = FALSE)

cat("\n=== Marcadores mas detectados en CD4+ CONSERVADAS (% de celulas; Niche vs Nonniche) ===\n")
top <- tests %>% filter(CD4grp == "CD4+", fate == "kept", panel != "Immune list (97)") %>% arrange(desc(pmax(pct_niche, pct_nonniche, na.rm = TRUE))) %>% head(20)
print(as.data.frame(top %>% select(panel, gene, pct_niche, pct_nonniche, diff, padj)), row.names = FALSE)
cat("\n=== Diferencias Niche vs Nonniche significativas (padj<0.05) en CD4+ conservadas ===\n")
print(as.data.frame(tests %>% filter(CD4grp == "CD4+", fate == "kept", !is.na(padj), padj < 0.05) %>% select(panel, gene, pct_niche, pct_nonniche, diff, padj)), row.names = FALSE)
cat("\n=== Diferencias Niche vs Nonniche significativas (padj<0.05) en CD4- conservadas ===\n")
print(as.data.frame(tests %>% filter(CD4grp == "CD4-", fate == "kept", !is.na(padj), padj < 0.05) %>% select(panel, gene, pct_niche, pct_nonniche, diff, padj)), row.names = FALSE)

hm <- lg %>% filter(fate == "kept") %>% mutate(col = paste(CD4grp, niche, ifelse(status == "metastasis", "meta", "nonmeta"))) %>%
  group_by(col, panel, gene) %>% summarise(pct = 100 * mean(det), .groups = "drop") %>%
  mutate(gene = factor(gene, levels = rev(gp$gene)), panel = factor(panel, levels = unique(gp$panel)))
ph <- ggplot(hm, aes(col, gene, fill = pct)) + geom_tile(color = "white") + geom_text(aes(label = round(pct)), size = 2.3) +
  scale_fill_gradient(low = "white", high = "#B2182B", name = "% celulas") + facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.y = element_text(angle = 0), strip.background = element_blank()) +
  labs(x = NULL, y = NULL, title = "% de celulas conservadas con cada marcador detectado")
ggsave(file.path(OUTD, "FIG_markers_heatmap_kept.pdf"), ph, width = 8, height = 11, device = cairo_pdf)
message("LISTO (marcadores): ", OUTD, "/TABLE_markers_detection.csv, TABLE_markers_niche_vs_nonniche.csv, TABLE_markers_detection_niche_status.csv, FIG_markers_heatmap_kept.pdf")
