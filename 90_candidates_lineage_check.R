# =============================================================================
# 90_candidates_lineage_check.R
# Para las no epiteliales Malignant: ¿las CANDIDATAS (por encima del P95 inmune, puntuacion
# ajustada) conservan marcadores de su linaje y/o expresan genes epiteliales?
#   - linaje + epitelio  -> posible doblete / contaminacion
#   - sin linaje + epitelio -> posible celula tumoral
#   - linaje sin epitelio -> clasificacion errada de una celula normal (ruido)
# Compara candidatas vs no candidatas de la misma region (Malignant, no epiteliales).
# Uso (desde CellTyping):  source("90_candidates_lineage_check.R")
# Requiere: script 84 (puntuacion ajustada) y 89 (candidatas). Usa `tumor` si esta cargado.
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(Seurat) })

lin <- list("T cells" = c("CD3E", "CD2", "CD3D", "PTPRC"),
            "Fibroblasts" = c("COL1A1", "COL1A2", "DCN", "LUM"),
            "Mono/Macro/cDC/pDC" = c("LYZ", "CD68", "CSF1R", "CD14"),
            "Plasma" = c("JCHAIN", "MZB1", "SDC1", "IGKC"),
            "Endothelial" = c("PECAM1", "VWF", "PLVAP", "CLDN5"),
            "Mast" = c("TPSAB1", "TPSB2", "KIT", "CPA3"))
epi <- c("KRT5", "KRT14", "KRT17", "KRT15", "KRT19", "KRT8", "KRT18", "EPCAM", "SFN", "S100A2")

sc   <- read.csv("TABLE_numbat_expression_cnv_score_per_cell.csv", stringsAsFactors = FALSE)
sc$cell <- NULL   # la tabla ya puede traer `cell`; se vuelve a obtener desde cmap (evita cell.x / cell.y)
cmap <- read.csv("TABLE_numbat_cell_barcode_map.csv", stringsAsFactors = FALSE)[, c("sample", "barcode", "cell")]
if (!exists("tumor")) tumor <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")

genes <- intersect(unique(c(unlist(lin), epi)), rownames(tumor))
X <- FetchData(tumor, genes, layer = "data"); X$cell <- rownames(X)

nm <- sc %>% filter(compartment != "Immune", Malignancy == "Malignant", Region %in% names(lin), !is.na(above_immune_p95)) %>%
  inner_join(cmap, by = c("sample", "barcode")) %>% inner_join(X, by = "cell")
message("celulas no epiteliales Malignant cruzadas: ", nrow(nm))

n_lin <- numeric(nrow(nm)); f_lin <- numeric(nrow(nm))
for (i in seq_len(nrow(nm))) {
  g <- intersect(lin[[nm$Region[i]]], genes)
  n_lin[i] <- sum(unlist(nm[i, g]) > 0); f_lin[i] <- n_lin[i] / length(g)
}
nm$n_lin <- n_lin; nm$frac_lin <- f_lin
nm$n_epi <- rowSums(nm[, intersect(epi, genes), drop = FALSE] > 0)
nm$candidata <- nm$above_immune_p95
if (!"nCount_RNA" %in% names(nm)) nm$nCount_RNA <- NA_real_

message("\n=== Candidatas vs no candidatas (misma region, Malignant no epiteliales) ===")
print(as.data.frame(nm %>% group_by(Region, candidata) %>%
        summarise(n = n(), med_frac_linaje = round(median(frac_lin), 2), med_n_epi = median(n_epi),
                  pct_con_epi_ge3 = round(100 * mean(n_epi >= 3), 1), med_nCount = round(median(nCount_RNA, na.rm = TRUE)),
                  .groups = "drop")), row.names = FALSE)

message("\n=== Wilcoxon candidata vs no candidata por region ===")
for (r in names(lin)) {
  g <- nm[nm$Region == r, ]
  if (sum(g$candidata) >= 3 && sum(!g$candidata) >= 3) {
    message(r, " (cand = ", sum(g$candidata), "): frac_linaje p = ", signif(wilcox.test(frac_lin ~ candidata, g)$p.value, 3),
            " | n_epi p = ", signif(wilcox.test(n_epi ~ candidata, g)$p.value, 3))
  }
}

out <- nm %>% filter(candidata) %>% select(sample, cell, Region, cnv_score, immune_p95, nCount_RNA, n_lin, frac_lin, n_epi) %>%
  arrange(sample, Region)
write.csv(out, "TABLE_nonepi_malignant_candidates_lineage_check.csv", row.names = FALSE)
message("\n=== Candidatas con linaje y epitelio (", nrow(out), ") ===")
print(as.data.frame(out), row.names = FALSE)
