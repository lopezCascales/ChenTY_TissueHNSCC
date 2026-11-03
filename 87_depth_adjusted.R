# =============================================================================
# 87_depth_adjusted.R -- ¿la diferencia Malignant vs Normal en la puntuacion de CNV
# (block B, linajes no epiteliales) se explica por la profundidad (nCount_RNA)?
#  (1) dependencia de la puntuacion con la profundidad en celulas Normal (y Malignant)
#  (2) modelo lineal con y sin log10(nCount), efecto fijo de muestra
#  (3) comparacion restringida al rango de profundidad comun a ambos grupos
# Uso (desde CellTyping, con `tumor` cargado o se lee):  source("87_depth_adjusted.R")
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(Seurat) })
BLOCK_B <- paste0("X", 209:219)
REGIONS <- c("T cells", "Fibroblasts", "Mono/Macro/cDC/pDC")

sc <- read.csv("TABLE_numbat_expression_cnv_score_per_cell.csv", stringsAsFactors = FALSE)
sc$cell <- NULL   # evita cell.x / cell.y al cruzar con cmap
imm <- sc %>% filter(compartment == "Immune", !epi_like) %>% group_by(sample) %>%
  summarise(imm_med = median(cnv_score), .groups = "drop")
sc <- sc %>% left_join(imm, by = "sample") %>% mutate(cnv_c = cnv_score - imm_med)
if (!exists("tumor")) tumor <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
cmap <- read.csv("TABLE_numbat_cell_barcode_map.csv", stringsAsFactors = FALSE)[, c("sample", "barcode", "cell")]
md <- tumor@meta.data[, c("nCount_RNA", "nFeature_RNA")]; md$cell <- rownames(md)
q <- sc %>% filter(sample %in% BLOCK_B, Malignancy %in% c("Malignant", "Normal"), Region %in% REGIONS) %>%
  inner_join(cmap, by = c("sample", "barcode")) %>% inner_join(md, by = "cell") %>%
  mutate(logN = log10(nCount_RNA), Malignancy = factor(Malignancy, levels = c("Normal", "Malignant")))
message("celulas: ", nrow(q))

res <- list()
for (r in REGIONS) {
  g <- q[q$Region == r, ]
  message("\n=========== ", r, " (n = ", nrow(g), ") ===========")
  for (m in c("Normal", "Malignant")) {
    gg <- g[g$Malignancy == m, ]
    if (nrow(gg) >= 10) {
      ct <- cor.test(gg$logN, gg$cnv_c, method = "spearman", exact = FALSE)
      message("(1) Spearman puntuacion vs log10(nCount) en ", m, " (n=", nrow(gg), "): rho = ",
              round(ct$estimate, 3), ", p = ", signif(ct$p.value, 3))
    }
  }
  # (2) modelos
  m0 <- lm(cnv_c ~ Malignancy + sample, g)
  m1 <- lm(cnv_c ~ Malignancy + logN + sample, g)
  b0 <- summary(m0)$coefficients["MalignancyMalignant", ]
  b1 <- summary(m1)$coefficients["MalignancyMalignant", ]
  message("(2) efecto Malignant (sin ajustar por profundidad): ", round(b0[1], 4), " (p = ", signif(b0[4], 3), ")")
  message("    efecto Malignant (ajustado por log10 nCount):     ", round(b1[1], 4), " (p = ", signif(b1[4], 3), ")")
  # (3) rango de profundidad comun
  rg <- g %>% group_by(Malignancy) %>% summarise(lo = min(logN), hi = max(logN), .groups = "drop")
  lo <- max(rg$lo); hi <- min(rg$hi)
  g2 <- g[g$logN >= lo & g$logN <= hi, ]
  n2 <- table(g2$Malignancy)
  message("(3) rango comun de nCount: ", round(10^lo), " - ", round(10^hi), " | n Normal = ", n2["Normal"], ", n Malignant = ", n2["Malignant"])
  if (all(n2 >= 5)) {
    m2 <- lm(cnv_c ~ Malignancy + sample, g2)
    b2 <- summary(m2)$coefficients["MalignancyMalignant", ]
    message("    efecto Malignant en el rango comun: ", round(b2[1], 4), " (p = ", signif(b2[4], 3), ")")
  } else message("    (no hay solapamiento suficiente entre grupos)")
  res[[r]] <- data.frame(Region = r, n = nrow(g), efecto_sin_ajustar = b0[1], p_sin_ajustar = b0[4],
                         efecto_ajustado_nCount = b1[1], p_ajustado = b1[4])
}
out <- bind_rows(res); rownames(out) <- NULL
write.csv(out, "TABLE_blockB_depth_adjusted.csv", row.names = FALSE)
message("\n=== Resumen ===")
print(out, row.names = FALSE)
message("\nLectura: si el efecto ajustado se acerca a 0 y su p deja de ser significativo, la diferencia Malignant vs Normal se explica por profundidad.")
