# =============================================================================
# 89_nonepi_malignant_test.R
# Test global con la puntuacion de CNV AJUSTADA por profundidad (script 84):
#   H_fondo : las no epiteliales Malignant superan el P95 del control inmune solo en un 5%
#   H_tumor : las no epiteliales Malignant superan el P95 con la sensibilidad que tienen
#             las Epithelial Malignant de ESA muestra
# Salida: tabla por muestra, test global, Malignant vs Normal (misma region, estratificado por
# muestra) y lista de celulas candidatas para inspeccionar.
# Uso (desde CellTyping):  source("89_nonepi_malignant_test.R")
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
BLOCK_B <- paste0("X", 209:219)
MIN_EPI <- 8     # Epithelial Malignant minimas para estimar la sensibilidad de la muestra

sc <- read.csv("TABLE_numbat_expression_cnv_score_per_cell.csv", stringsAsFactors = FALSE)
if (!"above_immune_p95" %in% names(sc)) stop("Falta above_immune_p95: ejecuta el script 84 (version con ajuste por profundidad)")
sc <- sc %>% filter(!is.na(above_immune_p95), Malignancy %in% c("Malignant", "Normal"), compartment != "Immune") %>%
  mutate(block = ifelse(sample %in% BLOCK_B, "B", "A"), nonepi = Region != "Epithelial")

# ---- 1) por muestra: sensibilidad (epiteliales) vs no epiteliales Malignant -----------------
epi <- sc %>% filter(!nonepi, Malignancy == "Malignant") %>% group_by(sample) %>%
  summarise(n_epi = n(), sens = mean(above_immune_p95), .groups = "drop")
ne  <- sc %>% filter(nonepi, Malignancy == "Malignant") %>% group_by(sample) %>%
  summarise(n_nonepi = n(), obs = sum(above_immune_p95), .groups = "drop")
tab <- inner_join(epi, ne, by = "sample") %>% filter(n_epi >= MIN_EPI) %>%
  mutate(esperado_si_tumor = round(n_nonepi * sens, 1), esperado_fondo = round(n_nonepi * 0.05, 1),
         sens = round(100 * sens, 1))
message("\n=== 1) Por muestra (solo muestras con >= ", MIN_EPI, " Epithelial Malignant) ===")
print(as.data.frame(tab), row.names = FALSE)
tot <- tab %>% summarise(n = sum(n_nonepi), obs = sum(obs), exp_tumor = sum(esperado_si_tumor), exp_fondo = sum(esperado_fondo))
message("\nTOTAL no epiteliales Malignant: n = ", tot$n, " | observado sobre P95 = ", tot$obs,
        " | esperado si fueran tumorales = ", round(tot$exp_tumor, 1), " | esperado por fondo (5%) = ", round(tot$exp_fondo, 1))
p_bg  <- ppois(tot$obs - 1, tot$exp_fondo, lower.tail = FALSE)
p_tum <- ppois(tot$obs, tot$exp_tumor, lower.tail = TRUE)
message("  P(observado o mas | fondo) = ", signif(p_bg, 3), "   |   P(observado o menos | tumorales) = ", signif(p_tum, 3))
message("  (aprox. Poisson; sobreestima la potencia si la sensibilidad por muestra es incierta)")

# ---- 2) Malignant vs Normal de la misma region, estratificado por muestra (Cochran-Mantel-Haenszel) ----
message("\n=== 2) Malignant vs Normal, misma region, estratificado por muestra ===")
cmh <- lapply(setdiff(unique(sc$Region[sc$nonepi]), NULL), function(r) {
  g <- sc %>% filter(Region == r)
  strata <- split(g, g$sample)
  strata <- Filter(function(z) length(unique(z$Malignancy)) == 2, strata)
  if (length(strata) < 2) return(NULL)
  arr <- sapply(strata, function(z) as.vector(table(factor(z$Malignancy, c("Malignant", "Normal")),
                                                    factor(z$above_immune_p95, c(TRUE, FALSE)))))
  arr <- array(arr, dim = c(2, 2, ncol(arr)))
  p <- tryCatch(mantelhaen.test(arr)$p.value, error = function(e) NA_real_)
  mal <- g[g$Malignancy == "Malignant", ]; nor <- g[g$Malignancy == "Normal", ]
  data.frame(Region = r, n_muestras = length(strata), n_mal = nrow(mal), pct_mal_sobre_P95 = round(100 * mean(mal$above_immune_p95), 1),
             n_normal = nrow(nor), pct_normal_sobre_P95 = round(100 * mean(nor$above_immune_p95), 1), p_CMH = signif(p, 3))
})
print(do.call(rbind, cmh), row.names = FALSE)

# ---- 3) celulas candidatas -------------------------------------------------
cand <- sc %>% filter(nonepi, Malignancy == "Malignant", above_immune_p95) %>%
  select(any_of(c("sample", "cell", "barcode", "Region", "cnv_score", "immune_p95", "nCount_RNA"))) %>% arrange(sample, Region)
write.csv(cand, "TABLE_nonepi_malignant_candidates_above_P95.csv", row.names = FALSE)
message("\n=== 3) Candidatas (no epiteliales Malignant por encima del P95 inmune): ", nrow(cand), " ===")
print(as.data.frame(cand %>% count(sample, Region)), row.names = FALSE)
message("Lista completa en TABLE_nonepi_malignant_candidates_above_P95.csv")
