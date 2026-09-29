# =============================================================================
# COMPOSICION DE FIBROBLASTOS -- ANOVA A NIVEL DE MUESTRA/PACIENTE
# =============================================================================
# RAZONAMIENTO (por que esto en vez de la regresion logistica del script 43):
#
# El modelo del script 43 trata cada CELULA como una observacion
# independiente -- con miles de celulas, casi cualquier diferencia por
# pequena que sea acaba siendo "significativa", no porque el efecto sea
# biologicamente grande, sino porque el N esta inflado artificialmente
# (pseudoreplicacion). La verdadera unidad de replicacion biologica aqui
# es el PACIENTE/MUESTRA (tienes 6), no la celula.
#
# Este script calcula el %% de fibroblastos por cada combinacion
# MUESTRA x niche x status x malignancy, y corre el ANOVA sobre esos
# porcentajes -- cada paciente cuenta como UNA replica, tratado igual que
# cualquier otro punto de datos, sin importar si esa combinacion tenia 5
# celulas o 500. Esto es mucho mas conservador (y mas correcto) que el
# modelo a nivel de celula.
#
# Transformacion: los porcentajes se transforman con arcoseno-raiz
# (arcsin(sqrt(p))), el tratamiento estandar para datos de proporciones en
# ANOVA -- estabiliza la varianza, que de otro modo depende de la propia
# media en datos de proporcion (mayor varianza cerca de 50%%, menor cerca
# de los extremos 0%%/100%%), violando el supuesto de homocedasticidad del
# ANOVA si se usa el porcentaje crudo.
#
# RIESGO HONESTO: con solo 6 pacientes repartidos en hasta 8 celdas del
# diseno (niche x status x malignancy), es muy posible que el diseno
# quede desbalanceado o incompleto (algun paciente sin celulas en alguna
# combinacion). El script imprime la tabla de cobertura ANTES de ajustar
# nada, para que se vea si el ANOVA de 3 vias completo es viable o hay
# que simplificar (p.ej. a un 2 vias colapsando el factor con menos datos,
# o a un test no parametrico tipo Kruskal-Wallis por factor).

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"
SAMPLE_COL    <- "orig.ident"
MIN_CELLS_PER_STRATUM <- 10   # minimo de celulas totales en esa combinacion
                               # muestra x niche x status x malignancy para
                               # confiar en el %% calculado ahi

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: %% de fibroblastos por muestra x niche x status x malignancy
# =============================================================================
meta <- tumor@meta.data %>%
  transmute(
    sample_id  = .data[[SAMPLE_COL]],
    niche      = as.character(.data[[NICHE_COL]]),
    status     = as.character(.data[[STATUS_COL]]),
    malignancy = as.character(.data[[MALIGNANT_COL]]),
    celltype   = as.character(.data[[CELLTYPE_COL]])
  ) %>%
  filter(!is.na(niche), !is.na(status), !is.na(malignancy))

sample_comp <- meta %>%
  group_by(sample_id, niche, status, malignancy) %>%
  summarise(n_total = n(), n_fibro = sum(celltype == "Fibroblasts"), .groups = "drop") %>%
  mutate(pct_fibro = n_fibro / n_total * 100)

# --- Diagnostico de cobertura: cuantas muestras contribuyen a cada celda
#     del diseno 2x2x2, ANTES de decidir que analisis es viable ------------
coverage <- sample_comp %>%
  filter(n_total >= MIN_CELLS_PER_STRATUM) %>%
  count(niche, status, malignancy, name = "n_samples_contributing")

message("=== Cobertura del diseno (muestras con >=", MIN_CELLS_PER_STRATUM,
        " celulas en esa combinacion) ===")
print(coverage)
write.csv(coverage, "TABLE_fibroblast_ANOVA_design_coverage.csv", row.names = FALSE)

full_design_ok <- nrow(coverage) == 8 && all(coverage$n_samples_contributing >= 2)
message("\n¿Diseno 3 vias completo con >=2 replicas por celda? ", full_design_ok)

sample_comp_filtered <- sample_comp %>% filter(n_total >= MIN_CELLS_PER_STRATUM)
write.csv(sample_comp_filtered, "TABLE_fibroblast_composition_by_sample.csv", row.names = FALSE)

# =============================================================================
# PASO 2: transformacion arcoseno-raiz + ANOVA
# =============================================================================
sample_comp_filtered <- sample_comp_filtered %>%
  mutate(
    pct_prop = pct_fibro / 100,
    asin_pct = asin(sqrt(pct_prop)),
    niche      = factor(niche,      levels = c("Nonniche", "Niche")),
    status     = factor(status,     levels = c("nonmetastasis", "metastasis")),
    malignancy = factor(malignancy, levels = c("Normal", "Malignant"))
  )

if (full_design_ok) {
  message("\n=== ANOVA de 3 vias (arcoseno-raiz de %% fibroblastos, nivel muestra) ===")
  aov_full <- aov(asin_pct ~ niche * status * malignancy, data = sample_comp_filtered)
  print(summary(aov_full))
  aov_table <- as.data.frame(summary(aov_full)[[1]])
  aov_table$term <- trimws(rownames(aov_table))
  write.csv(aov_table, "TABLE_fibroblast_ANOVA_3way_results.csv", row.names = FALSE)
} else {
  message("\nAVISO: el diseno de 3 vias no esta completo/balanceado (revisa la tabla de ",
          "cobertura de arriba). Un ANOVA de 3 vias con celdas vacias o con 1 sola replica ",
          "no es fiable (grados de libertad residuales insuficientes, o terminos no ",
          "estimables). Se ofrecen alternativas mas conservadoras:")

  # --- Alternativa A: cobertura total por factor (para decidir cual colapsar)
  cov_by_factor <- list(
    niche      = coverage %>% group_by(niche) %>% summarise(n = sum(n_samples_contributing)),
    status     = coverage %>% group_by(status) %>% summarise(n = sum(n_samples_contributing)),
    malignancy = coverage %>% group_by(malignancy) %>% summarise(n = sum(n_samples_contributing))
  )
  message("\nCobertura total por factor (para decidir cual colapsar si hace falta):")
  print(cov_by_factor)

  # --- Alternativa B: Kruskal-Wallis no parametrico, un factor a la vez
  #     (mas robusto con N pequeno y sin asumir normalidad/varianzas iguales)
  message("\n=== Kruskal-Wallis por factor (no parametrico, un factor a la vez) ===")
  kw_results <- lapply(c("niche", "status", "malignancy"), function(fct) {
    kt <- kruskal.test(sample_comp_filtered$asin_pct, sample_comp_filtered[[fct]])
    message("  ", fct, ": p = ", signif(kt$p.value, 4))
    data.frame(factor = fct, p_value = kt$p.value)
  })
  kw_results <- bind_rows(kw_results)
  write.csv(kw_results, "TABLE_fibroblast_KruskalWallis_by_factor.csv", row.names = FALSE)
}

# =============================================================================
# PASO 3: figura -- %% fibroblastos por muestra, coloreado por malignancy,
#         faceteado por niche x status (para ver la variabilidad real
#         entre pacientes, no solo la media)
# =============================================================================
p_by_sample <- ggplot(sample_comp_filtered, aes(x = malignancy, y = pct_fibro, color = malignancy)) +
  geom_point(size = 2.5, position = position_jitter(width = 0.05)) +
  facet_grid(status ~ niche) +
  scale_color_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#377EB8")) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "%% Fibroblastos por muestra (cada punto = un paciente)",
       subtitle = paste0("n=", length(unique(sample_comp_filtered$sample_id)), " pacientes; ",
                          "solo combinaciones con >=", MIN_CELLS_PER_STRATUM, " celulas"),
       x = NULL, y = "% of cells (Fibroblasts)")

save_ggplot_multi(p_by_sample, "figures_fibroblast_CAF/SCATTER_fibroblast_pct_by_sample",
                   width = 8, height = 7)

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_ANOVA_design_coverage.csv")
message("  TABLE_fibroblast_composition_by_sample.csv")
if (full_design_ok) {
  message("  TABLE_fibroblast_ANOVA_3way_results.csv")
} else {
  message("  TABLE_fibroblast_KruskalWallis_by_factor.csv  (fallback, diseno incompleto)")
}
message("  figures_fibroblast_CAF/SCATTER_fibroblast_pct_by_sample.pdf/.svg/.tiff")
message("============================================================")
