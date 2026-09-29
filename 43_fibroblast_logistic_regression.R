# =============================================================================
# COMPOSICION DE FIBROBLASTOS -- REGRESION LOGISTICA FACTORIAL
# (niche x status x malignancy), en vez del Fisher exacto sobre 8 grupos
# =============================================================================
# RAZONAMIENTO (por que esto y no el Fisher del script 42):
#
# El Fisher exacto 2x8 (script 42) trata los 8 grupos como categorias
# sueltas, sin relacion entre ellas. Pero tu diseno NO son 8 categorias
# sueltas -- es un factorial 2x2x2 (niche: Niche/Nonniche x status:
# metastasis/nonmetastasis x malignancy: Malignant/Normal). Tratarlo como
# 8 grupos independientes tira a la basura esa estructura y solo puede
# responder "¿hay alguna diferencia en algun sitio entre los 8?", sin decir
# por que eje (niche, status, malignancy, o una combinacion/interaccion de
# ellos).
#
# La regresion logistica es el test estandar para este escenario: modela
# la probabilidad de que una celula sea fibroblasto en funcion de los 3
# factores Y sus interacciones, y permite responder preguntas concretas:
#   - "¿Afecta la malignidad a ser fibroblasto, controlando por niche y status?"
#   - "¿Ese efecto de malignidad depende de si estas en niche o no?"
#     (interaccion malignidad x niche)
#   - etc., para cada combinacion de factores/interacciones
#
# Se usan tests de razon de verosimilitud (LRT) tipo II (via drop1(), que
# no requiere el paquete 'car'): cada termino se evalua quitandolo del
# modelo completo y comparando el ajuste con/sin ese termino, controlando
# por los demas terminos del mismo orden.
#
# LIMITACION explicita (misma que ya asumimos en todo el pipeline de DE):
# el modelo principal trata cada CELULA como observacion independiente,
# sin corregir por que celulas del mismo paciente/muestra no son
# realmente independientes entre si (pseudoreplicacion). Se ofrece un
# modelo mixto (GLMM, con efecto aleatorio por muestra) como analisis de
# sensibilidad -- pero con solo 6 muestras, el efecto aleatorio tiene muy
# pocos niveles para estimarse con precision, asi que sus resultados hay
# que interpretarlos con cautela, no como el analisis principal.

library(Seurat)
library(dplyr)
library(broom)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"
SAMPLE_COL    <- "orig.ident"

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 8, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: construir el data.frame a nivel de celula (una fila por celula)
# =============================================================================
df <- tumor@meta.data %>%
  transmute(
    is_fibroblast = as.integer(.data[[CELLTYPE_COL]] == "Fibroblasts"),
    niche      = factor(.data[[NICHE_COL]],  levels = c("Nonniche", "Niche")),        # referencia: Nonniche
    status     = factor(.data[[STATUS_COL]], levels = c("nonmetastasis", "metastasis")), # referencia: nonmetastasis
    malignancy = factor(.data[[MALIGNANT_COL]], levels = c("Normal", "Malignant")),   # referencia: Normal
    sample_id  = .data[[SAMPLE_COL]]
  ) %>%
  filter(!is.na(is_fibroblast), !is.na(niche), !is.na(status), !is.na(malignancy))

message("N celulas en el modelo: ", nrow(df), " (", sum(df$is_fibroblast), " fibroblastos)")
message("\nDistribucion por combinacion de factores:")
print(table(df$niche, df$status, df$malignancy))

# =============================================================================
# PASO 2: MODELO PRINCIPAL -- regresion logistica de efectos fijos, con
#         los 3 factores y todas sus interacciones (2 vias + 3 vias)
# =============================================================================
model_full <- glm(is_fibroblast ~ niche * status * malignancy, data = df, family = binomial())

message("\n=== Resumen del modelo completo ===")
print(summary(model_full))

# --- Tests tipo II (LRT) por termino, via drop1() -- no requiere 'car' ----
drop1_res <- drop1(model_full, test = "Chisq")
message("\n=== Tests LRT tipo II por termino (drop1) ===")
print(drop1_res)

drop1_df <- as.data.frame(drop1_res)
drop1_df$term <- rownames(drop1_df)
write.csv(drop1_df, "TABLE_fibroblast_logistic_regression_LRT_terms.csv", row.names = FALSE)

# --- Coeficientes con odds ratios y CI95% --------------------------------
coefs <- broom::tidy(model_full, conf.int = TRUE, exponentiate = TRUE)
write.csv(coefs, "TABLE_fibroblast_logistic_regression_coefficients_OR.csv", row.names = FALSE)
message("\n=== Odds ratios (exp(coef)) con IC 95%% ===")
print(coefs)

# --- Test omnibus: ¿hacen falta las interacciones en absoluto? -----------
model_main_only <- glm(is_fibroblast ~ niche + status + malignancy, data = df, family = binomial())
anova_interaction <- anova(model_main_only, model_full, test = "Chisq")
message("\n=== ¿Aportan algo las interacciones en conjunto? (modelo principal vs solo efectos principales) ===")
print(anova_interaction)

# =============================================================================
# PASO 3: figura -- odds ratios (forest plot) de cada termino del modelo
# =============================================================================
coefs_plot <- coefs %>% filter(term != "(Intercept)")

p_forest <- ggplot(coefs_plot, aes(x = estimate, y = reorder(term, estimate))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_point(size = 2.5, color = "#E41A1C") +
  scale_x_log10() +
  theme_classic(base_size = 11) +
  labs(title = "Regresion logistica: composicion de Fibroblastos",
       subtitle = "Odds ratio (escala log) +/- IC 95%%. Referencia: Nonniche / nonmetastasis / Normal",
       x = "Odds ratio (log scale)", y = NULL)

save_ggplot_multi(p_forest, "figures_fibroblast_CAF/FOREST_fibroblast_logistic_regression_OR",
                   width = 8, height = 5)

# =============================================================================
# PASO 4 (SENSIBILIDAD, opcional): modelo mixto con efecto aleatorio por
#         muestra/paciente -- requiere lme4. Con solo 6 muestras, el efecto
#         aleatorio puede no converger bien o dar varianzas muy inciertas;
#         se interpreta como analisis de sensibilidad, NO como el resultado
#         principal.
# =============================================================================
if (requireNamespace("lme4", quietly = TRUE)) {
  message("\n=== (Sensibilidad) Modelo mixto: efecto aleatorio por muestra ===")
  model_mixed <- tryCatch(
    lme4::glmer(is_fibroblast ~ niche * status * malignancy + (1 | sample_id),
                data = df, family = binomial(),
                control = lme4::glmerControl(optimizer = "bobyqa")),
    error = function(e) { message("El modelo mixto no convergio: ", e$message); NULL }
  )
  if (!is.null(model_mixed)) {
    print(summary(model_mixed))
    drop1_mixed <- tryCatch(drop1(model_mixed, test = "Chisq"),
                             error = function(e) { message("drop1 fallo en el modelo mixto: ", e$message); NULL })
    if (!is.null(drop1_mixed)) {
      print(drop1_mixed)
      write.csv(as.data.frame(drop1_mixed), "TABLE_fibroblast_GLMM_sensitivity_LRT_terms.csv")
    }
  }
} else {
  message("\n(Sensibilidad) 'lme4' no esta instalado -- se omite el modelo mixto. ",
          "Instalar con install.packages('lme4') si se quiere esa comprobacion.")
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_logistic_regression_LRT_terms.csv")
message("  TABLE_fibroblast_logistic_regression_coefficients_OR.csv")
message("  figures_fibroblast_CAF/FOREST_fibroblast_logistic_regression_OR.pdf/.svg/.tiff")
message("  (+ TABLE_fibroblast_GLMM_sensitivity_LRT_terms.csv si lme4 esta disponible)")
message("============================================================")
