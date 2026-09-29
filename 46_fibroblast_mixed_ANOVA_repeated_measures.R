# =============================================================================
# COMPOSICION DE FIBROBLASTOS -- ANOVA MIXTO / SPLIT-PLOT (repeated measures)
# =============================================================================
# CORRECCION respecto al script 44: aquel usaba aov() estandar, que asume
# diseno "completely randomized" -- cada fila una observacion totalmente
# independiente. Pero en este diseno, el MISMO paciente contribuye datos en
# varias celdas del 2x2x2 a la vez:
#   - niche y malignancy VARIAN DENTRO de cada paciente (el mismo paciente
#     tiene celulas Niche Y Nonniche, Malignant Y Normal) -- son factores
#     INTRA-sujeto (repeated measures)
#   - status (metastasis/nonmetastasis) es una propiedad fija del paciente
#     -- es un factor ENTRE-sujetos
#
# Este es un diseno mixto/split-plot clasico: 2 factores intra-sujeto
# (niche, malignancy) + 1 factor entre-sujetos (status). El test correcto
# es un ANOVA de medidas repetidas/split-plot, o su equivalente mas
# flexible con datos desbalanceados: un MODELO LINEAL MIXTO con el
# paciente como efecto aleatorio y niche*status*malignancy como efectos
# fijos -- esto es EXACTAMENTE lo mismo que ya escribimos como "analisis
# de sensibilidad" en el script 43, pero aqui es el analisis PRINCIPAL,
# no un extra.
#
# Por que modelo mixto (lmer) en vez de repeated-measures ANOVA clasico
# (aov con Error()): el ANOVA de medidas repetidas clasico requiere un
# diseno COMPLETO Y BALANCEADO (cada sujeto con datos en todas las
# celdas) -- con solo unos pocos pacientes y hasta 8 celdas del diseno,
# es muy probable que falten combinaciones para algunos pacientes. El
# modelo mixto maneja datos desbalanceados/incompletos sin problema, y da
# resultados equivalentes cuando el diseno SI esta balanceado.

library(Seurat)
library(dplyr)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

if (!requireNamespace("lme4", quietly = TRUE)) stop("Instala lme4: install.packages('lme4')")
if (!requireNamespace("lmerTest", quietly = TRUE)) stop("Instala lmerTest: install.packages('lmerTest')")
library(lme4)
library(lmerTest)   # anade p-valores (Satterthwaite) a los modelos de lme4

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"
SAMPLE_COL    <- "orig.ident"   # <-- CAMBIA a "batch" si es el identificador real de paciente
MIN_CELLS_PER_STRATUM <- 10

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: %% fibroblastos por paciente x grupo (igual que scripts 44/45)
# =============================================================================
tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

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
  mutate(pct_fibro = n_fibro / n_total * 100) %>%
  filter(n_total >= MIN_CELLS_PER_STRATUM) %>%
  mutate(
    asin_pct   = asin(sqrt(pct_fibro / 100)),
    niche      = factor(niche,      levels = c("Nonniche", "Niche")),
    status     = factor(status,     levels = c("nonmetastasis", "metastasis")),
    malignancy = factor(malignancy, levels = c("Normal", "Malignant"))
  )

# --- Confirmar que status es realmente constante DENTRO de cada paciente
#     (si no lo es, no es un factor entre-sujetos de verdad, y el diseno
#     mixto de abajo habria que replantearlo) -------------------------------
status_per_patient <- sample_comp %>% group_by(sample_id) %>% summarise(n_status = n_distinct(status))
n_inconsistent <- sum(status_per_patient$n_status > 1)
message("Pacientes con MAS de un status distinto (deberia ser 0 si status es entre-sujetos): ",
        n_inconsistent, " / ", nrow(status_per_patient))
if (n_inconsistent > 0) {
  message("AVISO: 'status' varia dentro de algun paciente -- no es puramente un factor ",
          "entre-sujetos como se asume aqui. Revisa esto antes de confiar en el modelo.")
}

message("\nN observaciones (paciente x grupo) en el modelo: ", nrow(sample_comp))
message("N pacientes distintos: ", length(unique(sample_comp$sample_id)))
print(table(sample_comp$niche, sample_comp$status, sample_comp$malignancy))

# =============================================================================
# PASO 2: MODELO LINEAL MIXTO -- niche*status*malignancy fijos,
#         paciente como efecto aleatorio (equivalente a split-plot ANOVA)
# =============================================================================
model_mixed <- lmerTest::lmer(
  asin_pct ~ niche * status * malignancy + (1 | sample_id),
  data = sample_comp
)

message("\n=== Resumen del modelo mixto ===")
print(summary(model_mixed))

message("\n=== Tabla ANOVA (tipo III, Satterthwaite) -- equivalente al split-plot ANOVA ===")
anova_res <- anova(model_mixed)
print(anova_res)

anova_df <- as.data.frame(anova_res)
anova_df$term <- rownames(anova_df)
write.csv(anova_df, "TABLE_fibroblast_mixed_ANOVA_results.csv", row.names = FALSE)

# --- Varianza explicada por paciente vs residual (¿cuanto pesa realmente
#     la correlacion intra-paciente que estamos corrigiendo?) --------------
vc <- as.data.frame(VarCorr(model_mixed))
message("\nComponentes de varianza (cuanta variabilidad es 'entre pacientes' vs 'residual'):")
print(vc)
write.csv(vc, "TABLE_fibroblast_mixed_ANOVA_variance_components.csv", row.names = FALSE)

# =============================================================================
# PASO 3: figura -- estimaciones marginales del modelo por grupo, con IC95%%
# =============================================================================
if (requireNamespace("emmeans", quietly = TRUE)) {
  library(emmeans)
  emm <- emmeans(model_mixed, ~ niche * status * malignancy)
  emm_df <- as.data.frame(emm)
  # deshacer la transformacion arcoseno-raiz para volver a %% interpretable
  emm_df <- emm_df %>%
    mutate(pct_est = (sin(emmean))^2 * 100,
           pct_lower = (sin(pmax(0, lower.CL)))^2 * 100,
           pct_upper = (sin(pmin(pi/2, upper.CL)))^2 * 100,
           group8 = paste0(niche, " - ", status, " - ", malignancy))
  write.csv(emm_df, "TABLE_fibroblast_mixed_ANOVA_estimated_means.csv", row.names = FALSE)

  # --- Comparaciones dos a dos: cada grupo vs una referencia fija, con
  #     correccion de Dunnett -- esto es lo que faltaba para poner asteriscos
  REF_GROUP <- "Nonniche - nonmetastasis - Normal"
  emm_df$group8 <- factor(emm_df$group8, levels = c(setdiff(emm_df$group8, REF_GROUP), REF_GROUP))

  # trt.vs.ctrl aplica el ajuste de Dunnett de forma NATIVA (metodo
  # multivariate-t, "mvt") al llamar summary() -- NO se recalcula con BH
  # por separado, para no descartar ese ajuste nativo
  contrasts_res <- contrast(emm, method = "trt.vs.ctrl",
                             ref = which(paste0(emm_df$niche, " - ", emm_df$status, " - ", emm_df$malignancy) == REF_GROUP))
  contrasts_df <- as.data.frame(summary(contrasts_res, adjust = "mvt"))   # "mvt" = ajuste de Dunnett
  contrasts_df$padj <- contrasts_df$p.value   # ya viene ajustado por Dunnett desde summary()
  contrasts_df$sig_stars <- case_when(
    contrasts_df$padj < 0.001 ~ "***", contrasts_df$padj < 0.01 ~ "**",
    contrasts_df$padj < 0.05  ~ "*",   TRUE ~ "ns"
  )
  write.csv(contrasts_df, "TABLE_fibroblast_mixed_ANOVA_pairwise_vs_reference.csv", row.names = FALSE)
  message("\n=== Comparaciones vs referencia (", REF_GROUP, "), ajuste de Dunnett ===")
  print(contrasts_df)

  # emparejar cada fila de contrastes con su grupo (el orden de contrast()
  # sigue el orden de niveles de emm, que coincide con emm_df sin la ref)
  non_ref_groups <- emm_df$group8[emm_df$group8 != REF_GROUP]
  contrasts_df$group8 <- as.character(non_ref_groups)[seq_len(nrow(contrasts_df))]

  emm_df <- emm_df %>%
    left_join(contrasts_df %>% dplyr::select(group8, sig_stars), by = "group8") %>%
    mutate(sig_stars = ifelse(is.na(sig_stars), "ref", sig_stars))

  p_emm <- ggplot(emm_df, aes(x = group8, y = pct_est, fill = malignancy)) +
    geom_col(width = 0.7) +
    geom_errorbar(aes(ymin = pct_lower, ymax = pct_upper), width = 0.2) +
    geom_text(aes(label = sig_stars, y = pct_upper), vjust = -0.3, size = 4) +
    scale_fill_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#377EB8")) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
    labs(title = "%% Fibroblastos -- estimaciones del modelo mixto (IC 95%%)",
         subtitle = paste0("Modelo: niche*status*malignancy fijos, paciente como efecto aleatorio | ",
                            "asteriscos = vs ", REF_GROUP, " (Dunnett)"),
         x = NULL, y = "% estimado (retrotransformado de arcoseno-raiz)", fill = NULL) +
    ylim(0, max(emm_df$pct_upper) * 1.15)

  save_ggplot_multi(p_emm, "figures_fibroblast_CAF/BARPLOT_fibroblast_mixed_ANOVA_estimates",
                     width = 12, height = 7)
} else {
  message("\n(Opcional) install.packages('emmeans') para las medias marginales estimadas y la figura.")
}

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_mixed_ANOVA_results.csv")
message("  TABLE_fibroblast_mixed_ANOVA_variance_components.csv")
message("  TABLE_fibroblast_mixed_ANOVA_estimated_means.csv  (si emmeans esta instalado)")
message("  figures_fibroblast_CAF/BARPLOT_fibroblast_mixed_ANOVA_estimates.*")
message("============================================================")
