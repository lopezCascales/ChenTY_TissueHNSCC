# =============================================================================
# BARPLOT -- %% Fibroblastos, MEDIA POR PACIENTE +/- SEM, con significancia
# =============================================================================
# Version en barras del script 44 (ANOVA/Kruskal-Wallis a nivel de
# paciente), en el mismo estilo visual que el barplot original a nivel de
# celula (script 42): 8 barras, coloreadas por malignancy, con n y
# significancia anotados.
#
# DIFERENCIA CLAVE con el script 42: la altura de la barra y el error NO
# se calculan pooleando todas las celulas de todos los pacientes juntas --
# se calcula el %% de fibroblastos DENTRO de cada paciente por separado,
# y la barra es la MEDIA de esos porcentajes entre pacientes (con SEM
# entre pacientes como barra de error). Esto es lo correcto dado que la
# unidad de replicacion real es el paciente, no la celula.
#
# Significancia: Wilcoxon rank-sum test SOBRE LOS PORCENTAJES POR PACIENTE
# (no sobre celulas), cada grupo vs una referencia fija, BH-corregido.
#
# IMPORTANTE: verifica primero si SAMPLE_COL debe ser "orig.ident" o
# "batch" -- si "batch" es el verdadero identificador de paciente (con
# menos niveles que "orig.ident"), cambia SAMPLE_COL abajo antes de correr.

library(Seurat)
library(dplyr)
library(ggplot2)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")

NICHE_COL     <- "sample"
STATUS_COL    <- "status"
MALIGNANT_COL <- "scMalignantFinder_prediction"
CELLTYPE_COL  <- "singleRlabels_main"
SAMPLE_COL    <- "orig.ident"   # <-- CAMBIA a "batch" si resulta ser el identificador real de paciente
REF_GROUP     <- "Nonniche - nonmetastasis - Normal"
MIN_CELLS_PER_STRATUM <- 10

dir.create("figures_fibroblast_CAF", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 11, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: %% de fibroblastos por PACIENTE x grupo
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
  mutate(pct_fibro = n_fibro / n_total * 100) %>%
  filter(n_total >= MIN_CELLS_PER_STRATUM) %>%
  mutate(group8 = paste0(niche, " - ", status, " - ", malignancy))

message("N pacientes distintos que pasan el filtro (>=", MIN_CELLS_PER_STRATUM, " celulas en algun grupo): ",
        length(unique(sample_comp$sample_id)))

group8_levels <- c(
  "Niche - metastasis - Malignant",    "Niche - metastasis - Normal",
  "Niche - nonmetastasis - Malignant", "Niche - nonmetastasis - Normal",
  "Nonniche - metastasis - Malignant", "Nonniche - metastasis - Normal",
  "Nonniche - nonmetastasis - Malignant", "Nonniche - nonmetastasis - Normal"
)
group8_levels <- group8_levels[group8_levels %in% unique(sample_comp$group8)]
sample_comp$group8 <- factor(sample_comp$group8, levels = group8_levels)

# =============================================================================
# PASO 2: media +/- SEM por grupo (entre pacientes)
# =============================================================================
group_summary <- sample_comp %>%
  group_by(group8) %>%
  summarise(
    n_patients = n(),
    mean_pct = mean(pct_fibro),
    sem_pct  = sd(pct_fibro) / sqrt(n()),
    .groups = "drop"
  )
write.csv(group_summary, "TABLE_fibroblast_composition_8groups_by_patient_mean.csv", row.names = FALSE)
message("\nMedia +/- SEM por grupo (nivel paciente):")
print(group_summary)

# =============================================================================
# PASO 3: Wilcoxon paciente-a-paciente, cada grupo vs REF_GROUP, BH
# =============================================================================
ref_vals <- sample_comp$pct_fibro[sample_comp$group8 == REF_GROUP]

pairwise_res <- lapply(setdiff(group8_levels, REF_GROUP), function(g) {
  g_vals <- sample_comp$pct_fibro[sample_comp$group8 == g]
  if (length(g_vals) < 2 || length(ref_vals) < 2) {
    return(data.frame(group8 = g, n_group = length(g_vals), n_ref = length(ref_vals), p_value = NA_real_))
  }
  wt <- wilcox.test(g_vals, ref_vals)
  data.frame(group8 = g, n_group = length(g_vals), n_ref = length(ref_vals), p_value = wt$p.value)
})
pairwise_res <- bind_rows(pairwise_res)
pairwise_res$padj <- p.adjust(pairwise_res$p_value, method = "BH")
pairwise_res$sig_stars <- case_when(
  is.na(pairwise_res$padj)  ~ "n/a (N insuf.)",
  pairwise_res$padj < 0.001 ~ "***",
  pairwise_res$padj < 0.01  ~ "**",
  pairwise_res$padj < 0.05  ~ "*",
  TRUE ~ "ns"
)
write.csv(pairwise_res, "TABLE_fibroblast_composition_8groups_by_patient_wilcoxon.csv", row.names = FALSE)
message("\nWilcoxon paciente-a-paciente vs referencia (", REF_GROUP, "):")
print(pairwise_res)

# =============================================================================
# PASO 4: figura -- barplot, mismo estilo que el script 42
# =============================================================================
plot_df <- group_summary %>%
  left_join(pairwise_res %>% dplyr::select(group8, sig_stars), by = "group8") %>%
  mutate(sig_stars = ifelse(is.na(sig_stars), "ref", sig_stars),
         malignancy = ifelse(grepl("Malignant$", group8), "Malignant", "Normal"))

p_bar <- ggplot(plot_df, aes(x = group8, y = mean_pct, fill = malignancy)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = pmax(0, mean_pct - sem_pct), ymax = mean_pct + sem_pct), width = 0.2) +
  geom_text(aes(label = sprintf("%.1f%%\n(n=%d pac.)\n%s", mean_pct, n_patients, sig_stars),
                y = mean_pct + sem_pct), vjust = -0.15, size = 2.6) +
  scale_fill_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#377EB8")) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top") +
  labs(title = "%% Fibroblastos -- media POR PACIENTE +/- SEM (los 8 grupos)",
       subtitle = paste0("Wilcoxon rank-sum (nivel paciente) vs ", REF_GROUP, ", BH-corregido | n pacientes en filtro: ",
                          length(unique(sample_comp$sample_id))),
       x = NULL, y = "% of cells (media entre pacientes)", fill = NULL) +
  ylim(0, max(plot_df$mean_pct + plot_df$sem_pct) * 1.35)

save_ggplot_multi(p_bar, "figures_fibroblast_CAF/BARPLOT_fibroblast_composition_8groups_by_patient",
                   width = 12, height = 7)

message("\n============================================================")
message("LISTO:")
message("  TABLE_fibroblast_composition_8groups_by_patient_mean.csv")
message("  TABLE_fibroblast_composition_8groups_by_patient_wilcoxon.csv")
message("  figures_fibroblast_CAF/BARPLOT_fibroblast_composition_8groups_by_patient.pdf/.svg/.tiff")
message("============================================================")
