# =============================================================================
# DIAGNOSTICO: distribucion de malignancy_probability por celltype
# =============================================================================
# LOGICA (por que este diagnostico, paso a paso):
#
# scMalignantFinder da dos cosas por celula: una etiqueta binaria
# (scMalignantFinder_prediction = "Malignant"/"Normal", que es simplemente
# malignancy_probability > 0.5) y la probabilidad continua en si
# (malignancy_probability, entre 0 y 1).
#
# El PROBLEMA de mirar solo el conteo binario (lo que ya viste: fibroblastos
# 93.8% malignant, pericitos 100% malignant) es que no distingue entre:
#   (a) una celula con probabilidad 0.97 -> el modelo esta MUY seguro
#   (b) una celula con probabilidad 0.51 -> el modelo esta justo en el
#       limite, practicamente adivinando
# Ambas cuentan igual como "Malignant" en la tabla de conteos, pero
# significan cosas muy distintas.
#
# Por eso este script mira la DISTRIBUCION COMPLETA de probabilidades por
# celltype, no solo el conteo por encima/debajo de 0.5. Si en epitelio la
# mayoria de las "Malignant" tienen probabilidad ~0.9+ (confianza alta), y
# en fibroblastos la mayoria de las "Malignant" tienen probabilidad ~0.5-0.6
# (justo pasando el corte), eso es la firma tipica de: doublets (celula
# tumoral + celula estromal capturadas juntas), contaminacion ambiental de
# RNA, o que el modelo simplemente no esta bien calibrado para ese tipo
# celular en concreto -- en los tres casos, la conclusion practica es la
# misma: no te fies de la etiqueta binaria para esos celltypes sin revisar
# mas.

library(Seurat)
library(dplyr)
library(ggplot2)
library(svglite)

setwd("~/LABMEMBERS/TSAIYING/TUMOR")

# -----------------------------------------------------------------------
# PASO 1: Cargar los datos y asegurarnos de tener scMalignantFinder unido
# -----------------------------------------------------------------------
# Preferimos el objeto ya fusionado (Tumor_6samples_multiAnnotated.rds, que
# genera el script 06) porque ya trae scMalignantFinder_prediction Y
# malignancy_probability pegados via AddMetaData. Si no existe todavia,
# caemos de vuelta al objeto original + el csv de resultados, y hacemos la
# union nosotros mismos aqui.
if (file.exists("Tumor_6samples_multiAnnotated.rds")) {
  tumor <- readRDS("Tumor_6samples_multiAnnotated.rds")
} else {
  tumor <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
  mal <- read.csv("scMalignantFinder_results.csv", row.names = 1)
  tumor <- AddMetaData(tumor, mal)
}

CELLTYPE_COL <- "singleRlabels_main"   # tu anotacion de referencia (SingleR)
MIN_CELLS_PER_TYPE <- 10                # celltypes con menos celulas que esto
                                         # se excluyen del grafico: con n=3 o
                                         # n=1 (Myocytes, Melanocytes...) la
                                         # "distribucion" no significa nada,
                                         # es solo ruido de muestreo

stopifnot("malignancy_probability" %in% colnames(tumor@meta.data))
stopifnot(CELLTYPE_COL %in% colnames(tumor@meta.data))

# -----------------------------------------------------------------------
# PASO 2: Construir una tabla limpia (una fila por celula) con lo que
#          necesitamos, y quitar los celltypes con muy pocas celulas
# -----------------------------------------------------------------------
df <- tumor@meta.data %>%
  dplyr::select(all_of(c(CELLTYPE_COL, "scMalignantFinder_prediction",
                          "malignancy_probability"))) %>%
  rename(celltype = 1, prediction = scMalignantFinder_prediction,
         prob = malignancy_probability) %>%
  filter(!is.na(celltype), !is.na(prob))

celltype_n <- df %>% count(celltype, name = "n_cells")
keep_celltypes <- celltype_n %>% filter(n_cells >= MIN_CELLS_PER_TYPE) %>% pull(celltype)

message("Celltypes excluidos por tener menos de ", MIN_CELLS_PER_TYPE, " celulas:")
print(celltype_n %>% filter(n_cells < MIN_CELLS_PER_TYPE))

df_plot <- df %>% filter(celltype %in% keep_celltypes)

# -----------------------------------------------------------------------
# PASO 3: Calcular, POR CELLTYPE, que tan lejos del limite (0.5) esta la
#          probabilidad tipica de las celulas llamadas "Malignant"
# -----------------------------------------------------------------------
# "distance_from_boundary" = |prob - 0.5| * 2, en escala 0-1:
#   0   = la celula esta justo en el limite de decision (maxima ambiguedad)
#   1   = la celula esta en 0 o en 1 (maxima confianza del modelo)
# Promediamos esto SOLO dentro de las celulas llamadas "Malignant" de cada
# celltype, para responder directamente: "cuando este celltype se llama
# maligno, ¿el modelo lo dice con confianza o esta adivinando?"
summary_tab <- df_plot %>%
  mutate(confidence = abs(prob - 0.5) * 2) %>%
  group_by(celltype) %>%
  summarise(
    n_cells            = n(),
    pct_malignant      = mean(prediction == "Malignant") * 100,
    median_prob_all    = median(prob),
    median_conf_malig  = median(confidence[prediction == "Malignant"], na.rm = TRUE),
    median_conf_normal = median(confidence[prediction == "Normal"],    na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    # Bandera practica: si mas de la mitad de las celulas "Malignant" de
    # este celltype tienen confianza < 0.3 (equivalente a prob entre
    # ~0.35 y ~0.65), lo marcamos como sospechoso de ser llamada ambigua
    # en vez de senal real.
    flag_borderline = median_conf_malig < 0.3
  ) %>%
  arrange(desc(pct_malignant))

write.csv(summary_tab, "TABLE_malignancy_probability_by_celltype.csv", row.names = FALSE)

message("\nCelltypes con llamadas 'Malignant' probablemente ambiguas (borderline):")
print(summary_tab %>% filter(flag_borderline) %>%
        dplyr::select(celltype, n_cells, pct_malignant, median_conf_malig))

# -----------------------------------------------------------------------
# PASO 4: Figura -- boxplot/violin de malignancy_probability por celltype,
#          con una linea horizontal en 0.5 marcando el limite de decision
# -----------------------------------------------------------------------
# Ordenamos los celltypes por % malignant (de mayor a menor) para que sea
# facil comparar visualmente con la tabla de conteos que ya tenias.
celltype_order <- summary_tab %>% arrange(desc(pct_malignant)) %>% pull(celltype)
df_plot$celltype <- factor(df_plot$celltype, levels = celltype_order)

dir.create("figures_tumor_celltyping", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 7, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

p_box <- ggplot(df_plot, aes(x = celltype, y = prob, fill = prediction)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.3, linewidth = 0.3,
               position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c("Malignant" = "#E41A1C", "Normal" = "#377EB8")) +
  coord_flip() +
  theme_classic(base_size = 11) +
  theme(legend.position = "top") +
  labs(title = "Distribucion de malignancy_probability por celltype",
       subtitle = "Linea discontinua = limite de decision (0.5). Cajas cerca de la linea = llamadas ambiguas.",
       x = NULL, y = "malignancy_probability", fill = NULL)

save_ggplot_multi(p_box, "figures_tumor_celltyping/BOXPLOT_malignancy_probability_by_celltype",
                   width = 9, height = max(6, 0.3 * length(celltype_order) + 2))

# -----------------------------------------------------------------------
# PASO 5: Figura complementaria -- solo la confianza (distancia a 0.5) de
#          las celulas llamadas "Malignant", para ver de un vistazo que
#          celltypes son fiables y cuales no
# -----------------------------------------------------------------------
p_conf <- summary_tab %>%
  mutate(celltype = factor(celltype, levels = rev(celltype_order))) %>%
  ggplot(aes(x = celltype, y = median_conf_malig, fill = flag_borderline)) +
  geom_col() +
  geom_hline(yintercept = 0.3, linetype = "dashed", color = "grey40") +
  scale_fill_manual(values = c("TRUE" = "#D94801", "FALSE" = "grey60"),
                     name = "Sospechoso\n(borderline)") +
  coord_flip() +
  theme_classic(base_size = 11) +
  labs(title = "Confianza mediana de las llamadas 'Malignant', por celltype",
       subtitle = "0 = en el limite de decision (ambiguo) | 1 = probabilidad cerca de 0 o 1 (confiado)",
       x = NULL, y = "Confianza mediana (celulas Malignant)")

save_ggplot_multi(p_conf, "figures_tumor_celltyping/BARPLOT_malignancy_confidence_by_celltype",
                   width = 8, height = max(6, 0.3 * length(celltype_order) + 2))

message("\nListo. Archivos generados:")
message("  TABLE_malignancy_probability_by_celltype.csv")
message("  figures_tumor_celltyping/BOXPLOT_malignancy_probability_by_celltype.*")
message("  figures_tumor_celltyping/BARPLOT_malignancy_confidence_by_celltype.*")
