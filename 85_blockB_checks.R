# =============================================================================
# 85_blockB_checks.R -- comprobaciones sobre la puntuacion de CNV (expresion) y Numbat
#   (1) Control inmune de Numbat: % llamado 'tumor' POR MUESTRA (clone_post)
#   (2) Block B, Malignant vs Normal de la misma region, a nivel de MUESTRA (apareado)
#   (3) Block B, Fibroblasts/T cells: ARN epitelial ambiental (n_epi) en Malignant vs Normal
#       y su relacion con la puntuacion de CNV
# Uso (desde CellTyping):  source("85_blockB_checks.R")
# Requiere: TABLE_numbat_expression_cnv_score_per_cell.csv (script 84) y, para (1),
#           TABLE_numbat_per_cell.csv (script 81 collect). Usa el objeto `tumor` si ya esta cargado.
# =============================================================================
suppressPackageStartupMessages(library(dplyr))
BLOCK_B <- paste0("X", 209:219)

# ---- (1) control inmune de Numbat por muestra -------------------------------
if (file.exists("TABLE_numbat_per_cell.csv")) {
  num <- read.csv("TABLE_numbat_per_cell.csv", stringsAsFactors = FALSE)
  if (!"epi_like" %in% names(num)) num$epi_like <- FALSE
  ctl <- num %>% filter(compartment == "Immune", !epi_like) %>%
    group_by(sample) %>%
    summarise(n_control = n(), n_tumor_called = sum(tumor_called),
              pct_tumor_called = round(100 * mean(tumor_called), 1), .groups = "drop")
  message("\n=== (1) Control inmune de Numbat llamado 'tumor', por muestra ===")
  print(as.data.frame(ctl), row.names = FALSE)
  grp <- num %>% filter(compartment != "Immune") %>%
    group_by(sample, region_label, malignancy) %>%
    summarise(n = n(), pct_tumor_called = round(100 * mean(tumor_called), 1), .groups = "drop")
  message("\n=== (1b) % 'tumor' de Numbat por muestra x region x malignancy ===")
  print(as.data.frame(grp), row.names = FALSE)
  if ("clone_opt" %in% names(num)) {
    message("\n=== (1c) clones de Numbat: composicion (control inmune vs resto) ===")
    print(as.data.frame(num %>% mutate(grupo = ifelse(compartment == "Immune" & !epi_like, "Immune control", "otras")) %>%
                          count(sample, clone_opt, grupo)), row.names = FALSE)
  }
} else message("(1) no hay TABLE_numbat_per_cell.csv: ejecuta el collect del 81 antes")

# ---- datos de puntuacion de CNV --------------------------------------------
sc <- read.csv("TABLE_numbat_expression_cnv_score_per_cell.csv", stringsAsFactors = FALSE)
sc$cell <- NULL   # evita cell.x / cell.y al cruzar con cmap
imm <- sc %>% filter(compartment == "Immune", !epi_like) %>% group_by(sample) %>%
  summarise(imm_med = median(cnv_score), .groups = "drop")
sc <- sc %>% left_join(imm, by = "sample") %>% mutate(cnv_c = cnv_score - imm_med)
d <- sc %>% filter(compartment != "Immune", Malignancy %in% c("Malignant", "Normal"), Region != "Epithelial") %>%
  mutate(block = ifelse(sample %in% BLOCK_B, "B", "A"))

# ---- (2) apareado a nivel de muestra ---------------------------------------
pm <- d %>% filter(block == "B", Region %in% c("Fibroblasts", "T cells")) %>%
  group_by(sample, Region, Malignancy) %>%
  summarise(n = n(), med = median(cnv_c), .groups = "drop") %>% filter(n >= 3)
w <- pm %>% select(-n) %>% tidyr::pivot_wider(names_from = Malignancy, values_from = med) %>% na.omit()
message("\n=== (2) Block B, mediana de la puntuacion por muestra (>=3 celulas por grupo) ===")
print(as.data.frame(w), row.names = FALSE)
for (r in unique(w$Region)) {
  g <- w[w$Region == r, ]
  p <- if (nrow(g) >= 5) wilcox.test(g$Malignant, g$Normal, paired = TRUE)$p.value else NA
  message(r, ": ", nrow(g), " muestras; Malignant > Normal en ", sum(g$Malignant > g$Normal),
          "/", nrow(g), "; Wilcoxon apareado p = ", signif(p, 3))
}

# ---- (3) ARN epitelial ambiental -------------------------------------------
if (!exists("tumor")) tumor <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
suppressPackageStartupMessages(library(Seurat))
epi <- intersect(c("KRT5","KRT14","KRT17","KRT15","KRT19","KRT8","KRT18","EPCAM","SFN","S100A2"), rownames(tumor))
mt <- FetchData(tumor, epi, layer = "data"); mt$cell <- rownames(mt); mt$n_epi <- rowSums(mt[, epi] > 0)
cmap <- read.csv("TABLE_numbat_cell_barcode_map.csv", stringsAsFactors = FALSE)[, c("sample", "barcode", "cell")]
x <- d %>% filter(block == "B", Region %in% c("Fibroblasts", "T cells")) %>%
  inner_join(cmap, by = c("sample", "barcode")) %>%
  inner_join(mt[, c("cell", "n_epi")], by = "cell")
message("\n=== (3) celdas cruzadas con el objeto tumor: ", nrow(x), " de ",
        sum(d$block == "B" & d$Region %in% c("Fibroblasts", "T cells")), " ===")
if (nrow(x) > 0) {
  print(as.data.frame(x %>% group_by(Region, Malignancy) %>%
                        summarise(n = n(), mediana_n_epi = median(n_epi), mediana_cnv_c = round(median(cnv_c), 3), .groups = "drop")),
        row.names = FALSE)
  for (r in c("Fibroblasts", "T cells")) {
    g <- x[x$Region == r, ]
    message(r, ": n_epi Malignant vs Normal, Wilcoxon p = ", signif(wilcox.test(n_epi ~ Malignancy, g)$p.value, 3))
  }
  ct <- cor.test(x$n_epi, x$cnv_c, method = "spearman", exact = FALSE)
  message("Spearman n_epi vs puntuacion CNV: rho = ", round(ct$estimate, 3), ", p = ", signif(ct$p.value, 3))
  write.csv(x, "TABLE_blockB_nepi_vs_cnv_score.csv", row.names = FALSE)
} else message("No cruzan los nombres de celda con el objeto tumor: revisa rownames(tumor)")
message("\nLISTO")
