# =============================================================================
# 86_blockB_arm_profile.R
# Perfil por BRAZO cromosomico de las celulas no epiteliales Malignant vs Normal (block B).
#  - Un CNV tumoral: cambios especificos por brazo (p.ej. 3q+, 8p-, 9p-), variables entre muestras.
#  - Un efecto tecnico/de estado: desplazamiento parecido en TODOS los brazos.
# Usa gexp_roll_wide.tsv.gz / hc.rds de cada muestra (numbat_output), centrado por el control
# inmune de la misma muestra (sin pocillos epithelial-like).
# Tambien compara nCount/nFeature entre Malignant y Normal (si el objeto `tumor` esta cargado).
# Uso (desde CellTyping):  source("86_blockB_arm_profile.R")
# Salida: TABLE_blockB_arm_profile_*.csv, figures_numbat/heatmaps/BARPLOT_arm_profile_*.{pdf,svg,png}
# =============================================================================
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(data.table); library(ggplot2) })
OUT_ROOT <- "/media/lopez_cascales/DATA2/MAYTE/numbat_output"
FIG_DIR  <- "figures_numbat/heatmaps"; dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
BLOCK_B  <- paste0("X", 209:219)
REGIONS  <- c("T cells", "Fibroblasts", "Mono/Macro/cDC/pDC")
MIN_N    <- 3     # celulas minimas por grupo y muestra

# centromeros hg38 (aprox., Mb) para separar p/q
cen <- c("1"=123.4,"2"=93.9,"3"=90.9,"4"=50.0,"5"=48.8,"6"=59.8,"7"=60.1,"8"=45.2,"9"=43.0,"10"=39.8,
         "11"=53.4,"12"=35.5,"13"=17.7,"14"=17.2,"15"=19.0,"16"=36.8,"17"=25.1,"18"=18.5,"19"=26.5,
         "20"=28.1,"21"=12.0,"22"=15.0) * 1e6
gtf <- get("gtf_hg38", envir = asNamespace("numbat"))
pos_col <- intersect(c("gene_start", "start", "gene_start_hg38"), names(gtf))[1]
message("columnas de gtf_hg38: ", paste(names(gtf), collapse = ", "), " | posicion: ", pos_col)

arm_means <- function(s) {
  d <- file.path(OUT_ROOT, s)
  f_hc <- file.path(d, "hc.rds"); f_g <- file.path(d, "gexp_roll_wide.tsv.gz")
  if (!file.exists(f_hc) || !file.exists(f_g)) return(NULL)
  hc <- readRDS(f_hc); g <- data.table::fread(f_g, data.table = FALSE)
  if (!is.numeric(g[[1]])) { rn <- g[[1]]; g <- g[, -1, drop = FALSE]; rownames(g) <- rn }
  M <- as.matrix(g)
  if (is.null(rownames(M)) || mean(rownames(M) %in% hc$labels) < 0.5) M <- t(M)
  chr <- sub("^chr", "", as.character(gtf$CHROM[match(colnames(M), gtf$gene)]))
  pos <- if (!is.na(pos_col)) gtf[[pos_col]][match(colnames(M), gtf$gene)] else NA_real_
  ok  <- !is.na(chr) & chr %in% as.character(1:22)
  M <- M[, ok, drop = FALSE]; chr <- chr[ok]; pos <- pos[ok]
  arm <- if (!is.na(pos_col)) paste0(chr, ifelse(pos < cen[chr], "p", "q")) else chr
  keep <- names(which(table(arm) >= 30))
  ix <- split(seq_along(arm), arm)[keep]
  A <- sapply(ix, function(i) rowMeans(M[, i, drop = FALSE], na.rm = TRUE))
  data.frame(sample = s, barcode = rownames(M), A, check.names = FALSE, stringsAsFactors = FALSE)
}

arms <- bind_rows(lapply(BLOCK_B, function(s) { r <- try(arm_means(s), silent = TRUE); if (inherits(r, "try-error")) NULL else r }))
arm_names <- setdiff(names(arms), c("sample", "barcode"))
message("celulas: ", nrow(arms), " | brazos: ", length(arm_names))

sc <- read.csv("TABLE_numbat_expression_cnv_score_per_cell.csv", stringsAsFactors = FALSE) %>%
  select(sample, barcode, Region, Malignancy, compartment, epi_like)
x <- arms %>% inner_join(sc, by = c("sample", "barcode"))
long <- x %>% pivot_longer(all_of(arm_names), names_to = "arm", values_to = "val")
imm <- long %>% filter(compartment == "Immune", !epi_like) %>% group_by(sample, arm) %>%
  summarise(imm_med = median(val, na.rm = TRUE), .groups = "drop")
long <- long %>% left_join(imm, by = c("sample", "arm")) %>% mutate(val_c = val - imm_med)

# diferencia Malignant - Normal por muestra, region y brazo
diff_s <- long %>% filter(Region %in% REGIONS, Malignancy %in% c("Malignant", "Normal")) %>%
  group_by(sample, Region, arm, Malignancy) %>%
  summarise(n = n(), med = median(val_c, na.rm = TRUE), .groups = "drop") %>% filter(n >= MIN_N) %>%
  pivot_wider(names_from = Malignancy, values_from = c(n, med)) %>% filter(!is.na(med_Malignant), !is.na(med_Normal)) %>%
  mutate(dif = med_Malignant - med_Normal)
summ <- diff_s %>% group_by(Region, arm) %>%
  summarise(n_muestras = n(), dif_media = mean(dif), pct_muestras_positivas = round(100 * mean(dif > 0)), .groups = "drop")
write.csv(summ, "TABLE_blockB_arm_profile_summary.csv", row.names = FALSE)

message("\n=== Desplazamiento global vs especifico por brazo (Malignant - Normal) ===")
glob <- summ %>% group_by(Region) %>%
  summarise(n_brazos = n(), desplazamiento_global = round(mean(dif_media), 4),
            sd_entre_brazos = round(sd(dif_media), 4), brazos_positivos = sum(dif_media > 0), .groups = "drop")
print(as.data.frame(glob), row.names = FALSE)
message("Lectura: si desplazamiento_global >> sd_entre_brazos y casi todos los brazos son positivos -> efecto global (no CNV).")
message("          Si hay brazos que destacan con signo distinto -> mirar si coinciden con CNVs tipicos de HNSCC.")
for (r in unique(summ$Region)) {
  top <- summ %>% filter(Region == r) %>% arrange(desc(abs(dif_media))) %>% head(8)
  message("\nBrazos con mayor |dif| en ", r, ":"); print(as.data.frame(top), row.names = FALSE)
}

lv <- unique(summ$arm)[order(as.integer(sub("[pq]$", "", unique(summ$arm))), grepl("q$", unique(summ$arm)))]
summ$arm <- factor(summ$arm, levels = lv); diff_s$arm <- factor(diff_s$arm, levels = lv)
p <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_point(data = diff_s, aes(arm, dif), colour = "grey70", size = 0.8, position = position_jitter(width = 0.15, height = 0)) +
  geom_col(data = summ, aes(arm, dif_media), fill = "#C0392B", alpha = 0.55, width = 0.6) +
  facet_wrap(~ Region, ncol = 1) + theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6)) +
  labs(x = "Brazo cromosomico", y = "Malignant - Normal (expresion relativa, centrada por muestra)",
       title = "Block B: perfil por brazo (barras = media entre muestras; puntos = muestras)")
for (e in c("pdf", "svg", "png")) ggsave(file.path(FIG_DIR, paste0("BARPLOT_arm_profile_blockB.", e)), p, width = 10, height = 8, dpi = 300)

# ---- calidad: nCount / nFeature (Malignant vs Normal) ----------------------
if (exists("tumor")) {
  covs <- intersect(c("nCount_RNA", "nFeature_RNA", "percent.mt"), colnames(tumor@meta.data))
  cmap <- read.csv("TABLE_numbat_cell_barcode_map.csv", stringsAsFactors = FALSE)[, c("sample", "barcode", "cell")]
  md <- tumor@meta.data[, covs, drop = FALSE]; md$cell <- rownames(md)
  q <- sc %>% filter(sample %in% BLOCK_B, Region %in% REGIONS, Malignancy %in% c("Malignant", "Normal")) %>%
    inner_join(cmap, by = c("sample", "barcode")) %>% inner_join(md, by = "cell")
  message("\n=== Calidad: mediana por region x malignancy (block B) ===")
  print(as.data.frame(q %>% group_by(Region, Malignancy) %>%
          summarise(n = n(), across(all_of(covs), ~ round(median(.x, na.rm = TRUE), 1)), .groups = "drop")), row.names = FALSE)
  for (r in c("T cells", "Fibroblasts")) for (v in covs) {
    g <- q[q$Region == r, ]
    message(r, " ", v, ": Wilcoxon Malignant vs Normal p = ", signif(wilcox.test(g[[v]] ~ g$Malignancy)$p.value, 3))
  }
} else message("\n(carga el objeto `tumor` para comparar nCount/nFeature)")
message("\nLISTO")
