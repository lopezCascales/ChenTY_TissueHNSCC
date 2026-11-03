# =============================================================================
# 96_TAM_signatures_CD4_meta_vs_nonmeta.R
# Firmas de macrofagos/monocitos de Coulton et al. 2024 (Nat Commun 15:5665, atlas pan-cancer
# de TAM, 23 clusters) puntuadas por celula en CD4+ y CD4-, metastasis vs no metastasis,
# Niche y Nonniche. NO necesita comparacion por log fold change: es un score por celula
# (AddModuleScore, set.seed(1234), 19 bins como en el resto del proyecto).
#
# "Positividad" (umbral de expresion basal), dos opciones, ambas en la tabla:
#   pct_above_0    : % de celulas con score > 0 (mas que los genes control de igual expresion)
#   pct_above_Tref : % de celulas por encima del percentil 95 del score en celulas CD3+
#                    (referencia que no deberia expresar programas de macrofago; no se calcula
#                    para 20_TDoub, que es una firma de linfocito T)
# Estadistica (por Niche, por Nonniche y tambien con ambos juntos, "All niches"): (a) por celula, Wilcoxon meta vs nonmeta dentro de cada niche x CD4 (con la
# salvedad de pseudoreplicacion) y (b) por paciente: mediana por paciente y Wilcoxon.
#
# IMPORTANTE: las listas de genes son PROVISIONALES (genes citados en el texto/figura del
# paper). Las firmas exactas estan en Supplementary Data 5/6. Si existe en esta carpeta
# TAM_signatures_Coulton2024.csv (columnas: signature,gene) se usa ese archivo en su lugar.
#
# Uso (desde CellTyping):  source("96_TAM_signatures_CD4_meta_vs_nonmeta.R")
# Variables: PATIENT_COL (orig.ident) | RESTRICT = all | CD3neg | myeloid | COMPARTMENT = all | Immune | Tumor
#   RESTRICT=myeloid: CD3- y >=2 de 10 genes mieloides detectados (LYZ, CD68, CSF1R, CD14, CD163, MS4A7,
#   C1QA, C1QB, AIF1, FCER1G). Los archivos de salida llevan el sufijo _<RESTRICT> (salvo "all").
# Requiere: reference_atlas/query_niche_mapped.rds y query_nonniche_mapped.rds (script 60)
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(ggplot2) })
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count
PATIENT_COL <- Sys.getenv("PATIENT_COL", "orig.ident")
RESTRICT    <- Sys.getenv("RESTRICT", "all")
COMPARTMENT <- Sys.getenv("COMPARTMENT", "all")
SIG_FILE    <- "TAM_signatures_Coulton2024.csv"
fn <- function(x) if (RESTRICT == "all") x else sub("(\\.[a-z]+)$", paste0("_", RESTRICT, "\\1"), x)
GOLD <- c("5_StressMac", "6_SPP1AREGMac", "8_IFNGMac", "11_MetalloMac", "17_IFNMac3", "21_HemeMac", "22_IFNMac4")

sigs <- list(
  "0_AlvMac" = c("FABP4", "MCEMP1"),
  "1_MetM2Mac" = c("SELENOP", "SLC40A1", "PLTP", "F13A1", "FUCA2", "LYVE1", "FOLR2"),
  "2_C3Mac" = c("C3", "PLD4", "HLA-DPA1", "HLA-DPB1"),
  "3_ICIMac1" = c("SPP1", "RNASE1", "NUPR1", "TREM2"),
  "4_ICIMac2" = c("TREM2", "APOE", "APOC1"),
  "5_StressMac" = c("HSPA6", "HSPA1A", "HSPA1B", "DNAJB1", "HSPB1", "HSPH1", "HSPD1", "HSP90AA1", "BAG3"),
  "6_SPP1AREGMac" = c("CCL20", "CXCL3"),
  "7_IFNMac" = c("CCL2", "CCL8", "CCL4L2", "CCL3L3"),
  "8_IFNGMac" = c("CXCL9", "CXCL10", "MMP9", "VAMP5"),
  "9_AngioMac" = c("VEGFA", "VCAN", "THBS1", "AREG", "EREG", "IL1B"),
  "10_InflamMac" = c("CCL3L3", "CCL4L2", "CXCL8", "IL1B", "TNF", "CCL4", "CCL3"),
  "11_MetalloMac" = c("MT1G", "MT1X", "MT2A", "MT1E", "MT1H", "MT1F", "MT1M"),
  "13_CalciumMac" = c("FN1", "S100A6", "S100A10", "S100A4"),
  "14_ProliMac" = c("MKI67", "TOP2A", "CDK1", "CDKN3", "CKS1B", "CENPF", "STMN1", "H4C3"),
  "16_ECMHomeoMac" = c("MMP9", "TIMP1"),
  "17_IFNMac3" = c("ISG15", "CXCL10", "CCL8"),
  "18_ECMMac" = c("COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2", "COL6A3", "SPARC", "SPARCL1"),
  "19_ClassMono" = c("S100A8", "S100A9", "S100A12", "VCAN", "LYZ"),
  "20_TDoub" = c("NKG7", "TRBC2", "CD3D", "IGKC"),
  "21_HemeMac" = c("SLC40A1", "SELENOP", "CD163", "HMOX1"),
  "22_IFNMac4" = c("IFITM2", "LST1"))
if (file.exists(SIG_FILE)) {
  sg <- read.csv(SIG_FILE, stringsAsFactors = FALSE); sigs <- split(sg$gene, sg$signature)
  message("Firmas leidas de ", SIG_FILE, " (", length(sigs), ")")
} else message("Usando firmas PROVISIONALES (genes del texto/figura); ver cabecera del script.")

# ---- objeto: Niche + Nonniche, ambos compartimentos --------------------------------
ld <- function(p, nm) { o <- readRDS(p); DefaultAssay(o) <- "RNA"; o$niche <- nm
  if (COMPARTMENT != "all") o <- subset(o, cells = colnames(o)[o$compartment == COMPARTMENT]); o }
no <- ld("reference_atlas/query_niche_mapped.rds", "Niche"); nn <- ld("reference_atlas/query_nonniche_mapped.rds", "Nonniche")
common <- intersect(rownames(no), rownames(nn))
obj <- merge(no[common, ], nn[common, ]); DefaultAssay(obj) <- "RNA"; obj <- JoinLayers(obj, assay = "RNA")
rm(no, nn); gc()
obj <- NormalizeData(obj, verbose = FALSE)
message("celulas: ", ncol(obj), " | compartimento = ", COMPARTMENT)

# ---- CD3 / CD4 / CD8 por conteo > 0 (igual que script 73) ---------------------------
m <- GetAssayData(obj, assay = "RNA", layer = "counts")
pk <- function(g) { g <- intersect(g, rownames(m)); if (!length(g)) rep(FALSE, ncol(m)) else Matrix::colSums(m[g, , drop = FALSE] > 0) > 0 }
MY <- intersect(c("LYZ", "CD68", "CSF1R", "CD14", "CD163", "MS4A7", "C1QA", "C1QB", "AIF1", "FCER1G"), rownames(m))
obj$n_myeloid <- Matrix::colSums(m[MY, , drop = FALSE] > 0)
obj$CD3_pos <- pk(c("CD3D", "CD3E")); obj$CD4_pos <- pk("CD4"); obj$CD8_pos <- pk(c("CD8A", "CD8B"))

# ---- scores -----------------------------------------------------------------------
sigs_f <- lapply(sigs, function(g) intersect(g, rownames(obj)))
miss <- sapply(names(sigs), function(n) paste(setdiff(sigs[[n]], sigs_f[[n]]), collapse = ","))
if (any(nzchar(miss))) { message("Genes ausentes del panel:"); print(miss[nzchar(miss)]) }
sigs_f <- sigs_f[sapply(sigs_f, length) >= 2]
set.seed(1234)
obj <- AddModuleScore(obj, features = sigs_f, name = "TAMsig", nbin = 19, ctrl = 50, seed = 1234)
sc_cols <- paste0("TAMsig", seq_along(sigs_f)); names(sc_cols) <- names(sigs_f)

df <- obj@meta.data
df$cell <- rownames(df); df$patient <- as.character(df[[PATIENT_COL]])
df$CD4 <- ifelse(df$CD4_pos, "CD4+", "CD4-")
for (n in names(sc_cols)) df[[paste0("sig_", n)]] <- df[[sc_cols[[n]]]]
sigvars <- paste0("sig_", names(sc_cols))

# umbral basal: P95 del score en celulas CD3+ (antes de cualquier restriccion)
thr <- sapply(sigvars, function(v) quantile(df[[v]][df$CD3_pos], 0.95, na.rm = TRUE)); names(thr) <- names(sc_cols)
thr["20_TDoub"] <- NA
write.csv(data.frame(signature = names(thr), P95_CD3pos_reference = thr), fn("TABLE_TAM_signature_Tref_thresholds.csv"), row.names = FALSE)

if (RESTRICT == "CD3neg") df <- df[!df$CD3_pos, ]
if (RESTRICT == "myeloid") df <- df[!df$CD3_pos & df$n_myeloid >= 2, ]
df <- df %>% mutate(status = ifelse(status == "metastasis", "metastasis", "nonmetastasis"))
write.csv(df %>% select(cell, niche, status, compartment, patient, CD3_pos, CD4_pos, CD8_pos, all_of(sigvars)),
          fn("TABLE_TAM_signature_scores_per_cell.csv"), row.names = FALSE)
cat("\n=== celulas por niche x status x CD4 (RESTRICT=", RESTRICT, ") ===\n", sep = "")
print(as.data.frame(df %>% count(niche, status, CD4)), row.names = FALSE)

long <- df %>% select(cell, niche, status, CD4, patient, all_of(sigvars)) %>%
  pivot_longer(all_of(sigvars), names_to = "signature", values_to = "score") %>%
  mutate(signature = sub("^sig_", "", signature))
long$thr <- thr[long$signature]
# niche "All niches" = Niche + Nonniche juntos (meta vs nonmeta sin separar por niche)
long_t <- bind_rows(long, long %>% mutate(niche = "All niches"))

# ---- resumen por grupo --------------------------------------------------------------
summ <- long_t %>% group_by(signature, niche, status, CD4) %>%
  summarise(n = n(), mean_score = mean(score), median_score = median(score),
            pct_above_0 = 100 * mean(score > 0),
            pct_above_Tref = ifelse(is.na(first(thr)), NA_real_, 100 * mean(score > first(thr))), .groups = "drop")
write.csv(summ, fn("TABLE_TAM_signature_summary_by_group.csv"), row.names = FALSE)

# ---- tests meta vs nonmeta ----------------------------------------------------------
wt <- function(x, g) if (sum(g == "metastasis") >= 3 && sum(g == "nonmetastasis") >= 3)
  tryCatch(wilcox.test(x ~ g, exact = FALSE)$p.value, error = function(e) NA_real_) else NA_real_
cellT <- long_t %>% group_by(signature, niche, CD4) %>%
  summarise(n_meta = sum(status == "metastasis"), n_nonmeta = sum(status == "nonmetastasis"),
            diff_mean_meta_minus_nonmeta = mean(score[status == "metastasis"]) - mean(score[status == "nonmetastasis"]),
            p_cell = wt(score, status), .groups = "drop") %>%
  group_by(niche, CD4) %>% mutate(padj_cell = p.adjust(p_cell, "BH")) %>% ungroup()
pat <- long_t %>% group_by(signature, niche, CD4, status, patient) %>% summarise(n = n(), med = median(score), .groups = "drop") %>% filter(n >= 3)
patT <- pat %>% group_by(signature, niche, CD4) %>%
  summarise(n_pat_meta = sum(status == "metastasis"), n_pat_nonmeta = sum(status == "nonmetastasis"),
            p_patient = if (n_pat_meta >= 2 && n_pat_nonmeta >= 2) tryCatch(wilcox.test(med ~ status, exact = FALSE)$p.value, error = function(e) NA_real_) else NA_real_,
            .groups = "drop")
tests <- cellT %>% left_join(patT, by = c("signature", "niche", "CD4")) %>% arrange(p_cell)
write.csv(tests, fn("TABLE_TAM_signature_tests_meta_vs_nonmeta.csv"), row.names = FALSE)
write.csv(pat, fn("TABLE_TAM_signature_by_patient.csv"), row.names = FALSE)
cat("\n=== GLOBAL: metastasis vs nonmetastasis, Niche y Nonniche juntos ===\n")
print(as.data.frame(tests %>% filter(niche == "All niches") %>% arrange(CD4, p_cell) %>% select(signature, CD4, n_meta, n_nonmeta, diff_mean_meta_minus_nonmeta, p_cell, padj_cell, n_pat_meta, n_pat_nonmeta, p_patient)), row.names = FALSE)
write.csv(tests %>% filter(niche == "All niches"), fn("TABLE_TAM_signature_tests_meta_vs_nonmeta_GLOBAL.csv"), row.names = FALSE)
cat("\n=== 15 mejores (p por celula; mira tambien p_patient) ===\n")
print(as.data.frame(tests %>% select(signature, niche, CD4, n_meta, n_nonmeta, diff_mean_meta_minus_nonmeta, p_cell, padj_cell, p_patient) %>% head(15)), row.names = FALSE)

# ---- graficos -----------------------------------------------------------------------
summ$grp <- paste(summ$niche, ifelse(summ$status == "metastasis", "meta", "nonmeta"), summ$CD4)
summ <- summ %>% group_by(signature) %>% mutate(z = as.numeric(scale(mean_score))) %>% ungroup()
sig_order <- names(sc_cols)
p1 <- ggplot(summ, aes(grp, factor(signature, levels = rev(sig_order)), fill = z)) + geom_tile(color = "white") +
  scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", name = "z (media\npor firma)") +
  theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, title = "Score medio de firmas de macrofago (Coulton 2024)")
ggsave(fn("HEATMAP_TAM_signatures_by_group.pdf"), p1, width = 8, height = 7, device = cairo_pdf)

g <- long %>% filter(signature %in% GOLD) %>% mutate(signature = factor(signature, levels = GOLD),
                                                      grp = paste(niche, ifelse(status == "metastasis", "meta", "nonmeta")))
p2 <- ggplot(g, aes(grp, score, fill = CD4)) + geom_boxplot(outlier.size = 0.3, width = 0.7) +
  scale_fill_manual(values = c("CD4-" = "#E41A1C", "CD4+" = "#00CFCF"), name = NULL) +
  facet_wrap(~ signature, scales = "free_y", ncol = 3) + theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank()) + labs(x = NULL, y = "score")
ggsave(fn("BOXPLOT_TAM_gold_signatures.pdf"), p2, width = 11, height = 9, device = cairo_pdf)
# ---- graficos GLOBALES: meta vs nonmeta ignorando el niche ----------------------------
sg <- summ %>% filter(niche == "All niches") %>% mutate(grp2 = paste(ifelse(status == "metastasis", "meta", "nonmeta"), CD4)) %>%
  group_by(signature) %>% mutate(z2 = as.numeric(scale(mean_score))) %>% ungroup()
p3 <- ggplot(sg, aes(grp2, factor(signature, levels = rev(sig_order)), fill = z2)) + geom_tile(color = "white") +
  scale_fill_gradient2(low = "#377EB8", mid = "white", high = "#E41A1C", name = "z (media\npor firma)") +
  theme_classic(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, title = "Score medio por firma: metastasis vs nonmetastasis (niche ignorado)")
ggsave(fn("HEATMAP_TAM_signatures_GLOBAL_meta_vs_nonmeta.pdf"), p3, width = 6, height = 7, device = cairo_pdf)
p4 <- ggplot(g, aes(status, score, fill = CD4)) + geom_boxplot(outlier.size = 0.3, width = 0.7) +
  scale_fill_manual(values = c("CD4-" = "#E41A1C", "CD4+" = "#00CFCF"), name = NULL) +
  facet_wrap(~ signature, scales = "free_y", ncol = 3) + theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank()) + labs(x = NULL, y = "score")
ggsave(fn("BOXPLOT_TAM_gold_signatures_GLOBAL_meta_vs_nonmeta.pdf"), p4, width = 11, height = 9, device = cairo_pdf)
message("\nLISTO: TABLE_TAM_signature_tests_meta_vs_nonmeta_GLOBAL.csv, *_GLOBAL_meta_vs_nonmeta.pdf; TABLE_TAM_signature_*.csv, HEATMAP_TAM_signatures_by_group.pdf, BOXPLOT_TAM_gold_signatures.pdf")
