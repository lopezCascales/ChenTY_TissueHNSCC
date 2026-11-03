# =============================================================================
# 97_filter_CD4pos_CD4neg_DE.R
# Filtrado simetrico de contaminacion y DEGs meta vs nonmeta en CD4+ y CD4-.
#   CD4- : se QUITAN las celulas que detectan (conteo > 0) >= MIN_IMMUNE genes de la lista inmune
#          (CD3E CD3D TRAC NCAM1 NCR1 CD19 IGHM LYZ CD14 FCGR3A CD74 HLA-DRA HLA-DPB1 CPA3 TPSAB1 CTSG)
#          -> quedan celulas no inmunes (epitelial, endotelial, fibroblastos, queratinocitos)
#   CD4+ : se QUITAN las celulas con >= EPI_MIN de 10 genes epiteliales detectados (contaminacion no
#          inmune; mismo criterio que los controles inmunes de Numbat)
# Salidas: conteos filtradas/no filtradas, sensibilidad del umbral, barplots por batch (n y %),
#          DEGs meta vs nonmeta en Niche, Nonniche y Global, para CD4+ y CD4- (limma + Wilcoxon + LR + LSVC).
# Uso (desde CellTyping):  source("97_filter_CD4pos_CD4neg_DE.R")
# Objetos nuevos: CD4pos_Immune_cleaned.rds (CD4+ sin contaminacion no inmune) y CD4neg_Tumor_cleaned.rds (CD4- sin inmune).
# Variables: COMP_POS (all|Tumor|Immune, defecto all) y COMP_NEG (defecto Tumor: el compartimento de las 329/480/375/435),
#   BATCH_COL (defecto "batch"), MIN_IMMUNE (1), EXCL_MHC2 ("no"|"yes": quita CD74/HLA-DRA/HLA-DPB1
#   de la lista), EPI_MIN (8), MIN_CELLS_DE (10)
# Requiere: reference_atlas/query_niche_mapped.rds y query_nonniche_mapped.rds (script 60)
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tidyr); library(ggplot2); library(limma); library(presto) })
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count
COMP_POS <- Sys.getenv("COMP_POS", "all"); COMP_NEG <- Sys.getenv("COMP_NEG", "Tumor"); BATCH_COL <- Sys.getenv("BATCH_COL", "batch")
MIN_IMMUNE <- as.integer(Sys.getenv("MIN_IMMUNE", "1")); EXCL_MHC2 <- Sys.getenv("EXCL_MHC2", "no")
EPI_MIN <- as.integer(Sys.getenv("EPI_MIN", "8")); MIN_CELLS_DE <- as.integer(Sys.getenv("MIN_CELLS_DE", "10"))
TAG <- Sys.getenv("TAG", "")   # sufijo para no sobrescribir salidas al cambiar el filtro, p.ej. TAG="_MHC2out_min2"
FATE_FILE <- Sys.getenv("FATE_FILE", "")          # CSV (cell, fate) del script 100: sustituye el filtro por umbral de genes
EXCL_AMBIENT <- Sys.getenv("EXCL_AMBIENT", "no")  # "yes": excluye del DE queratinas, inmunoglobulinas, mastocito, hemoglobina, XIST/genes Y
fn <- function(x) sub("(\\.[a-z]+)$", paste0(TAG, "\\1"), x)
CUTOFFpadj <- 0.05; CUTOFFfc <- log2(1.1)
IMMUNE_GENES <- c("CD3E", "CD3D", "TRAC", "NCAM1", "NCR1", "CD19", "IGHM", "LYZ", "CD14", "FCGR3A", "CD74", "HLA-DRA", "HLA-DPB1", "CPA3", "TPSAB1", "CTSG")
MHC2 <- c("CD74", "HLA-DRA", "HLA-DPB1")
EPI <- c("KRT5", "KRT14", "KRT17", "KRT15", "KRT19", "KRT8", "KRT18", "EPCAM", "SFN", "S100A2")
FIGDIR <- paste0("figures_filter_CD4", TAG); dir.create(FIGDIR, showWarnings = FALSE); dir.create("DE_results", showWarnings = FALSE)

# ---- objeto combinado Niche + Nonniche ---------------------------------------------
ld <- function(p, nm) { o <- readRDS(p); DefaultAssay(o) <- "RNA"; o$niche <- nm; o }
no <- ld("reference_atlas/query_niche_mapped.rds", "Niche"); nn <- ld("reference_atlas/query_nonniche_mapped.rds", "Nonniche")
common <- intersect(rownames(no), rownames(nn))
obj <- merge(no[common, ], nn[common, ]); DefaultAssay(obj) <- "RNA"; obj <- JoinLayers(obj, assay = "RNA"); rm(no, nn); gc()
if (!BATCH_COL %in% colnames(obj@meta.data)) stop("No existe la columna '", BATCH_COL, "'. Columnas: ", paste(colnames(obj@meta.data), collapse = ", "), "  -> BATCH_COL=<columna>")
message("celulas cargadas (todos los compartimentos): ", ncol(obj), " | CD4+ de: ", COMP_POS, " | CD4- de: ", COMP_NEG)

m <- GetAssayData(obj, assay = "RNA", layer = "counts")
ig_all <- intersect(IMMUNE_GENES, rownames(m)); ig_miss <- setdiff(IMMUNE_GENES, rownames(m))
if (length(ig_miss)) message("Genes inmunes ausentes del panel: ", paste(ig_miss, collapse = ", "))
ig <- if (EXCL_MHC2 == "yes") setdiff(ig_all, MHC2) else ig_all
ep <- intersect(EPI, rownames(m))
det <- function(g) as.matrix(m[g, , drop = FALSE] > 0)
D_imm <- det(ig_all)
obj$n_imm <- colSums(D_imm[ig, , drop = FALSE]); obj$n_epi <- Matrix::colSums(m[ep, , drop = FALSE] > 0)
obj$CD4_pos <- as.numeric(m["CD4", ] > 0) == 1

df <- obj@meta.data; df$cell <- rownames(df)
df <- df %>% mutate(CD4grp = ifelse(CD4_pos, "CD4+", "CD4-"), status = ifelse(status == "metastasis", "metastasis", "nonmetastasis"),
                    batch = as.character(.data[[BATCH_COL]]), niche_status = paste(niche, status),
                    fate = ifelse((CD4grp == "CD4-" & n_imm >= MIN_IMMUNE) | (CD4grp == "CD4+" & n_epi >= EPI_MIN), "removed", "kept"),
                    detected_immune_genes = apply(D_imm[ig_all, cell, drop = FALSE], 2, function(z) paste(ig_all[z], collapse = ";")))
# alcance: CD4+ de COMP_POS (defecto: todas, son inmunes por definicion) y CD4- de COMP_NEG (defecto: Tumor)
df <- df %>% filter((CD4grp == "CD4+" & (COMP_POS == "all" | compartment == COMP_POS)) | (CD4grp == "CD4-" & (COMP_NEG == "all" | compartment == COMP_NEG)))
if (nzchar(FATE_FILE)) {
  ff <- read.csv(FATE_FILE, stringsAsFactors = FALSE); df$fate <- ff$fate[match(df$cell, ff$cell)]
  if (anyNA(df$fate)) stop(sum(is.na(df$fate)), " celulas sin destino en ", FATE_FILE, " (alcance distinto: revisa COMP_POS/COMP_NEG)")
  message("destino (fate) tomado de ", FATE_FILE)
}
write.csv(df %>% select(cell, niche, status, batch, compartment, CD4grp, n_imm, n_epi, fate, detected_immune_genes),
          fn("TABLE_CD4_filter_per_cell.csv"), row.names = FALSE)

# ---- objetos nuevos: CD4+ Immune (limpia de contaminacion no inmune) y CD4- Tumor (limpia de inmune) ----
obj <- AddMetaData(obj, df[, c("CD4grp", "fate", "batch", "niche_status", "n_imm", "n_epi", "detected_immune_genes")][match(colnames(obj), df$cell), ] %>% `rownames<-`(colnames(obj)))
mk <- function(g) { o <- subset(obj, cells = df$cell[df$CD4grp == g & df$fate == "kept"]); DefaultAssay(o) <- "RNA"; NormalizeData(o, verbose = FALSE) }
obj_pos <- mk("CD4+"); obj_neg <- mk("CD4-")
saveRDS(obj_pos, fn("CD4pos_Immune_cleaned.rds")); saveRDS(obj_neg, fn("CD4neg_Tumor_cleaned.rds"))
message("CD4pos_Immune_cleaned.rds: ", ncol(obj_pos), " celulas | CD4neg_Tumor_cleaned.rds: ", ncol(obj_neg), " celulas")

# ---- 1) filtradas vs no filtradas --------------------------------------------------
cnt <- df %>% count(CD4grp, niche, status, fate) %>% pivot_wider(names_from = fate, values_from = n, values_fill = 0) %>%
  mutate(total = kept + removed, pct_removed = round(100 * removed / total, 1)) %>% arrange(CD4grp, niche, status)
cnt_tot <- df %>% count(CD4grp, fate) %>% pivot_wider(names_from = fate, values_from = n, values_fill = 0) %>%
  mutate(total = kept + removed, pct_removed = round(100 * removed / total, 1))
cat("\n=== Celulas filtradas (removed) y conservadas (kept) por grupo ===\n"); print(as.data.frame(cnt), row.names = FALSE)
cat("\n=== Totales ===\n"); print(as.data.frame(cnt_tot), row.names = FALSE)
write.csv(cnt, fn("TABLE_CD4_filter_counts_by_group.csv"), row.names = FALSE)

# ---- 2) que genes tiran de la eliminacion en CD4- (y sensibilidad del umbral) ---------
neg <- df$CD4grp == "CD4-"
D_neg <- D_imm[, df$cell[neg], drop = FALSE]   # D_imm tiene TODAS las celulas; df ya esta filtrado -> indexar por nombre
gene_tab <- data.frame(gene = ig_all, pct_CD4neg_detecting = round(100 * rowMeans(D_neg[ig_all, , drop = FALSE]), 1),
  n_removed_only_by_this_gene = sapply(ig_all, function(g) sum(D_neg[g, ] & colSums(D_neg[setdiff(ig_all, g), , drop = FALSE]) == 0)))
cat("\n=== Genes inmunes en celulas CD4- ===\n"); print(gene_tab, row.names = FALSE)
write.csv(gene_tab, fn("TABLE_CD4neg_immune_gene_detection.csv"), row.names = FALSE)
sens <- bind_rows(lapply(c(1, 2, 3), function(k) bind_rows(lapply(c("con MHC-II", "sin CD74/HLA-DRA/HLA-DPB1"), function(v) {
  gg <- if (v == "con MHC-II") ig_all else setdiff(ig_all, MHC2)
  n <- colSums(D_neg[gg, , drop = FALSE]); data.frame(min_genes = k, lista = v, n_CD4neg = sum(neg), removed = sum(n >= k), pct_removed = round(100 * mean(n >= k), 1)) }))))
cat("\n=== Sensibilidad: celulas CD4- eliminadas segun umbral y lista ===\n"); print(sens, row.names = FALSE)
write.csv(sens, fn("TABLE_CD4neg_filter_sensitivity.csv"), row.names = FALSE)

pos <- df$CD4grp == "CD4+"
sens_pos <- data.frame(min_epi_genes = c(1, 2, 3, 5, 8), n_CD4pos = sum(pos))
sens_pos$removed <- sapply(sens_pos$min_epi_genes, function(k) sum(df$n_epi[pos] >= k)); sens_pos$pct_removed <- round(100 * sens_pos$removed / sum(pos), 1)
cat("\n=== Sensibilidad CD4+: celulas eliminadas segun n de genes epiteliales (de 10) ===\n"); print(sens_pos, row.names = FALSE)
write.csv(sens_pos, fn("TABLE_CD4pos_filter_sensitivity.csv"), row.names = FALSE)

# ---- 3) batch: tabla y barplots -------------------------------------------------------
bt <- df %>% count(CD4grp, fate, batch, niche, status) ; write.csv(bt, fn("TABLE_CD4_filter_by_batch.csv"), row.names = FALSE)
cat("\n=== Celulas por batch (CD4grp x fate) ===\n"); print(as.data.frame(df %>% count(CD4grp, fate, batch) %>% pivot_wider(names_from = batch, values_from = n, values_fill = 0)), row.names = FALSE)
fate_cols <- c(kept = "#377EB8", removed = "grey65")
bp <- function(pos, ylab, facet) {
  g <- ggplot(df, aes(batch, fill = factor(fate, c("removed", "kept")))) + geom_bar(position = pos, width = 0.75) +
    scale_fill_manual(values = fate_cols, name = NULL) + theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank()) + labs(x = "batch", y = ylab)
  g + facet
}
for (pos in c("stack", "fill")) {
  yl <- if (pos == "stack") "Numero de celulas" else "% de celulas"
  p1 <- bp(pos, yl, facet_wrap(~ CD4grp)); p2 <- bp(pos, yl, facet_grid(CD4grp ~ niche_status))
  if (pos == "fill") { p1 <- p1 + scale_y_continuous(labels = scales::percent); p2 <- p2 + scale_y_continuous(labels = scales::percent) }
  ggsave(file.path(FIGDIR, paste0("BARPLOT_filter_by_batch_", pos, ".pdf")), p1, width = 8, height = 4.5, device = cairo_pdf)
  ggsave(file.path(FIGDIR, paste0("BARPLOT_filter_by_batch_niche_status_", pos, ".pdf")), p2, width = 13, height = 6, device = cairo_pdf)
}

# ---- 4) DEGs meta vs nonmeta (limma + Wilcoxon + LR + LSVC, como el resto del proyecto) ----
run_de <- function(cells, name) {
  sub <- subset(obj, cells = cells); DefaultAssay(sub) <- "RNA"
  sub$grp <- factor(ifelse(df[colnames(sub), "status"] == "metastasis", "metastasis", "nonmetastasis"), levels = c("nonmetastasis", "metastasis"))
  n1 <- sum(sub$grp == "metastasis"); n2 <- sum(sub$grp == "nonmetastasis")
  message("\n== ", name, ": ", n1, " meta vs ", n2, " nonmeta ==")
  if (n1 < MIN_CELLS_DE || n2 < MIN_CELLS_DE) { message("   menos de ", MIN_CELLS_DE, " celulas en un grupo: se omite"); return(NULL) }
  cnts <- GetAssayData(sub, layer = "counts"); keep <- names(which(Matrix::rowMeans(cnts > 0) >= 0.1))
  if (EXCL_AMBIENT == "yes") {
    amb <- c("XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "ZFY", "USP9Y", "TPSAB1", "TPSB2", "CPA3", "HBB", "HBA1", "HBA2", "JCHAIN", "SFN", "S100A2", "PERP", "EPCAM")
    drop <- keep %in% amb | grepl("^KRT[0-9]", keep) | grepl("^IG[HKL]", keep)
    message("   genes ambientales excluidos del DE: ", sum(drop)); keep <- keep[!drop]
  }
  sub <- NormalizeData(sub, verbose = FALSE); X <- GetAssayData(sub, layer = "data")[keep, , drop = FALSE]
  fit <- eBayes(lmFit(as.matrix(X), model.matrix(~ sub$grp))); tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  lim <- data.frame(gene = rownames(tt), limma_logFC = tt$logFC, limma_pval = tt$P.Value, limma_padj = tt$adj.P.Val)
  wil <- presto::wilcoxauc(sub, group_by = "grp") %>% filter(group == "metastasis", feature %in% keep) %>%
    transmute(gene = feature, wilcox_logFC = logFC, wilcox_pval = pval, wilcox_padj = padj)
  sc <- inner_join(lim, wil, by = "gene") %>% filter(!is.na(limma_padj), !is.na(wilcox_padj))
  cand <- sc %>% filter(limma_padj < 0.1 | wilcox_padj < 0.1) %>% arrange(pmin(limma_padj, wilcox_padj)) %>% head(500) %>% pull(gene)
  sc$LR_selected <- FALSE; sc$LSVC_selected <- FALSE
  if (length(cand) >= 2) {
    Xc <- GetAssayData(sub, layer = "data")[cand, , drop = FALSE]; y <- as.integer(sub$grp == "metastasis")
    lp <- sapply(cand, function(g) { x <- as.numeric(Xc[g, ]); if (sd(x) == 0) return(NA_real_)
      f <- tryCatch(glm(y ~ x, family = binomial()), error = function(e) NULL); if (is.null(f)) NA_real_ else coef(summary(f))["x", "Pr(>|z|)"] })
    sc$LR_selected <- sc$gene %in% names(lp)[!is.na(p.adjust(lp, "BH")) & p.adjust(lp, "BH") < CUTOFFpadj]
    Z <- scale(t(as.matrix(Xc))); Z[is.na(Z)] <- 0
    sv <- tryCatch(LiblineaR::LiblineaR(data = Z, target = y, type = 5, cost = 1, bias = TRUE), error = function(e) NULL)
    if (!is.null(sv)) { w <- sv$W[1, seq_len(ncol(Z))]; names(w) <- colnames(Z); sc$LSVC_selected <- sc$gene %in% names(w)[abs(w) > 1e-8] }
  }
  sc$n_meta <- n1; sc$n_nonmeta <- n2
  write.csv(sc %>% arrange(limma_padj), file.path("DE_results", paste0("TABLE_scores_combined_", name, ".csv")), row.names = FALSE)
  sig <- sc %>% filter(limma_padj < CUTOFFpadj, abs(limma_logFC) > CUTOFFfc)
  data.frame(comparison = name, n_meta = n1, n_nonmeta = n2, genes_tested = nrow(sc), DEG = nrow(sig),
             up_meta = sum(sig$limma_logFC > 0), up_nonmeta = sum(sig$limma_logFC < 0), DEG_limma_and_wilcoxon = sum(sig$wilcox_padj < CUTOFFpadj))
}
res <- list()
for (g in c("CD4+", "CD4-")) for (sc_ in c("Niche", "Nonniche", "Global")) {
  cells <- df$cell[df$CD4grp == g & df$fate == "kept" & (sc_ == "Global" | df$niche == sc_)]
  nm <- paste0("clean", TAG, "_", ifelse(g == "CD4+", "CD4pos", "CD4neg"), "_", sc_, "_meta_vs_nonmeta")
  res[[nm]] <- run_de(cells, nm)
}
deg_sum <- bind_rows(res); write.csv(deg_sum, fn("TABLE_DE_clean_CD4_summary.csv"), row.names = FALSE)
cat("\n=== Resumen de DEGs (limma padj<0.05, |log2FC|>log2(1.1)) ===\n"); print(as.data.frame(deg_sum), row.names = FALSE)
message("\nLISTO: TABLE_CD4_filter_*.csv, TABLE_CD4neg_*.csv, figures_filter_CD4/BARPLOT_*.pdf, DE_results/TABLE_scores_combined_clean_*.csv, TABLE_DE_clean_CD4_summary.csv")
