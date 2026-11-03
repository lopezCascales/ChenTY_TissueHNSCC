# =============================================================================
# 84_numbat_annotated_heatmaps.R
# Heatmaps de Numbat con anotacion por celula (PDF + SVG + PNG).
#   (A) EXPRESION: heatmap de gexp_roll_wide.tsv.gz ordenado por hc.rds, con barras
#       de anotacion (region atlas, malignancy, llamada de Numbat si existe).
#       Funciona aunque Numbat NO haya encontrado clones (solo necesita hc.rds).
#   (B) NATIVO: numbat::plot_phylo_heatmap (CNV por celula + filogenia) con la
#       anotacion "region | malignancy". Solo si hay clone_post/gtree.
# No necesita cargar los objetos Seurat. Lee:
#   TABLE_numbat_cell_barcode_map.csv, TABLE_marker_expression_tumor_atlas_region_knn.csv,
#   TABLE_pEMT_cell_metadata_full.csv (malignancy; opcional)
# Uso (desde la carpeta CellTyping):
#   Sys.setenv(HM_SAMPLES = "X209")      # una muestra; "ALL" = todas las que tengan hc.rds
#   source("84_numbat_annotated_heatmaps.R")
# Salida: figures_numbat/heatmaps/
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(data.table)
})
OUT_ROOT <- "/media/lopez_cascales/DATA2/MAYTE/numbat_output"
FIG_DIR  <- "figures_numbat/heatmaps"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
env_s <- Sys.getenv("HM_SAMPLES", "ALL")
HM_K  <- as.integer(Sys.getenv("HM_K", "3"))   # grupos de filas (Numbat usa init_k = 3)
SCORES <- list(); ORDER_TABLES <- list()

strip_prefix <- function(x) sub("^Tumor_", "", x)

# ---- anotacion por celula ---------------------------------------------------
cell_map <- read.csv("TABLE_numbat_cell_barcode_map.csv", stringsAsFactors = FALSE)
a <- read.csv("TABLE_marker_expression_tumor_atlas_region_knn.csv", row.names = 1, stringsAsFactors = FALSE)
atlas_df <- data.frame(cell = strip_prefix(rownames(a)), atlas_region = a$atlas_region, stringsAsFactors = FALSE)
f77 <- "TABLE_pEMT_cell_metadata_full.csv"
if (file.exists(f77)) {
  mal_df <- read.csv(f77, stringsAsFactors = FALSE) %>%
    mutate(cell = strip_prefix(cell)) %>% select(cell, malignancy) %>% distinct(cell, .keep_all = TRUE)
} else {
  message("Aviso: no esta ", f77, " -> malignancy = NA"); mal_df <- data.frame(cell = character(), malignancy = character())
}
annot_all <- cell_map %>%
  left_join(atlas_df, by = "cell") %>% left_join(mal_df, by = "cell") %>%
  mutate(Region     = ifelse(compartment == "Immune", "Immune (control)", atlas_region),
         Malignancy = ifelse(compartment == "Immune", "Control", malignancy),
         Region     = ifelse(is.na(Region), "NA", Region),
         Malignancy = ifelse(is.na(Malignancy), "NA", Malignancy),
         Label      = paste(Region, Malignancy, sep = " | "))

# pocillos "inmunes" con marcadores epiteliales: se separan del control (ver TABLE_immune_well_marker_flags.csv)
annot_all$epi_like <- FALSE
f_flag <- "TABLE_immune_well_marker_flags.csv"
if (file.exists(f_flag)) {
  fl <- read.csv(f_flag, stringsAsFactors = FALSE)
  annot_all$epi_like <- annot_all$compartment == "Immune" & annot_all$cell %in% fl$cell[fl$epi_like %in% TRUE]
  message("[control] pocillos inmunes con marcadores epiteliales: ", sum(annot_all$epi_like), "/", sum(annot_all$compartment == "Immune"))
  annot_all <- annot_all %>% mutate(
    Region     = ifelse(epi_like, "Immune well, epithelial-like", Region),
    Malignancy = ifelse(epi_like, "Control (epithelial-like)", Malignancy),
    Label      = paste(Region, Malignancy, sep = " | "))
} else message("[control] no hay ", f_flag, " -> el control inmune NO esta depurado")

# paleta fija entre muestras
lev_region <- sort(unique(annot_all$Region))
pal_region <- setNames(grDevices::hcl.colors(length(lev_region), "Dark 3"), lev_region)
pal_region["Immune (control)"] <- "#7F8C8D"; pal_region["NA"] <- "#D5D8DC"
if ("Immune well, epithelial-like" %in% names(pal_region)) pal_region["Immune well, epithelial-like"] <- "#E67E22"
pal_mal <- c(Malignant = "#C0392B", Normal = "#2E86C1", Control = "#7F8C8D", "NA" = "#D5D8DC")
extra <- setdiff(unique(annot_all$Malignancy), names(pal_mal))
if (length(extra)) pal_mal <- c(pal_mal, setNames(grDevices::hcl.colors(length(extra), "Set 2"), extra))
pal_call <- c(tumor = "#C0392B", normal = "#2E86C1",
              "tumor (iter.1)" = "#E6B0AA", "normal (iter.1)" = "#AED6F1",
              "sin CNV detectado" = "#D5D8DC", "sin llamada" = "#D5D8DC")
lev_label <- sort(unique(annot_all$Label))
pal_label <- setNames(grDevices::hcl.colors(length(lev_label), "Dark 3"), lev_label)

latest_clone_idx <- function(d) {
  f <- list.files(d, pattern = "^clone_post_[0-9]+\\.tsv$")
  if (!length(f)) return(NA_integer_)
  max(as.integer(sub("^clone_post_([0-9]+)\\.tsv$", "\\1", f)))
}

save_all <- function(base, draw_fun, w = 11, h = 7) {
  pdf(paste0(base, ".pdf"), width = w, height = h); draw_fun(); dev.off()
  svg(paste0(base, ".svg"), width = w, height = h);  draw_fun(); dev.off()
  png(paste0(base, ".png"), width = w, height = h, units = "in", res = 300); draw_fun(); dev.off()
}

# ---- (A) heatmap de expresion con anotacion ------------------------------
plot_exp_heatmap <- function(s) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE) || !requireNamespace("circlize", quietly = TRUE)) {
    message("[", s, "] falta ComplexHeatmap/circlize: BiocManager::install('ComplexHeatmap'); install.packages('circlize')")
    return(invisible(NULL))
  }
  d <- file.path(OUT_ROOT, s)
  f_hc <- file.path(d, "hc.rds"); f_g <- file.path(d, "gexp_roll_wide.tsv.gz")
  if (!file.exists(f_hc) || !file.exists(f_g)) { message("[", s, "] sin hc.rds / gexp_roll_wide -- se omite"); return(invisible(NULL)) }
  hc <- readRDS(f_hc)
  g  <- data.table::fread(f_g, data.table = FALSE)
  if (!is.numeric(g[[1]])) { rn <- g[[1]]; g <- g[, -1, drop = FALSE]; rownames(g) <- rn }
  M <- as.matrix(g)
  cells <- hc$labels
  if (is.null(rownames(M)) || mean(rownames(M) %in% cells) < 0.5) {
    if (!is.null(colnames(M)) && mean(colnames(M) %in% cells) > 0.5) M <- t(M)
  }
  if (mean(rownames(M) %in% cells) < 0.5) { message("[", s, "] no coinciden los nombres de celula con hc.rds -- se omite"); return(invisible(NULL)) }
  # mismo orden que hc para poder dibujar el dendrograma (igual que el PNG de Numbat)
  use_dend <- all(cells %in% rownames(M))
  if (use_dend) {
    M <- M[cells, , drop = FALSE]
  } else {
    message("[", s, "] aviso: faltan celdas de hc en la matriz -> sin dendrograma")
    ord <- cells[hc$order]; ord <- ord[ord %in% rownames(M)]
    M <- M[ord, , drop = FALSE]
  }

  # cromosoma de cada gen
  gtf <- tryCatch(get("gtf_hg38", envir = asNamespace("numbat")), error = function(e) NULL)
  chr_f <- NULL
  if (!is.null(gtf)) {
    chr <- sub("^chr", "", as.character(gtf$CHROM[match(colnames(M), gtf$gene)]))
    keep <- !is.na(chr) & chr %in% c(1:22, "X")
    M <- M[, keep, drop = FALSE]; chr <- chr[keep]
    chr_f <- factor(chr, levels = c(1:22, "X"))
    chr_f <- droplevels(chr_f)
  } else message("[", s, "] aviso: no se encontro gtf_hg38 en numbat -> sin separacion por cromosoma")

  an <- annot_all %>% filter(sample == s)
  idx <- match(rownames(M), an$barcode)
  df  <- data.frame(Region = an$Region[idx], Malignancy = an$Malignancy[idx], stringsAsFactors = FALSE)
  df$Region[is.na(df$Region)] <- "NA"; df$Malignancy[is.na(df$Malignancy)] <- "NA"
  cols <- list(Region = pal_region, Malignancy = pal_mal)
  # Columna Numbat SIEMPRE presente. Origen de la llamada:
  #   clone_post_*.tsv  -> llamada final (tumor / normal)
  #   joint_post_*.tsv  -> solo iteracion 1 (aprox.: tumor si max p_cnv por segmento > 0.5)
  #   ninguno           -> "sin CNV detectado" (Numbat no encontro CNVs en los pseudobulks)
  i <- latest_clone_idx(d)
  pc_num <- rep(NA_real_, nrow(M)); names(pc_num) <- rownames(M)
  numbat_call <- rep("sin CNV detectado", nrow(M)); numbat_src <- "ninguno"
  if (!is.na(i)) {
    cp <- data.table::fread(file.path(d, paste0("clone_post_", i, ".tsv")), data.table = FALSE)
    call <- cp$compartment_opt[match(rownames(M), cp$cell)]
    numbat_call <- ifelse(is.na(call), "sin llamada", call)
    pc_num[] <- cp$p_cnv[match(rownames(M), cp$cell)]
    numbat_src <- "clone_post"
  } else {
    jf <- list.files(d, pattern = "^joint_post_[0-9]+\\.tsv$", full.names = TRUE)
    if (length(jf)) {
      jp <- data.table::fread(jf[which.max(as.integer(sub("^.*joint_post_([0-9]+)\\.tsv$", "\\1", jf)))], data.table = FALSE)
      if (all(c("cell", "p_cnv") %in% colnames(jp))) {
        mx <- tapply(jp$p_cnv, jp$cell, max, na.rm = TRUE)
        pc_num[] <- as.numeric(mx[rownames(M)])
        numbat_call <- ifelse(is.na(pc_num), "sin llamada", ifelse(pc_num > 0.5, "tumor (iter.1)", "normal (iter.1)"))
        numbat_src <- "joint_post"
      } else message("[", s, "] joint_post sin columnas cell/p_cnv: ", paste(colnames(jp), collapse = ", "))
    }
  }
  message("[", s, "] columna Numbat desde: ", numbat_src)
  df$Numbat <- numbat_call
  cols$Numbat <- pal_call[unique(numbat_call)]
  ra <- ComplexHeatmap::rowAnnotation(df = df, col = cols, annotation_name_gp = grid::gpar(fontsize = 8),
                                      annotation_width = grid::unit(c(4, 4, 4)[seq_len(ncol(df))], "mm"))
  # puntuacion de CNV por celula (raiz de la media de cuadrados de la expresion relativa a la referencia)
  SCORES[[s]] <<- data.frame(sample = s, barcode = rownames(M),
                             cnv_score = sqrt(rowMeans(M^2, na.rm = TRUE)), stringsAsFactors = FALSE)
  col_fun <- circlize::colorRamp2(c(-0.8, 0, 0.8), c("blue", "white", "red"))  # misma escala que Numbat
  ht <- ComplexHeatmap::Heatmap(M, name = "Expression\nmagnitude", col = col_fun,
          cluster_rows = if (use_dend) hc else FALSE,
          row_split = if (use_dend) HM_K else NULL,
          show_row_dend = use_dend, row_dend_width = grid::unit(15, "mm"),
          cluster_columns = FALSE,
          show_row_names = FALSE, show_column_names = FALSE,
          column_split = chr_f, column_gap = grid::unit(0.4, "mm"),
          column_title_gp = grid::gpar(fontsize = 7), column_title_rot = 0,
          row_title = paste0(s, " (n = ", nrow(M), " celulas)"), row_title_gp = grid::gpar(fontsize = 9),
          left_annotation = ra, use_raster = TRUE, raster_quality = 3, border = TRUE)
  # ---- tabla con el orden del heatmap (de arriba a abajo) + anotacion ----
  pdf(NULL); ht_d <- ComplexHeatmap::draw(ht); ro <- ComplexHeatmap::row_order(ht_d); dev.off()
  if (!is.list(ro)) ro <- list(ro)                       # sin row_split: una sola lista
  ord_idx  <- unlist(ro, use.names = FALSE)
  slice_id <- rep(seq_along(ro), times = vapply(ro, length, integer(1)))
  bc  <- rownames(M)[ord_idx]
  pc  <- unname(pc_num[ord_idx])
  tab <- data.frame(sample = s, heatmap_row = seq_along(bc),          # 1 = fila superior
                    heatmap_slice = slice_id,                         # 1 = grupo superior
                    barcode = bc,
                    cell = an$cell[match(bc, an$barcode)],
                    compartment = an$compartment[match(bc, an$barcode)],
                    Region = df$Region[ord_idx], Malignancy = df$Malignancy[ord_idx],
                    numbat_call = if ("Numbat" %in% colnames(df)) df$Numbat[ord_idx] else NA_character_,
                    p_cnv = pc,
                    cnv_score = SCORES[[s]]$cnv_score[match(bc, SCORES[[s]]$barcode)],
                    stringsAsFactors = FALSE)
  ORDER_TABLES[[s]] <<- tab
  write.csv(tab, file.path(FIG_DIR, paste0("TABLE_numbat_heatmap_order_", s, ".csv")), row.names = FALSE)
  message("[", s, "] composicion por grupo del heatmap (1 = arriba):")
  print(as.data.frame(table(slice = tab$heatmap_slice, tab$Region, tab$Malignancy)) %>%
          filter(Freq > 0) %>% rename(Region = Var2, Malignancy = Var3), row.names = FALSE)
  drawer <- function() ComplexHeatmap::draw(ht, merge_legend = TRUE, heatmap_legend_side = "right", annotation_legend_side = "right")
  save_all(file.path(FIG_DIR, paste0("HEATMAP_expresion_anotado_", s)), drawer)
  message("[", s, "] heatmap de expresion guardado en ", FIG_DIR)
  invisible(TRUE)
}

# ---- (B) heatmap nativo de Numbat (CNV + filogenia) con anotacion --------
plot_native <- function(s) {
  d <- file.path(OUT_ROOT, s)
  i <- latest_clone_idx(d)
  if (is.na(i)) { message("[", s, "] sin clone_post -> no hay heatmap nativo (Numbat no llamo clones)"); return(invisible(NULL)) }
  suppressPackageStartupMessages(library(numbat))
  an <- annot_all %>% filter(sample == s)
  annot_vec <- setNames(an$Label, an$barcode)
  pal <- pal_label[sort(unique(annot_vec))]
  ok <- tryCatch({
    nb <- numbat::Numbat$new(out_dir = d, i = i)
    p  <- nb$plot_phylo_heatmap(annot = annot_vec, pal_annot = pal, clone_bar = TRUE)
    ggplot2::ggsave(file.path(FIG_DIR, paste0("HEATMAP_numbat_nativo_", s, ".pdf")), p, width = 13, height = 8)
    ggplot2::ggsave(file.path(FIG_DIR, paste0("HEATMAP_numbat_nativo_", s, ".svg")), p, width = 13, height = 8)
    ggplot2::ggsave(file.path(FIG_DIR, paste0("HEATMAP_numbat_nativo_", s, ".png")), p, width = 13, height = 8, dpi = 300)
    TRUE
  }, error = function(e) { message("[", s, "] heatmap nativo fallo: ", conditionMessage(e)); FALSE })
  if (ok) message("[", s, "] heatmap nativo guardado")
  invisible(ok)
}

# ---- ejecutar ------------------------------------------------------------
samples <- if (env_s == "ALL") {
  b <- basename(list.dirs(OUT_ROOT, recursive = FALSE)); b[grepl("^X[0-9]+$", b)]
} else strsplit(env_s, ",")[[1]]
for (s in sort(samples)) {
  tryCatch(plot_exp_heatmap(s), error = function(e) message("[", s, "] expresion fallo: ", conditionMessage(e)))
  tryCatch(plot_native(s),      error = function(e) message("[", s, "] nativo fallo: ", conditionMessage(e)))
}
if (length(ORDER_TABLES) > 0) {
  ord_all <- bind_rows(ORDER_TABLES)
  write.csv(ord_all, "TABLE_numbat_heatmap_order_all.csv", row.names = FALSE)
  comp <- ord_all %>% count(sample, heatmap_slice, Region, Malignancy, name = "n_cells") %>%
    group_by(sample, heatmap_slice) %>% mutate(pct_of_slice = round(100 * n_cells / sum(n_cells), 1)) %>% ungroup()
  write.csv(comp, "TABLE_numbat_heatmap_slice_composition.csv", row.names = FALSE)
  message("Tablas: TABLE_numbat_heatmap_order_all.csv, TABLE_numbat_heatmap_slice_composition.csv")
}

# ---- (C) comparacion entre muestras: puntuacion de CNV por region x malignancy ----
# Basada en expresion (referencia inmune interna de Numbat). Funciona en TODAS las muestras,
# tenga o no clones. NO es independiente de inferCNV en el tipo de senal (ambas son expresion).
if (length(SCORES) > 0) {
  suppressPackageStartupMessages(library(ggplot2))
  sc <- bind_rows(SCORES) %>% left_join(annot_all %>% select(sample, barcode, cell, Region, Malignancy, Label, compartment, epi_like),
                                         by = c("sample", "barcode"))
  # --- ajuste por profundidad ---------------------------------------------------
  # La puntuacion bruta depende mucho de nCount_RNA (rho ~0.85 en todos los grupos). Se ajusta con
  # una regresion cnv_score ~ log10(nCount) ajustada SOLO en el control inmune (sin epithelial-like)
  # de cada muestra, y se trabaja con el residuo. Necesita TABLE_cell_depth.csv (se crea sola si
  # los objetos `tumor` e `immune` estan cargados).
  f_depth <- "TABLE_cell_depth.csv"
  if (!file.exists(f_depth) && exists("tumor") && exists("immune")) {
    write.csv(rbind(data.frame(cell = rownames(tumor@meta.data),  nCount_RNA = tumor@meta.data$nCount_RNA),
                    data.frame(cell = rownames(immune@meta.data), nCount_RNA = immune@meta.data$nCount_RNA)),
              f_depth, row.names = FALSE)
  }
  score_lab <- "Puntuacion CNV (expresion, bruta)"
  sc$cnv_score_raw <- sc$cnv_score
  if (file.exists(f_depth)) {
    dd <- read.csv(f_depth, stringsAsFactors = FALSE)
    sc <- sc %>% left_join(dd, by = "cell")
    sc$cnv_score <- NA_real_
    for (s_ in unique(sc$sample)) {
      i_s <- sc$sample == s_ & !is.na(sc$nCount_RNA)
      i_c <- i_s & sc$compartment == "Immune" & !sc$epi_like
      if (sum(i_c) >= 20) {
        fit <- lm(cnv_score_raw ~ log10(nCount_RNA), data = sc[i_c, ])
        sc$cnv_score[i_s] <- sc$cnv_score_raw[i_s] - predict(fit, newdata = sc[i_s, ])
      }
    }
    sc <- sc[!is.na(sc$cnv_score), ]
    score_lab <- "Puntuacion CNV (residuo tras ajustar por profundidad)"
    message("[score] puntuacion ajustada por log10(nCount) en el control inmune de cada muestra (", nrow(sc), " celulas)")
  } else message("[score] AVISO: no hay ", f_depth, " -> puntuacion BRUTA, sesgada por profundidad (rho ~0.85 con nCount). ",
                 "Carga `tumor` e `immune` en R o crea ese fichero.")
  # umbral por muestra: percentil 95 del control inmune de esa misma muestra
  thr <- sc %>% filter(compartment == "Immune", !epi_like) %>% group_by(sample) %>%
    summarise(immune_p95 = quantile(cnv_score, 0.95, na.rm = TRUE), n_immune = n(), .groups = "drop")
  sc <- sc %>% left_join(thr, by = "sample") %>% mutate(above_immune_p95 = cnv_score > immune_p95)
  write.csv(sc, "TABLE_numbat_expression_cnv_score_per_cell.csv", row.names = FALSE)

  summ <- sc %>% filter(!is.na(immune_p95)) %>% group_by(sample, Region, Malignancy) %>%
    summarise(n_cells = n(), median_score = median(cnv_score), pct_above_immune_p95 = 100 * mean(above_immune_p95),
              .groups = "drop")
  # Wilcoxon de cada grupo no inmune frente al control inmune de la misma muestra
  pv <- sc %>% filter(compartment != "Immune" | epi_like) %>% group_by(sample, Region, Malignancy) %>%
    group_modify(function(d, k) {
      ctl <- sc$cnv_score[sc$sample == k$sample & sc$compartment == "Immune" & !sc$epi_like]
      p <- if (nrow(d) >= 5 && length(ctl) >= 5) suppressWarnings(wilcox.test(d$cnv_score, ctl)$p.value) else NA_real_
      data.frame(p_wilcox_vs_immune = p)
    }) %>% ungroup()
  summ <- summ %>% left_join(pv, by = c("sample", "Region", "Malignancy"))
  summ$padj <- p.adjust(summ$p_wilcox_vs_immune, method = "BH")
  write.csv(summ, "TABLE_numbat_expression_cnv_score_summary.csv", row.names = FALSE)
  message("\n=== % celulas por encima del P95 del control inmune (misma muestra) ===")
  print(as.data.frame(summ %>% filter(Malignancy == "Malignant") %>% arrange(Region, sample)), row.names = FALSE)

  p_box <- ggplot(sc %>% filter(!is.na(Label)), aes(x = Label, y = cnv_score, fill = Malignancy)) +
    geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
    geom_hline(data = thr, aes(yintercept = immune_p95), linetype = 2, colour = "grey30", linewidth = 0.3) +
    facet_wrap(~ sample, scales = "free_y") +
    scale_fill_manual(values = pal_mal) + theme_classic(base_size = 8) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 5)) +
    labs(x = NULL, y = score_lab, title = "Puntuacion CNV por celula (linea = P95 del control inmune)")
  ggsave(file.path(FIG_DIR, "BOXPLOT_cnv_score_por_muestra.pdf"), p_box, width = 14, height = 10)
  ggsave(file.path(FIG_DIR, "BOXPLOT_cnv_score_por_muestra.svg"), p_box, width = 14, height = 10)
  ggsave(file.path(FIG_DIR, "BOXPLOT_cnv_score_por_muestra.png"), p_box, width = 14, height = 10, dpi = 300)

  p_heat <- ggplot(summ %>% filter(Malignancy == "Malignant", n_cells >= 3),
                   aes(x = Region, y = sample, fill = pct_above_immune_p95)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = paste0(round(pct_above_immune_p95), "\n(n=", n_cells, ")")), size = 2.3) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 100), name = "% > P95\ninmune") +
    theme_classic(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Region del atlas", y = NULL, title = "Celulas Malignant por encima del P95 del control inmune")
  ggsave(file.path(FIG_DIR, "HEATMAP_pct_Malignant_sobre_P95_inmune.pdf"), p_heat, width = 7, height = 6)
  ggsave(file.path(FIG_DIR, "HEATMAP_pct_Malignant_sobre_P95_inmune.svg"), p_heat, width = 7, height = 6)
  ggsave(file.path(FIG_DIR, "HEATMAP_pct_Malignant_sobre_P95_inmune.png"), p_heat, width = 7, height = 6, dpi = 300)
}
message("\nLISTO -> ", FIG_DIR)
