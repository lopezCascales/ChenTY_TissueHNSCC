# =============================================================================
# VALIDACION ORTOGONAL -- Numbat (CNV haplotipo-aware) -- Malignant x atlas_region
# VERSION SORT-seq (placas de 384 pocillos, barcodes de 8 bases, BAM de STAR/STARsolo)
# =============================================================================
# inferCNV usa solo expresion y una referencia inmune, asi que depende del
# linaje de la referencia y tiene poca potencia. Numbat combina expresion con la
# proporcion alelica de SNPs heterocigotos (BAF): una deleccion/ganancia/LOH real
# desequilibra los alelos en todas las celulas del clon, sea cual sea su linaje.
# Un fibroblasto o linfocito normal tiene BAF ~0.5 en todo el genoma. Responde a:
# ¿las "Malignant" que proyectan en Fibroblasts/T cells/Mono-Macro llevan CNV
# propios del tumor del paciente, o son celulas normales mal clasificadas?
#
# DATOS (confirmado con el script 82 y los nombres de celda)
#   * 17 BAM: ERA-MC-s167.Aligned.sortedByCoord.out.bam ... (uno por muestra)
#   * Barcode de celula en el tag CB (8 bases, sin "-1"), UMI en UB; CB:Z:- = sin barcode
#   * Nombre de celda en Seurat: "X167_PT_Densetum_33_metast" -> el 33 es el
#     pocillo = "cell33" de barcodesSORTseq.csv. Tumor = "Densetum", immune = "Denseimm".
#   * NO se parten los BAM: el pileup trabaja con el BAM entero + lista de barcodes.
#
# DISEÑO
#   * Numbat se corre POR MUESTRA (cada muestra = un tumor). Si dos muestras son del
#     mismo paciente se podran unir despues (tabla de pacientes pendiente).
#   * Entrada por muestra: celulas tumor + immune de esa muestra. Las immune sirven de
#     control interno (tasa de falsos positivos "tumor") y, junto con las immune de
#     todo el dataset, de referencia de expresion (mismo protocolo SORT-seq).
#   * Salida: p_cnv y compartment_opt (tumor/normal) por celula, cruzado con
#     atlas_region + malignancy + run de secuenciacion.
#
# ETAPAS (variable STEPS), cada una se salta si su resultado ya existe:
#   "map"      nombre de celda -> pocillo -> barcode, con comprobaciones
#   "validate" comprueba el mapeo contra el BAM (lecturas por barcode vs nCount_RNA)
#   "pileup"   cellsnp-lite + eagle por muestra (LENTO: horas por muestra)
#   "numbat"   run_numbat por muestra
#   "collect"  tablas y figuras
#
# REQUISITOS (una sola vez)
#   R:     devtools::install_github("kharchenkolab/numbat"); install.packages("data.table")
#          (si hay errores de prefijo "chr": install_github("sbamopoulos/numbat_chrprefix"))
#   Shell: cellsnp-lite, eagle (v2.4.1), samtools en el PATH
#   hg38:  VCF de SNPs 1000G (genome1K.phase3.SNP_AF5e2.chr1toX.hg38.vcf.gz), panel
#          1000G_hg38 y mapa genetico de Eagle (rutas abajo)
#
# LIMITACIONES
#   * ~85-300 celulas por muestra y cobertura 3' de SORT-seq: pocos SNPs por celula.
#     Numbat agrega entre celulas, asi que detecta CNV clonales grandes; subclonales o
#     pequeños no. "Normal" en una muestra con pocos SNPs cubiertos NO es evidencia
#     fuerte: mira TABLE_numbat_snp_coverage_by_sample.csv.

library(Seurat)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(svglite)
library(data.table)

count     <- dplyr::count
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
arrange   <- dplyr::arrange
rename    <- dplyr::rename

setwd(".")   # AJUSTA a tu ruta real (la carpeta CellTyping)

# =============================================================================
# CONFIGURACION EDITABLE
# =============================================================================
# Pasos y muestras: por variable de entorno (para lanzar en segundo plano) o los valores por defecto.
#   NUMBAT_STEPS="pileup"            NUMBAT_SAMPLES="ALL"  (las 15)  o  "X167,X168"
env_steps   <- Sys.getenv("NUMBAT_STEPS", "")
env_samples <- Sys.getenv("NUMBAT_SAMPLES", "")
STEPS <- if (nzchar(env_steps)) strsplit(env_steps, ",")[[1]] else c("numbat", "collect")
SAMPLES_TO_RUN <- if (!nzchar(env_samples)) "X167" else if (env_samples == "ALL") NULL else strsplit(env_samples, ",")[[1]]

BAM_DIR     <- "/media/lopez_cascales/DATA2/MAYTE/tissue_TYC/bamfiles"
BARCODE_CSV <- "barcodesSORTseq.csv"       # columnas: celltype (cell1..cell384), cellbc
bam_path <- function(sample) file.path(BAM_DIR, sprintf("ERA-MC-s%s.Aligned.sortedByCoord.out.bam",
                                                         sub("^X", "", sample)))

# --- Referencias hg38 (AJUSTA rutas) ---
REF_DIR   <- "/media/lopez_cascales/DATA2/MAYTE/ref_numbat"    # disco local, no el share SMB
SNP_VCF   <- file.path(REF_DIR, "genome1K.phase3.SNP_AF5e2.chr1toX.hg38.chr.sorted.vcf.gz")  # con prefijo chr (como el BAM)
PANEL_DIR <- file.path(REF_DIR, "1000G_hg38")                  # chr{N}.genotypes.bcf (+ .csi)
GMAP      <- file.path(REF_DIR, "genetic_map_hg38_withX.txt.gz")
GENOME    <- "hg38"
PILEUP_SCRIPT <- system.file("bin", "pileup_and_phase.R", package = "numbat")
if (!nzchar(PILEUP_SCRIPT)) PILEUP_SCRIPT <- "pileup_and_phase.R"   # AJUSTA si hace falta

CELL_TAG <- "CB"; UMI_TAG <- "UB"
NCORES_PILEUP <- 8
NCORES_NUMBAT <- 4
NUMBAT_T      <- 1e-5          # prob. de transicion HMM (mas bajo = mas sensible)
# Tamaño minimo de clon (defecto de Numbat = 50). Con 90-170 celulas por muestra, 50 descarta
# clones reales; 20 es mas sensible. Se puede cambiar con NUMBAT_MIN_CELLS=<n>.
NUMBAT_MIN_CELLS <- as.numeric(Sys.getenv("NUMBAT_MIN_CELLS", "20"))
# NUMBAT_FORCE=1 rehace Numbat en muestras que ya tienen resultados (los antiguos van a prev_run_*/)
NUMBAT_FORCE <- identical(Sys.getenv("NUMBAT_FORCE", "0"), "1")
# Muestras con poca cobertura alelica (block B, ~50-80 SNPs/celula): bajar min_LLR / subir max_entropy
# (defaults de Numbat: min_LLR=5, max_entropy=0.5). Recalibrar siempre con el control inmune.
NUMBAT_MIN_LLR     <- as.numeric(Sys.getenv("NUMBAT_MIN_LLR", "5"))
NUMBAT_MAX_ENTROPY <- as.numeric(Sys.getenv("NUMBAT_MAX_ENTROPY", "0.5"))
MIN_CELLS_PER_SAMPLE <- 30

# --- Validacion del mapeo (etapa "validate") ---
VALIDATE_SAMPLES <- c("X167", "X212", "X222")   # NULL = todas (mas lento: lee cada BAM entero)
VALIDATE_EVERY   <- 20                          # submuestreo: 1 de cada N lecturas
MIN_RHO          <- 0.30                        # por debajo, el mapeo se considera dudoso

# --- Run de secuenciacion (de los nombres de lectura de cada BAM; PROVISIONAL:
#     se miraron solo 2 lecturas por BAM; verifica con el comando de cut|uniq -c) ---
RUN_MAP <- c(X167 = "VH01503:8",  X168 = "VH01503:8",
             X175 = "LH00250:5",  X176 = "LH00250:5",
             X209 = "LH00250:70", X210 = "LH00250:70", X211 = "LH00250:70",
             X217 = "LH00250:70", X218 = "LH00250:70", X219 = "LH00250:70",
             X212 = "VH01503:23", X213 = "VH01503:23", X214 = "VH01503:23", X215 = "VH01503:23",
             X220 = "LH00250:33", X221 = "LH00250:33", X222 = "LH00250:33")

# --- Columnas de los objetos ---
NICHE_COL_TUMOR     <- "sample"
STATUS_COL_TUMOR    <- "status"
SAMPLE_COL_TUMOR    <- "orig.ident"
SAMPLE_COL_IMMUNE   <- "orig.ident"
CELLTYPE_COL_IMMUNE <- "celltype_new_15types"
# Columna de metadatos con el nombre ORIGINAL de la celda (con el pocillo), si los
# colnames del objeto ya no lo conservan. NULL = usar colnames. Ej.: "cells"
# Formato de nombre: X209_NT_Densetum_148 | X167_PT_Densetum_33_metast | X168_NT_Sparsimm_186_metast
# (grupo 5 = pocillo). Dense/Spars + PT/NT = mitades de la placa; tum/imm = compartimento.
NAME_PAT <- "^(X[0-9]+)_(PT|NT)_(Dense|Spars)(tum|imm)_([0-9]+)(_metast)?$"
NAME_COL_TUMOR  <- NULL
NAME_COL_IMMUNE <- NULL

OUT_ROOT <- "/media/lopez_cascales/DATA2/MAYTE/numbat_output"   # disco local (pileup + Eagle escriben mucho)
dir.create(OUT_ROOT, showWarnings = FALSE)
dir.create("figures_numbat", showWarnings = FALSE)

save_plot_multi <- function(plot_obj, filename_base, width = 7, height = 6, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), plot = plot_obj, width = width, height = height,
         device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), plot = plot_obj, width = width, height = height,
         device = svglite::svglite)
  ggsave(paste0(filename_base, ".tiff"), plot = plot_obj, width = width, height = height,
         dpi = dpi, compression = "lzw")
}
strip_prefix <- function(x) sub("^Tumor_", "", x)

# =============================================================================
# CARGA DE OBJETOS
# =============================================================================
tumor  <- readRDS("Tumor_afterCC_6samples_CelltypeBEDB_20260614.rds")
immune <- readRDS("Immune_modulescores_6samples_with15celltypes_20250204.rds")
DefaultAssay(tumor)  <- "RNA"
DefaultAssay(immune) <- "RNA"
tumor@meta.data$niche_group <- paste0(as.character(tumor@meta.data[[NICHE_COL_TUMOR]]), " - ",
                                      as.character(tumor@meta.data[[STATUS_COL_TUMOR]]))

# =============================================================================
# ETAPA map -- nombre de celda -> pocillo -> barcode
# =============================================================================
map_file <- "TABLE_numbat_cell_barcode_map.csv"

build_cell_map <- function() {
  bc <- read.csv(BARCODE_CSV, stringsAsFactors = FALSE)
  stopifnot(all(c("celltype", "cellbc") %in% colnames(bc)))
  bc$cellbc <- toupper(trimws(bc$cellbc))
  well_to_bc <- setNames(bc$cellbc, bc$celltype)          # "cell33" -> barcode

  mk <- function(obj, compartment, sample_col, name_col = NULL) {
    nm <- colnames(obj)
    if (!is.null(name_col)) {
      stopifnot(name_col %in% colnames(obj@meta.data))
      nm <- as.character(obj@meta.data[[name_col]])   # nombre original (con el pocillo)
    }
    well <- ifelse(grepl(NAME_PAT, nm), sub(NAME_PAT, "\\5", nm), NA_character_)
    data.frame(cell = colnames(obj), orig_name = nm,
               sample = as.character(obj@meta.data[[sample_col]]),
               compartment = compartment,
               well = suppressWarnings(as.integer(well)),
               stringsAsFactors = FALSE)
  }
  cm <- bind_rows(mk(tumor, "Tumor", SAMPLE_COL_TUMOR, NAME_COL_TUMOR),
                  mk(immune, "Immune", SAMPLE_COL_IMMUNE, NAME_COL_IMMUNE))
  # (se usa orig_name para el pocillo; cell = nombre real en el objeto Seurat)
  cm$well <- suppressWarnings(as.integer(ifelse(grepl(NAME_PAT, cm$orig_name),
                                                sub(NAME_PAT, "\\5", cm$orig_name), NA)))

  # Muestras sin NINGUN nombre con pocillo (formato antiguo X175/X176: "Dense.tumor_3.1"):
  # se excluyen; sus barcodes no se pueden deducir del nombre.
  ok_by_sample <- cm %>% group_by(sample) %>% summarise(frac = mean(!is.na(well)), n = dplyr::n(), .groups = "drop")
  excl <- ok_by_sample$sample[ok_by_sample$frac == 0]
  if (length(excl) > 0) {
    message("EXCLUIDAS (nombre sin pocillo): ", paste0(excl, " (", ok_by_sample$n[match(excl, ok_by_sample$sample)], " celdas)", collapse = ", "))
    cm <- cm %>% filter(!sample %in% excl)
  }
  frac_ok <- mean(!is.na(cm$well))
  message("Nombres de celda con pocillo reconocido (muestras incluidas): ", round(100 * frac_ok, 2), "%")
  if (frac_ok < 0.99) {
    # Diagnostico: formato de nombre por muestra y compartimento (digitos -> #)
    diag <- cm %>% mutate(formato = gsub("[0-9]+", "#", orig_name), reconocido = !is.na(well)) %>%
      count(sample, compartment, formato, reconocido) %>% arrange(sample, compartment, desc(n))
    print(as.data.frame(diag), row.names = FALSE)
    write.csv(diag, "TABLE_numbat_cellname_formats.csv", row.names = FALSE)
    stop("El patron de nombre (..._<pocillo>_<estado>) no encaja con >1% de las celdas (ver tabla arriba). ",
         "Busca una columna de metadatos con el nombre original y ponla en NAME_COL_TUMOR / NAME_COL_IMMUNE.")
  }
  cm$barcode <- unname(well_to_bc[paste0("cell", cm$well)])
  if (any(is.na(cm$barcode))) {
    stop("Pocillos sin barcode en el CSV: ", paste(head(unique(cm$well[is.na(cm$barcode)]), 10), collapse = ", "))
  }
  # El prefijo del nombre debe coincidir con la muestra
  pref <- sub("^(X[0-9]+)_.*$", "\\1", cm$cell)
  if (mean(pref == cm$sample, na.rm = TRUE) < 0.99) {
    message("AVISO -- el prefijo X### del nombre de celda no coincide con orig.ident en ",
            round(100 * mean(pref != cm$sample, na.rm = TRUE), 2), "% de las celdas")
  }
  # Un barcode no puede estar en dos celdas de la misma muestra (tumor e immune comparten placa/BAM)
  dup <- cm %>% group_by(sample, barcode) %>% filter(dplyr::n() > 1) %>% ungroup()
  if (nrow(dup) > 0) {
    print(dup %>% count(sample, compartment) )
    stop("Hay ", nrow(dup), " celdas que comparten barcode dentro de una misma muestra.\n",
         "Eso pasa si Densetum y Denseimm son placas DISTINTAS volcadas en el mismo BAM ",
         "(los barcodes colisionan y no se pueden separar). Avisame antes de seguir.")
  }
  cm
}

if (file.exists(map_file)) {
  cell_map <- read.csv(map_file, stringsAsFactors = FALSE)
  message("Mapa celda -> barcode reutilizado: ", map_file, " (", nrow(cell_map), " celdas)")
} else {
  cell_map <- build_cell_map()
  write.csv(cell_map, map_file, row.names = FALSE)
  message("Mapa celda -> barcode escrito: ", map_file)
}
print(cell_map %>% count(sample, compartment) %>% tidyr::pivot_wider(names_from = compartment, values_from = n))

samples_all <- sort(unique(cell_map$sample))
samples_run <- if (is.null(SAMPLES_TO_RUN)) samples_all else intersect(SAMPLES_TO_RUN, samples_all)
no_bam <- samples_run[!file.exists(vapply(samples_run, bam_path, ""))]
if (length(no_bam) > 0) stop("No existe el BAM de: ", paste(no_bam, collapse = ", "))
message("Muestras: ", paste(samples_run, collapse = ", "))

allele_file <- function(s) file.path(OUT_ROOT, s, paste0(s, "_allele_counts.tsv.gz"))
latest_file <- function(dir, prefix) {
  f <- list.files(dir, pattern = paste0("^", prefix, "_[0-9]+\\.tsv(\\.gz)?$"), full.names = TRUE)
  if (length(f) == 0) return(NA_character_)
  it <- as.integer(sub(paste0("^", prefix, "_([0-9]+)\\.tsv.*$"), "\\1", basename(f)))
  f[which.max(it)]
}

# -----------------------------------------------------------------------------
# Registro de tiempos (timing_log.csv en OUT_ROOT) y grafica de tiempos
# -----------------------------------------------------------------------------
TIMING_FILE <- file.path(OUT_ROOT, "timing_log.csv")
fmt_t <- function(x) format(x, "%Y-%m-%d %H:%M:%S")
log_time <- function(sample, step, t0, t1, status = "ok", source = "measured") {
  row <- data.frame(sample = sample, step = step, start = fmt_t(t0), end = fmt_t(t1),
                    minutes = round(as.numeric(difftime(t1, t0, units = "mins")), 2),
                    status = status, source = source, stringsAsFactors = FALSE)
  ex <- file.exists(TIMING_FILE)
  write.table(row, TIMING_FILE, sep = ",", row.names = FALSE, col.names = !ex, append = ex)
}

# Candado por muestra y paso: evita que dos procesos (p. ej. uno en segundo plano y otro en
# la consola) trabajen a la vez sobre la misma muestra. Un candado de mas de LOCK_MAX_H horas
# se considera huerfano (proceso caido) y se ignora.
LOCK_MAX_H <- 12
lock_file <- function(s, step) file.path(OUT_ROOT, s, paste0(step, ".running"))
acquire_lock <- function(s, step) {
  lf <- lock_file(s, step)
  if (file.exists(lf)) {
    age_h <- as.numeric(difftime(Sys.time(), file.mtime(lf), units = "hours"))
    if (age_h < LOCK_MAX_H) {
      message("[", step, "] ", s, ": otro proceso lo esta ejecutando (", basename(lf), ", ",
              round(age_h * 60), " min) -- se salta")
      return(FALSE)
    }
  }
  dir.create(dirname(lf), showWarnings = FALSE, recursive = TRUE)
  writeLines(paste(Sys.getpid(), fmt_t(Sys.time())), lf)
  TRUE
}
release_lock <- function(s, step) unlink(lock_file(s, step))

# Pileups hechos antes de tener el registro: se estima su duracion con las fechas de
# modificacion de run_pileup.sh (inicio) y del fichero de conteos alelicos (fin).
backfill_timing <- function(samples) {
  have <- if (file.exists(TIMING_FILE)) read.csv(TIMING_FILE, stringsAsFactors = FALSE) else NULL
  for (s in samples) {
    if (!is.null(have) && any(have$sample == s & have$step == "pileup")) next
    rp <- file.path(OUT_ROOT, s, "run_pileup.sh")
    if (!file.exists(allele_file(s)) || !file.exists(rp)) next
    t0 <- file.mtime(rp); t1 <- file.mtime(allele_file(s))
    if (t1 > t0) log_time(s, "pileup", t0, t1, status = "ok", source = "estimated")
  }
}

make_timing_plots <- function() {
  backfill_timing(samples_all)
  if (!file.exists(TIMING_FILE)) { message("[timing] aun no hay registro de tiempos"); return(invisible(NULL)) }
  tm <- read.csv(TIMING_FILE, stringsAsFactors = FALSE) %>%
    mutate(start = as.POSIXct(start), end = as.POSIXct(end),
           step = factor(step, levels = c("pileup", "numbat")))
  tm <- tm %>% group_by(sample, step) %>% slice_tail(n = 1) %>% ungroup()   # ultima ejecucion
  write.csv(tm, "TABLE_numbat_runtime_by_sample.csv", row.names = FALSE)
  ok <- tm %>% filter(status == "ok")
  if (nrow(ok) == 0) { message("[timing] no hay ejecuciones correctas todavia"); return(invisible(NULL)) }
  message("\n=== Tiempos (minutos) ===")
  print(as.data.frame(ok %>% select(sample, step, minutes, status, source)))
  message("Total acumulado: ", round(sum(ok$minutes), 1), " min (", round(sum(ok$minutes) / 60, 2), " h)")

  ord <- ok %>% group_by(sample) %>% summarise(t = sum(minutes), .groups = "drop") %>% arrange(t)
  ok$sample <- factor(ok$sample, levels = ord$sample)
  p_bar <- ggplot(ok, aes(x = sample, y = minutes, fill = step, alpha = source)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = round(minutes, 1)), position = position_stack(vjust = 0.5), size = 3, alpha = 1) +
    scale_alpha_manual(values = c(measured = 1, estimated = 0.55), name = "Tiempo") +
    coord_flip() +
    labs(title = "Tiempo de ejecucion por muestra y paso", x = NULL, y = "minutos", fill = "Paso") +
    theme_bw(base_size = 11)
  save_plot_multi(p_bar, "figures_numbat/BARPLOT_numbat_runtime_by_sample", width = 7.5, height = max(3.5, 0.45 * nlevels(ok$sample) + 1.5))

  p_tl <- ggplot(ok, aes(y = sample, colour = step)) +
    geom_segment(aes(x = start, xend = end, yend = sample), linewidth = 4, lineend = "butt") +
    labs(title = "Linea temporal de ejecucion", x = "hora", y = NULL, colour = "Paso") +
    theme_bw(base_size = 11)
  save_plot_multi(p_tl, "figures_numbat/TIMELINE_numbat_runs", width = 8, height = max(3.5, 0.45 * nlevels(ok$sample) + 1.5))
  invisible(tm)
}

# =============================================================================
# ETAPA validate -- ¿el mapeo celda -> barcode es correcto?
# =============================================================================
# Para una muestra, se cuentan lecturas por CB en el BAM (submuestreo 1/N, solo
# alineamientos primarios) y se compara con nCount_RNA de las celulas del objeto.
# Si el mapeo pocillo -> barcode es correcto, deben correlacionar (rho alto).
if ("validate" %in% STEPS) {
  if (!nzchar(Sys.which("samtools"))) stop("samtools no esta en el PATH")
  vs <- if (is.null(VALIDATE_SAMPLES)) samples_run else intersect(VALIDATE_SAMPLES, samples_run)
  ncount <- c(setNames(tumor@meta.data$nCount_RNA, colnames(tumor)),
              setNames(immune@meta.data$nCount_RNA, colnames(immune)))
  awk_prog <- sprintf('NR%%%d==0 {for(i=12;i<=NF;i++) if(substr($i,1,3)=="CB:"){print substr($i,6); break}}',
                      VALIDATE_EVERY)
  val_list <- list()
  for (s in vs) {
    message("\n[validate] ", s, " (lee el BAM completo, tarda unos minutos)")
    cmd <- paste("samtools view -@ 4 -F 0x904", shQuote(bam_path(s)), "| awk", shQuote(awk_prog),
                 "| sort | uniq -c")
    out <- system(cmd, intern = TRUE)
    out <- trimws(out)
    bam_df <- data.frame(n_reads_sub = as.integer(sub("^([0-9]+) .*$", "\\1", out)),
                         barcode = sub("^[0-9]+ ", "", out), stringsAsFactors = FALSE)
    cm_s <- cell_map %>% filter(sample == s)
    cm_s$nCount_RNA <- unname(ncount[cm_s$cell])
    j <- cm_s %>% left_join(bam_df, by = "barcode")
    j$n_reads_sub[is.na(j$n_reads_sub)] <- 0
    rho <- suppressWarnings(cor(log1p(j$n_reads_sub), log1p(j$nCount_RNA), method = "spearman"))
    top <- bam_df %>% filter(barcode != "-") %>% arrange(desc(n_reads_sub)) %>% head(50)
    top_in_obj <- mean(top$barcode %in% cm_s$barcode)
    val_list[[s]] <- data.frame(sample = s, n_cells_obj = nrow(cm_s),
                                pct_obj_cells_with_reads = 100 * mean(j$n_reads_sub > 0),
                                spearman_reads_vs_nCount = rho,
                                pct_top50_barcodes_in_object = 100 * top_in_obj,
                                pct_reads_without_barcode = 100 * sum(bam_df$n_reads_sub[bam_df$barcode == "-"]) /
                                  sum(bam_df$n_reads_sub))
    print(val_list[[s]])
  }
  val <- bind_rows(val_list)
  write.csv(val, "TABLE_numbat_mapping_validation.csv", row.names = FALSE)
  message("\n=== Validacion del mapeo celda -> barcode ===")
  print(as.data.frame(val))
  if (any(val$spearman_reads_vs_nCount < MIN_RHO, na.rm = TRUE)) {
    stop("Correlacion lecturas~nCount_RNA < ", MIN_RHO, " en alguna muestra: el mapeo pocillo -> barcode ",
         "probablemente NO es correcto (o el BAM no es el de esa muestra). No sigo; revisa la tabla.")
  }
  message("Mapeo coherente con los BAM (rho >= ", MIN_RHO, ").")
}

# =============================================================================
# ETAPA pileup -- cellsnp-lite + eagle (via script de Numbat), una muestra a la vez
# =============================================================================
if ("pileup" %in% STEPS) {
  tools_needed <- c(cellsnp = "cellsnp-lite", eagle = "eagle", samtools = "samtools")
  found <- Sys.which(tools_needed)
  print(found)
  if (any(!nzchar(found))) stop("Faltan en el PATH: ", paste(tools_needed[!nzchar(found)], collapse = ", "))
  miss <- c(SNP_VCF, PANEL_DIR, GMAP, PILEUP_SCRIPT)
  miss <- miss[!file.exists(miss)]
  if (length(miss) > 0) stop("No existen estas rutas de referencia: ", paste(miss, collapse = ", "))

  # El script de pileup debe aceptar --cellTAG / --UMItag (datos no 10x)
  helptxt <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                      c(PILEUP_SCRIPT, "--help"), stdout = TRUE, stderr = TRUE))
  if (!any(grepl("cellTAG", helptxt)) || !any(grepl("UMItag", helptxt))) {
    stop("Tu version de pileup_and_phase.R no acepta --cellTAG/--UMItag. Actualiza Numbat ",
         "(devtools::install_github('kharchenkolab/numbat')) o avisame y llamamos a cellsnp-lite directamente.")
  }

  # Convencion de nombres de cromosoma BAM vs VCF
  bam1 <- bam_path(samples_run[1])
  sq   <- system(paste("samtools view -H", shQuote(bam1), "| awk '/^@SQ/{print $2; exit}'"), intern = TRUE)
  v1   <- system(paste("zcat -f", shQuote(SNP_VCF), "| grep -v '^#' | head -n 1 | cut -f1"), intern = TRUE)
  message("Contig en BAM: ", sq, " | contig en VCF: ", v1)
  if (grepl("^SN:chr", sq) != grepl("^chr", v1)) {
    stop("Los nombres de cromosoma del BAM (", sq, ") y del VCF (", v1, ") no coinciden. ",
         "Renombra el VCF con: bcftools annotate --rename-chrs <mapa> -Oz -o <nuevo.vcf.gz> <vcf>")
  }

  bc_dir <- file.path(OUT_ROOT, "barcodes"); dir.create(bc_dir, showWarnings = FALSE)
  for (s in samples_run) {
    dir.create(file.path(OUT_ROOT, s), showWarnings = FALSE)
    if (file.exists(allele_file(s))) { message("[pileup] ", s, ": ya existe -- se salta"); next }
    if (!acquire_lock(s, "pileup")) next
    if (!file.exists(paste0(bam_path(s), ".bai")) && !file.exists(sub("\\.bam$", ".bai", bam_path(s)))) {
      message("[pileup] ", s, ": el BAM no tiene indice; ejecutando samtools index")
      system2("samtools", c("index", "-@", NCORES_PILEUP, shQuote(bam_path(s))))
    }
    bcf <- file.path(bc_dir, paste0(s, "_barcodes.tsv"))
    writeLines(sort(unique(cell_map$barcode[cell_map$sample == s])), bcf)
    message("\n[pileup] ", s, " -- esto tarda (horas segun el BAM)")
    args <- c(PILEUP_SCRIPT, "--label", s, "--samples", s, "--bams", bam_path(s),
              "--barcodes", bcf, "--outdir", file.path(OUT_ROOT, s),
              "--gmap", GMAP, "--snpvcf", SNP_VCF, "--paneldir", PANEL_DIR,
              "--cellTAG", CELL_TAG, "--UMItag", UMI_TAG, "--ncores", NCORES_PILEUP)
    logf <- file.path(OUT_ROOT, s, "pileup.log")
    t0 <- Sys.time()
    st <- system2(file.path(R.home("bin"), "Rscript"), args, stdout = logf, stderr = logf)
    ok_pu <- st == 0 && file.exists(allele_file(s))
    release_lock(s, "pileup")
    log_time(s, "pileup", t0, Sys.time(), status = if (ok_pu) "ok" else "error")
    if (!ok_pu) message("ERROR en pileup de ", s, " (status ", st, "). Revisa ", logf)
    else message("[pileup] ", s, " terminado en ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  }
}

# =============================================================================
# ETAPA numbat -- por muestra
# =============================================================================
build_ref <- function() {
  ct <- as.character(immune@meta.data[[CELLTYPE_COL_IMMUNE]])
  keep <- !is.na(ct)
  grp <- ifelse(ct %in% c("Monocyte14", "Monocyte16"), "Myeloid",
         ifelse(ct == "Bcell", "Bcell", ifelse(ct == "NKcell", "NK", "Tcell")))
  annot <- data.frame(cell = colnames(immune)[keep], group = grp[keep], stringsAsFactors = FALSE)
  cm <- GetAssayData(immune, layer = "counts")[, annot$cell]
  cm <- as(cm, "CsparseMatrix"); cm@x <- round(cm@x); cm <- Matrix::drop0(cm)   # conteos enteros
  message("Referencia interna: ", paste(names(table(annot$group)), table(annot$group), collapse = " | "))
  numbat::aggregate_counts(as(cm, "CsparseMatrix"), annot)
}

harmonize_chr <- function(df) {
  ref_chr <- tryCatch(as.character(head(numbat::gtf_hg38$CHROM, 5)), error = function(e) NULL)
  if (is.null(ref_chr)) return(df)
  ref_has <- any(grepl("^chr", ref_chr))
  df_has  <- any(grepl("^chr", as.character(df$CHROM[1:min(5, nrow(df))])))
  if (ref_has && !df_has) df$CHROM <- paste0("chr", df$CHROM)
  if (!ref_has && df_has) df$CHROM <- sub("^chr", "", df$CHROM)
  df
}

if ("numbat" %in% STEPS) {
  suppressPackageStartupMessages(library(numbat))
  ref_expr <- build_ref()
  for (s in samples_run) {
    out_dir <- file.path(OUT_ROOT, s)
    if (!file.exists(allele_file(s))) { message("[numbat] ", s, ": falta el fichero alelico -- se salta"); next }
    if (!is.na(latest_file(out_dir, "clone_post"))) {
      if (!NUMBAT_FORCE) { message("[numbat] ", s, ": ya hay clone_post -- se salta (NUMBAT_FORCE=1 para rehacer)"); next }
      # rehacer: se guardan los resultados anteriores en prev_run_<fecha>/ (se conservan allele_counts y los logs)
      keep <- "allele_counts|pileup\\.log|run_pileup\\.sh|\\.running$"
      old <- list.files(out_dir, full.names = TRUE)
      old <- old[!dir.exists(old) & !grepl(keep, basename(old))]
      bk <- file.path(out_dir, paste0("prev_run_", format(Sys.time(), "%Y%m%d_%H%M%S")))
      dir.create(bk); file.copy(old, bk); unlink(old)
      message("[numbat] ", s, ": resultados anteriores movidos a ", basename(bk))
    }
    if (file.exists(lock_file(s, "pileup"))) { message("[numbat] ", s, ": su pileup aun esta en curso -- se salta"); next }
    if (!acquire_lock(s, "numbat")) next
    cm_s <- cell_map %>% filter(sample == s)
    if (nrow(cm_s) < MIN_CELLS_PER_SAMPLE) { message("[numbat] ", s, ": solo ", nrow(cm_s), " celulas -- se salta"); next }

    ct <- GetAssayData(tumor,  layer = "counts")[, cm_s$cell[cm_s$compartment == "Tumor"],  drop = FALSE]
    ci <- GetAssayData(immune, layer = "counts")[, cm_s$cell[cm_s$compartment == "Immune"], drop = FALSE]
    g  <- intersect(rownames(ct), rownames(ci))
    cm_mat <- cbind(ct[g, , drop = FALSE], ci[g, , drop = FALSE])
    colnames(cm_mat) <- cm_s$barcode[match(colnames(cm_mat), cm_s$cell)]
    cm_mat <- as(cm_mat, "CsparseMatrix")
    # Numbat (Poisson-lognormal) exige conteos ENTEROS; los de SORT-seq traen decimales
    # (correccion de colisiones de UMI). Se redondea; se informa de cuanto cambia.
    frac_noint <- mean(abs(cm_mat@x - round(cm_mat@x)) > 1e-6)
    message("[numbat] ", s, ": ", round(100 * frac_noint, 1), "% de los valores no nulos no eran enteros -> se redondean")
    cm_mat@x <- round(cm_mat@x)
    cm_mat <- Matrix::drop0(cm_mat)

    df_allele <- data.table::fread(allele_file(s), data.table = FALSE)
    df_allele <- harmonize_chr(df_allele)
    n_with_snp <- dplyr::n_distinct(df_allele$cell[df_allele$cell %in% colnames(cm_mat)])
    message("\n[numbat] ", s, ": ", ncol(cm_mat), " celulas x ", nrow(cm_mat), " genes | ",
            nrow(df_allele), " filas alelicas | celulas con algun SNP: ", n_with_snp)
    t0 <- Sys.time()
    ok_nb <- tryCatch({
      numbat::run_numbat(cm_mat, ref_expr, df_allele, genome = GENOME, t = NUMBAT_T,
                         min_cells = NUMBAT_MIN_CELLS,
                         min_LLR = NUMBAT_MIN_LLR, max_entropy = NUMBAT_MAX_ENTROPY,
                         ncores = NCORES_NUMBAT, plot = TRUE, out_dir = out_dir)
      TRUE
    }, error = function(e) {
      message("ERROR en Numbat (", s, "): ", conditionMessage(e),
              "\n  (si menciona 'chr'/cromosomas, prueba el fork sbamopoulos/numbat_chrprefix)")
      FALSE
    })
    release_lock(s, "numbat")
    log_time(s, "numbat", t0, Sys.time(), status = if (ok_nb) "ok" else "error")
    message("[numbat] ", s, if (ok_nb) " terminado en " else " fallo tras ",
            round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  }
}

if ("timing" %in% STEPS) make_timing_plots()

# =============================================================================
# ETAPA collect -- resultados + cruce con atlas_region / malignancy / run
# =============================================================================
if ("collect" %in% STEPS) {
  tryCatch(make_timing_plots(), error = function(e) message("[timing] no se pudo hacer la grafica: ", conditionMessage(e)))
  atlas_df <- read.csv("TABLE_marker_expression_tumor_atlas_region_knn.csv",
                       row.names = 1, stringsAsFactors = FALSE) %>%
    rownames_to_column("cell") %>% mutate(cell = strip_prefix(cell)) %>% select(cell, atlas_region)

  mal_col <- intersect(c("celltype_own", "scMalignantFinder_prediction"), colnames(tumor@meta.data))[1]
  if (!is.na(mal_col)) {
    mal_df0 <- tumor@meta.data %>% rownames_to_column("cell") %>%
      transmute(cell, malignancy = as.character(.data[[mal_col]]))
  } else {
    f77 <- "TABLE_pEMT_cell_metadata_full.csv"
    if (!file.exists(f77)) stop("No hay columna de malignancy ni ", f77)
    mal_df0 <- read.csv(f77, stringsAsFactors = FALSE) %>%
      mutate(cell = strip_prefix(cell)) %>% select(cell, malignancy) %>% distinct(cell, .keep_all = TRUE)
  }

  res_list <- list(); seg_list <- list(); cov_list <- list()
  for (s in samples_run) {
    out_dir <- file.path(OUT_ROOT, s)
    f_post <- latest_file(out_dir, "clone_post")
    if (is.na(f_post)) { message("[collect] ", s, ": sin clone_post -- se omite"); next }
    cp <- data.table::fread(f_post, data.table = FALSE)
    need <- c("cell", "compartment_opt", "p_cnv")
    if (!all(need %in% colnames(cp))) {
      message("[collect] ", s, ": columnas inesperadas en ", basename(f_post), ": ", paste(colnames(cp), collapse = ", "))
      next
    }
    keep <- intersect(c("cell", "compartment_opt", "p_cnv", "clone_opt", "p_opt", "GT_opt"), colnames(cp))
    cp <- cp[, keep, drop = FALSE] %>% rename(barcode = cell)
    cm_s <- cell_map %>% filter(sample == s) %>% select(cell, barcode, compartment, sample)
    res_list[[s]] <- cp %>% inner_join(cm_s, by = "barcode")

    f_seg <- latest_file(out_dir, "segs_consensus")
    if (!is.na(f_seg)) { sg <- data.table::fread(f_seg, data.table = FALSE); sg$sample <- s; seg_list[[s]] <- sg }
    if (file.exists(allele_file(s))) {
      al <- data.table::fread(allele_file(s), data.table = FALSE, select = c("cell", "DP"))
      cov_list[[s]] <- al %>% filter(DP > 0) %>% count(cell, name = "n_snps") %>% mutate(sample = s)
    }
  }
  if (length(res_list) == 0) stop("No hay resultados de Numbat que recoger todavia.")

  num_df <- bind_rows(res_list) %>%
    left_join(atlas_df, by = "cell") %>% left_join(mal_df0, by = "cell") %>%
    mutate(tumor_called = compartment_opt == "tumor",
           region_label = ifelse(compartment == "Immune", "Immune (control)", atlas_region),
           malignancy   = ifelse(compartment == "Immune", "Control", malignancy),
           run          = unname(RUN_MAP[sample]))
  if (length(cov_list) > 0) {
    cov_all <- bind_rows(cov_list)
    num_df <- num_df %>% left_join(cov_all %>% rename(barcode = cell), by = c("barcode", "sample"))
    num_df$n_snps[is.na(num_df$n_snps)] <- 0
  }
  # Pocillos "inmunes" con marcadores epiteliales (KRT5/KRT19/EPCAM): son celulas epiteliales mal
  # sorteadas, no inmunes. Se separan del control (criterio por expresion, independiente del CNV).
  # Se genera con TABLE_immune_well_marker_flags.csv (ver instrucciones); si no existe, no se aplica.
  num_df$epi_like <- FALSE
  f_flag <- "TABLE_immune_well_marker_flags.csv"
  if (file.exists(f_flag)) {
    fl <- read.csv(f_flag, stringsAsFactors = FALSE)
    num_df$epi_like <- num_df$compartment == "Immune" & num_df$cell %in% fl$cell[fl$epi_like %in% TRUE]
    message("[control] pocillos inmunes con marcadores epiteliales (excluidos del control): ",
            sum(num_df$epi_like), "/", sum(num_df$compartment == "Immune"))
    num_df$region_label[num_df$epi_like] <- "Immune well, epithelial-like"
    num_df$malignancy[num_df$epi_like]   <- "Control (epithelial-like)"
  } else message("[control] no hay ", f_flag, " -> el control inmune NO esta depurado de celulas epiteliales")
  write.csv(num_df, "TABLE_numbat_per_cell.csv", row.names = FALSE)
  if (length(seg_list) > 0) write.csv(bind_rows(seg_list), "TABLE_numbat_segments_consensus_all_samples.csv", row.names = FALSE)

  # --- Tasa de falsos positivos (control inmune) ---
  fp <- num_df %>% filter(compartment == "Immune", !epi_like) %>%
    summarise(n = dplyr::n(), n_tumor_called = sum(tumor_called), pct = 100 * mean(tumor_called))
  message("\nControl inmune: ", fp$n_tumor_called, "/", fp$n, " llamadas 'tumor' (", round(fp$pct, 2), "%)")
  p0 <- max(fp$n_tumor_called / fp$n, 0.01)
  binom_p <- function(k, n) if (n >= 3) binom.test(k, n, p = p0, alternative = "greater")$p.value else NA_real_

  summ <- num_df %>%
    group_by(region_label, malignancy) %>%
    summarise(n_cells = dplyr::n(), n_tumor_called = sum(tumor_called),
              pct_tumor_called = 100 * mean(tumor_called), median_p_cnv = median(p_cnv, na.rm = TRUE),
              median_n_snps = if ("n_snps" %in% names(num_df)) median(n_snps) else NA_real_,
              .groups = "drop") %>%
    rowwise() %>% mutate(p_binom_vs_control = binom_p(n_tumor_called, n_cells)) %>% ungroup() %>%
    mutate(padj = p.adjust(p_binom_vs_control, method = "BH")) %>%
    arrange(malignancy, desc(pct_tumor_called))
  write.csv(summ, "TABLE_numbat_tumor_called_by_region.csv", row.names = FALSE)
  message("\n=== % celulas llamadas 'tumor' por Numbat, region x malignancy ===")
  print(as.data.frame(summ))

  by_sample <- num_df %>% filter(malignancy == "Malignant") %>%
    group_by(sample, run, region_label) %>%
    summarise(n_cells = dplyr::n(), n_tumor_called = sum(tumor_called),
              pct_tumor_called = 100 * mean(tumor_called), .groups = "drop")
  write.csv(by_sample, "TABLE_numbat_Malignant_by_sample.csv", row.names = FALSE)

  by_run <- num_df %>% filter(malignancy %in% c("Malignant", "Control")) %>%
    group_by(run, region_label, malignancy) %>%
    summarise(n_cells = dplyr::n(), pct_tumor_called = 100 * mean(tumor_called), .groups = "drop")
  write.csv(by_run, "TABLE_numbat_tumor_called_by_region_and_run.csv", row.names = FALSE)

  if ("n_snps" %in% names(num_df)) {
    cov_s <- num_df %>% group_by(sample, compartment) %>%
      summarise(n_cells = dplyr::n(), median_snps_per_cell = median(n_snps),
                pct_cells_with_ge10_snps = 100 * mean(n_snps >= 10), .groups = "drop")
    write.csv(cov_s, "TABLE_numbat_snp_coverage_by_sample.csv", row.names = FALSE)
    message("\n=== Cobertura alelica por muestra (si es baja, 'normal' no es concluyente) ===")
    print(as.data.frame(cov_s))
  }

  # --- Figuras ---
  p_bar <- ggplot(summ, aes(x = region_label, y = pct_tumor_called, fill = malignancy)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    geom_hline(yintercept = 100 * p0, linetype = "dashed") +
    labs(title = "Celulas llamadas 'tumor' por Numbat (CNV haplotipo-aware)",
         subtitle = paste0("Linea discontinua = tasa en el control inmune (", round(100 * p0, 1), "%)"),
         x = NULL, y = "% de celulas") +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot_multi(p_bar, "figures_numbat/BARPLOT_numbat_tumor_called_by_region", width = 8.5, height = 5.5)

  p_heat <- ggplot(by_sample %>% filter(n_cells >= 3), aes(x = region_label, y = sample, fill = pct_tumor_called)) +
    geom_tile(color = "white") + geom_text(aes(label = n_cells), size = 2.8) +
    scale_fill_gradient(low = "grey95", high = "firebrick", limits = c(0, 100)) +
    labs(title = "Malignant: % celulas 'tumor' (Numbat) por muestra x region",
         subtitle = "Numero = celulas por casilla (>= 3)", x = NULL, y = NULL, fill = "% tumor") +
    theme_bw(base_size = 10) + theme(axis.text.x = element_text(angle = 40, hjust = 1))
  save_plot_multi(p_heat, "figures_numbat/HEATMAP_numbat_Malignant_sample_x_region", width = 8, height = 6.5)

  p_viol <- ggplot(num_df, aes(x = region_label, y = p_cnv, fill = malignancy)) +
    geom_violin(position = position_dodge(0.8), scale = "width", alpha = 0.7) +
    labs(title = "Probabilidad posterior de CNV (p_cnv, Numbat)", x = NULL, y = "p_cnv") +
    theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_plot_multi(p_viol, "figures_numbat/VIOLIN_numbat_p_cnv_by_region", width = 8.5, height = 5.5)
}

message("\n============================================================")
message("LISTO (etapas: ", paste(STEPS, collapse = ", "), ")")
message("  TABLE_numbat_cell_barcode_map.csv / TABLE_numbat_mapping_validation.csv")
message("  numbat_output/<muestra>/   allele_counts, clone_post_*.tsv, segs_consensus_*.tsv, plots de Numbat")
message("  TABLE_numbat_per_cell.csv / _tumor_called_by_region.csv / _Malignant_by_sample.csv / _by_region_and_run.csv")
message("  TABLE_numbat_snp_coverage_by_sample.csv / TABLE_numbat_segments_consensus_all_samples.csv")
message("  figures_numbat/BARPLOT_..., HEATMAP_..., VIOLIN_...")
message("============================================================")
