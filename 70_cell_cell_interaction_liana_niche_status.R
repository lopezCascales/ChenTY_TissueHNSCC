#
# Author script Maria Teresa Lopez Cascales
# Chien lab 2026

# =============================================================================
# Cell-cell interaction -- LIANA (CellPhoneDB) across the 4 conditions
# niche × metastatic status
# =============================================================================
# DESIGN
#   Conditions: Niche_metastasis, Niche_nonmetastasis,
#                 Nonniche_metastasis, Nonniche_nonmetastasis
#   Groups      : Tumour-Malignant / Tumour-Normal (scMalignantFinder),
#                 Fibroblast (optional, see SEPARATE_FIBROBLASTS),
#                 immune = consensus_celltype (Masopust), with the
#                 B-cell category handled according to BCELL_HANDLING.
#   Method      : liana_wrap(method = ‘cellphonedb’, resource = ‘Consensus’).
#                 p-values by permutation, WITHOUT correction for multiple testing
#                 (same as your original tables); resolution 0.001.
#
# OUTPUTS
#   liana_results_v2/  tables
#   figures_liana/     figures (.pdf / .svg / .tiff), text in English
#
# CAUTIONS
#   - “Not significant” in a condition does not mean “absent”: CellPhoneDB runs
#     by condition and with a threshold. Comparisons between conditions are
#     restricted to groups present in both.
#   - Tumour cells projected onto non-epithelial regions of the atlas
#     (possible duplicates) remain within Tumour-*. Scripts 65/66


library(Seurat)
library(SingleCellExperiment)
library(liana)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

# En una sesion de R ya abierta (source() en la consola), paquetes de Bioconductor
# cargados despues de dplyr (matrixStats, IRanges, S4Vectors...) enmascaran sus
# verbos: matrixStats::count() daba "Argument 'x' is not a vector: list".
# Se fijan aqui explicitamente.
count <- dplyr::count;       select <- dplyr::select;     filter <- dplyr::filter
mutate <- dplyr::mutate;     summarise <- dplyr::summarise; arrange <- dplyr::arrange
distinct <- dplyr::distinct; slice <- dplyr::slice;       rename <- dplyr::rename
desc <- dplyr::desc;         first <- dplyr::first

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

# =============================================================================
# AJUSTES
# =============================================================================
PVAL_CUTOFF          <- 0.05
MIN_CELLS_PER_GROUP  <- 10       # grupos con menos celulas se quitan antes de correr liana
SEPARATE_FIBROBLASTS <- TRUE     # celulas tumor con singleRlabels_main == "Fibroblasts" -> grupo "Fibroblast"
BCELL_HANDLING       <- "keep"   # "keep" = etiqueta original Bcell
                                 # "atlas_knn" = separa Bcell segun TABLE_immune_cells_atlas_fine_label_knn.csv (script 67)
BCELL_MIN_PURITY     <- 0.6      # solo con "atlas_knn": pureza minima de los 15 vecinos
TOP_N_PAIRS          <- 15       # pares L-R por panel en la figura de B/plasma
COMPARE_TESTED_IN_BOTH <- TRUE   # TRUE = en las comparaciones entre condiciones solo cuentan pares testados en las DOS
                                 # (evita confundir "no se pudo testar" con "no significativo"; el numero de pares
                                 # testados varia mucho entre condiciones). FALSE = un par no testado cuenta como no significativo.

dir.create("liana_results_v2", showWarnings = FALSE)
dir.create("figures_liana", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 12, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: objetos mapeados (tumor + immune de cada niche) y etiquetas
# =============================================================================
objs <- list(Niche    = readRDS("reference_atlas/query_niche_mapped.rds"),
             Nonniche = readRDS("reference_atlas/query_nonniche_mapped.rds"))

bcell_relabel <- NULL
if (BCELL_HANDLING == "atlas_knn") {
  knn_path <- "TABLE_immune_cells_atlas_fine_label_knn.csv"
  stopifnot("Falta TABLE_immune_cells_atlas_fine_label_knn.csv (script 67)" = file.exists(knn_path))
  knn <- read.csv(knn_path, stringsAsFactors = FALSE) %>%
    filter(celltype_own == "Bcell") %>%
    mutate(new_label = case_when(purity < BCELL_MIN_PURITY ~ "Bcell-unresolved",
                                 pred_fine == "Plasma"     ~ "Plasma-like",
                                 pred_fine == "B cells"    ~ "B cell",
                                 pred_fine == "pDC"        ~ "pDC-like",
                                 pred_fine == "cDC"        ~ "cDC-like",
                                 TRUE                      ~ "Bcell-unresolved"))
  bcell_relabel <- setNames(knn$new_label, knn$cell)
  message("Bcell reetiquetadas segun el atlas (kNN):")
  print(table(knn$new_label))
}

make_group <- function(obj) {
  meta <- obj@meta.data
  grp <- ifelse(meta$compartment == "Tumor",
                paste0("Tumor-", meta$celltype_own),
                as.character(meta$celltype_own))
  if (SEPARATE_FIBROBLASTS && "singleRlabels_main" %in% colnames(meta)) {
    is_fib <- meta$compartment == "Tumor" & !is.na(meta$singleRlabels_main) &
              meta$singleRlabels_main == "Fibroblasts"
    grp[is_fib] <- "Fibroblast"
  }
  if (!is.null(bcell_relabel)) {
    idx <- match(rownames(meta), names(bcell_relabel))
    has <- !is.na(idx)
    grp[has] <- bcell_relabel[idx[has]]
  }
  grp
}

tumor_like <- function(x) grepl("^Tumor-", x) | x == "Fibroblast"

# =============================================================================
# PASO 2: SingleCellExperiment con logcounts calculados desde los counts RNA
# (evita depender de la capa "data" del objeto Seurat)
# =============================================================================
build_sce <- function(obj, cells, groups) {
  counts <- GetAssayData(obj, assay = "RNA", layer = "counts")[, cells, drop = FALSE]
  lib    <- Matrix::colSums(counts)
  norm   <- counts %*% Matrix::Diagonal(x = 1e4 / lib)
  if (!inherits(norm, "dgCMatrix")) norm <- methods::as(norm, "CsparseMatrix")
  norm@x <- log1p(norm@x)
  dimnames(norm) <- dimnames(counts)
  SingleCellExperiment(assays = list(counts = counts, logcounts = norm),
                       colData = S4Vectors::DataFrame(liana_group = groups, row.names = cells))
}

# =============================================================================
# PASO 3: liana en cada condicion
# =============================================================================
conditions <- data.frame(niche  = c("Niche", "Niche", "Nonniche", "Nonniche"),
                         status = c("metastasis", "nonmetastasis", "metastasis", "nonmetastasis"),
                         stringsAsFactors = FALSE)
conditions$condition <- paste0(conditions$niche, "_", conditions$status)

run_condition <- function(niche_label, status_label, cond_label) {
  obj  <- objs[[niche_label]]
  meta <- obj@meta.data
  grp_all <- make_group(obj)

  keep  <- meta$status == status_label
  cells <- rownames(meta)[keep]
  grp   <- grp_all[keep]

  tab   <- table(grp)
  small <- names(tab)[tab < MIN_CELLS_PER_GROUP]
  if (length(small) > 0) {
    message("[", cond_label, "] grupos quitados por tener < ", MIN_CELLS_PER_GROUP, " celulas: ",
            paste0(small, " (", tab[small], ")", collapse = ", "))
  }
  ok    <- !(grp %in% small)
  cells <- cells[ok]; grp <- grp[ok]
  message("[", cond_label, "] ", length(cells), " celulas, ", length(unique(grp)), " grupos")

  sce <- build_sce(obj, cells, grp)
  set.seed(1234)
  res <- liana_wrap(sce, method = "cellphonedb", resource = "Consensus", idents_col = "liana_group")
  if (is.list(res) && !is.data.frame(res)) res <- res$cellphonedb   # por si la version devuelve lista
  res <- as.data.frame(res)
  res$condition <- cond_label
  res$niche     <- niche_label
  res$status    <- status_label

  meta_k  <- meta[cells, , drop = FALSE]
  group_n <- data.frame(condition = cond_label, group = names(table(grp)),
                        n_cells = as.integer(table(grp)), stringsAsFactors = FALSE)
  if (all(c("nCount_RNA", "nFeature_RNA") %in% colnames(meta_k))) {
    group_n$median_nCount_RNA   <- as.numeric(tapply(meta_k$nCount_RNA,   grp, median)[group_n$group])
    group_n$median_nFeature_RNA <- as.numeric(tapply(meta_k$nFeature_RNA, grp, median)[group_n$group])
    message("[", cond_label, "] mediana nCount_RNA = ", round(median(meta_k$nCount_RNA)),
            ", mediana nFeature_RNA = ", round(median(meta_k$nFeature_RNA)))
  }

  list(res = res, groups = sort(unique(grp)), group_n = group_n)
}

runs <- lapply(seq_len(nrow(conditions)), function(i)
  run_condition(conditions$niche[i], conditions$status[i], conditions$condition[i]))
names(runs) <- conditions$condition

liana_all      <- bind_rows(lapply(runs, `[[`, "res"))
groups_by_cond <- lapply(runs, `[[`, "groups")
group_n_all    <- bind_rows(lapply(runs, `[[`, "group_n"))

liana_all <- liana_all %>%
  mutate(source     = as.character(source),
         target     = as.character(target),
         condition  = factor(condition, levels = conditions$condition),
         sig        = pvalue < PVAL_CUTOFF,
         pair_label = paste0(ligand.complex, " -> ", receptor.complex),
         key        = paste(source, target, ligand.complex, receptor.complex, sep = "|"),
         class      = ifelse(tumor_like(source) | tumor_like(target),
                             "Tumor compartment involved", "Immune-immune only"))

write.csv(liana_all,   "liana_results_v2/TABLE_liana_v2_all_conditions.csv", row.names = FALSE)
write.csv(group_n_all, "liana_results_v2/TABLE_liana_v2_cells_per_group.csv", row.names = FALSE)

message("\nInteracciones significativas (p < ", PVAL_CUTOFF, ") por condicion:")
print(liana_all %>% group_by(condition) %>%
        summarise(tested = n(), significant = sum(sig),
                  pct_significant = round(100 * sum(sig) / n(), 1)))

all_groups   <- sort(unique(c(liana_all$source, liana_all$target)))
tumor_groups <- all_groups[tumor_like(all_groups)]
immune_groups <- setdiff(all_groups, tumor_groups)
tumor_order  <- tumor_groups[order(match(tumor_groups, c("Tumor-Malignant", "Tumor-Normal", "Fibroblast")))]
group_order  <- c(tumor_order, immune_groups)

# =============================================================================
# FIGURA 1: n de pares L-R significativos, source x target, por condicion
# (casilla en blanco = grupo ausente en esa condicion)
# =============================================================================
counts_st <- liana_all %>% filter(sig) %>% count(condition, source, target, name = "n_sig")
grid <- bind_rows(lapply(names(groups_by_cond), function(cn) {
  g <- groups_by_cond[[cn]]
  expand.grid(source = g, target = g, stringsAsFactors = FALSE) %>% mutate(condition = cn)
})) %>%
  mutate(condition = factor(condition, levels = conditions$condition)) %>%
  left_join(counts_st, by = c("condition", "source", "target")) %>%
  mutate(n_sig = ifelse(is.na(n_sig), 0L, n_sig))
write.csv(grid, "liana_results_v2/TABLE_liana_v2_significant_counts_source_target.csv", row.names = FALSE)

p1 <- ggplot(grid, aes(x = target, y = source, fill = n_sig)) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_wrap(~ condition, ncol = 2) +
  scale_x_discrete(limits = group_order, drop = FALSE) +
  scale_y_discrete(limits = rev(group_order), drop = FALSE) +
  scale_fill_gradient(low = "white", high = "#B2182B", name = "Significant\nL-R pairs") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
  labs(title = "Significant ligand-receptor pairs between cell groups",
       subtitle = "Blank = group absent in that condition",
       x = "Target (receptor)", y = "Source (ligand)")
save_plot_multi(p1, "figures_liana/LIANA_v2_heatmap_source_target_by_condition", width = 14, height = 12)

# =============================================================================
# FIGURA 2: tumor <-> cada grupo (n de pares significativos), por condicion
# =============================================================================
tumor_focus <- intersect(c("Tumor-Malignant", "Tumor-Normal"), all_groups)
if (length(tumor_focus) > 0) {
  partner_df <- bind_rows(
    grid %>% filter(source %in% tumor_focus, !tumor_like(target)) %>%
      mutate(tumor_group = source, partner = target, direction = "Tumor -> partner"),
    grid %>% filter(target %in% tumor_focus, !tumor_like(source)) %>%
      mutate(tumor_group = target, partner = source, direction = "partner -> Tumor")
  ) %>% mutate(panel = paste0(tumor_group, ": ", direction))

  p2 <- ggplot(partner_df, aes(x = condition, y = partner, fill = n_sig)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = ifelse(n_sig > 0, n_sig, "")), size = 2.3) +
    facet_wrap(~ panel, nrow = 1) +
    scale_y_discrete(limits = rev(immune_groups), drop = FALSE) +
    scale_fill_gradient(low = "white", high = "#B2182B", name = "Significant\nL-R pairs") +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
    labs(title = "Tumor cells and immune groups: significant L-R pairs by condition",
         x = NULL, y = NULL)
  save_plot_multi(p2, "figures_liana/LIANA_v2_tumor_vs_immune_partners", width = 15, height = 9)
}

# =============================================================================
# FIGURA 3: pares L-R entre tumor y grupos B / plasma
# =============================================================================
bplasma_groups <- all_groups[grepl("Plasma|^B cell|^Bcell", all_groups)]
if (length(tumor_focus) > 0 && length(bplasma_groups) > 0) {
  bp_pairs <- liana_all %>%
    filter(sig,
           (source %in% tumor_focus & target %in% bplasma_groups) |
           (target %in% tumor_focus & source %in% bplasma_groups)) %>%
    mutate(tumor_group = ifelse(source %in% tumor_focus, source, target),
           bp_group    = ifelse(source %in% bplasma_groups, source, target),
           direction   = ifelse(source %in% tumor_focus, "Tumor -> B/plasma", "B/plasma -> Tumor"))
  write.csv(bp_pairs, "liana_results_v2/TABLE_liana_v2_tumor_Bplasma_pairs.csv", row.names = FALSE)

  if (nrow(bp_pairs) > 0) {
    bp_top <- bp_pairs %>%
      group_by(tumor_group, bp_group, direction, pair_label) %>%
      summarise(max_lr = max(lr.mean), .groups = "drop") %>%
      group_by(tumor_group, bp_group, direction) %>%
      slice_max(max_lr, n = TOP_N_PAIRS, with_ties = FALSE) %>% ungroup()
    bp_plot <- bp_pairs %>% semi_join(bp_top, by = c("tumor_group", "bp_group", "direction", "pair_label"))
    n_y <- bp_plot %>% distinct(bp_group, direction, pair_label) %>% nrow()

    p3 <- ggplot(bp_plot, aes(x = condition, y = pair_label,
                              size = -log10(pvalue + 1e-3), color = lr.mean)) +
      geom_point() +
      facet_grid(bp_group + direction ~ tumor_group, scales = "free_y", space = "free_y") +
      scale_color_gradient(low = "#377EB8", high = "#E41A1C", name = "lr.mean") +
      scale_size(range = c(1, 5), name = "-log10(p)") +
      theme_classic(base_size = 8) +
      theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
      labs(title = "Ligand-receptor pairs between tumor and B / plasma groups",
           subtitle = paste0("Top ", TOP_N_PAIRS, " pairs per panel by lr.mean; only significant pairs are drawn"),
           x = NULL, y = NULL)
    save_plot_multi(p3, "figures_liana/LIANA_v2_tumor_Bplasma_pairs",
                    width = 11, height = min(24, max(6, 0.17 * n_y + 3)))
  }
} else {
  message("Figura 3 omitida: no hay grupos B/plasma o no hay grupos Tumor-Malignant/Normal.")
}

# =============================================================================
# FIGURA 4: comparaciones entre condiciones (pares significativos solo en A,
# en ambas o solo en B), restringidas a grupos presentes en las dos condiciones
# =============================================================================
wide <- liana_all %>%
  arrange(pvalue) %>%
  distinct(key, condition, .keep_all = TRUE) %>%
  select(key, source, target, ligand.complex, receptor.complex, class, condition, sig, lr.mean) %>%
  pivot_wider(names_from = condition, values_from = c(sig, lr.mean))
write.csv(wide, "liana_results_v2/TABLE_liana_v2_pairs_wide.csv", row.names = FALSE)

comparisons <- list(
  list(name = "Niche", a = "Niche_metastasis",    b = "Niche_nonmetastasis",    la = "metastasis", lb = "nonmetastasis"),
  list(name = "Nonniche", a = "Nonniche_metastasis", b = "Nonniche_nonmetastasis", la = "metastasis", lb = "nonmetastasis"),
  list(name = "Metastasis", a = "Niche_metastasis",    b = "Nonniche_metastasis",    la = "Niche", lb = "Nonniche"),
  list(name = "Nonmetastasis", a = "Niche_nonmetastasis", b = "Nonniche_nonmetastasis", la = "Niche", lb = "Nonniche")
)

compare_conditions <- function(cmp) {
  shared <- intersect(groups_by_cond[[cmp$a]], groups_by_cond[[cmp$b]])
  sa <- wide[[paste0("sig_", cmp$a)]]; sb <- wide[[paste0("sig_", cmp$b)]]
  keep <- wide$source %in% shared & wide$target %in% shared
  # NA = par no testado en esa condicion (no paso el filtro de expresion de liana)
  if (COMPARE_TESTED_IN_BOTH) keep <- keep & !is.na(sa) & !is.na(sb)
  sa[is.na(sa)] <- FALSE; sb[is.na(sb)] <- FALSE
  data.frame(
    comparison = paste0(cmp$name, ": A = ", cmp$la, ", B = ", cmp$lb),
    class      = wide$class[keep],
    category   = case_when(sa[keep] & sb[keep]  ~ "Both",
                           sa[keep] & !sb[keep] ~ "Only A",
                           !sa[keep] & sb[keep] ~ "Only B",
                           TRUE                 ~ "Neither"),
    stringsAsFactors = FALSE) %>%
    filter(category != "Neither")
}

cmp_counts <- bind_rows(lapply(comparisons, compare_conditions)) %>%
  count(comparison, class, category, name = "n_pairs") %>%
  mutate(category = factor(category, levels = c("Only A", "Both", "Only B")))
write.csv(cmp_counts, "liana_results_v2/TABLE_liana_v2_condition_comparison_counts.csv", row.names = FALSE)
message("\nComparaciones entre condiciones (pares significativos):")
print(as.data.frame(cmp_counts))

p4 <- ggplot(cmp_counts, aes(x = category, y = n_pairs, fill = category)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n_pairs), vjust = -0.3, size = 2.8) +
  facet_grid(class ~ comparison, scales = "free_y", labeller = label_wrap_gen(22)) +
  scale_fill_manual(values = c("Only A" = "#E41A1C", "Both" = "grey60", "Only B" = "#377EB8"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  theme_bw(base_size = 9) +
  labs(title = "Significant L-R pairs shared or specific to each condition",
       subtitle = paste0("Only groups present in both conditions are compared; ",
                         ifelse(COMPARE_TESTED_IN_BOTH,
                                "only pairs tested in both conditions",
                                "a pair not tested in one condition counts as not significant")),
       x = NULL, y = "Number of L-R pairs")
save_plot_multi(p4, "figures_liana/LIANA_v2_condition_comparison", width = 13, height = 6)

message("\n============================================================")
message("LISTO:")
message("  liana_results_v2/  (5 tablas)")
message("  figures_liana/LIANA_v2_heatmap_source_target_by_condition.*")
message("  figures_liana/LIANA_v2_tumor_vs_immune_partners.*")
message("  figures_liana/LIANA_v2_tumor_Bplasma_pairs.*")
message("  figures_liana/LIANA_v2_condition_comparison.*")
message("============================================================")
