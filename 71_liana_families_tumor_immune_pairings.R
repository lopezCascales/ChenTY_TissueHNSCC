# =============================================================================
# LIANA -- pares ligando-receptor por FAMILIAS GENICAS entre grupos celulares
# =============================================================================
# Lee la tabla del script 70 (liana_results_v2/TABLE_liana_v2_all_conditions.csv);
# NO vuelve a correr liana.
#
# EMPAREJAMIENTOS (cada uno en las dos direcciones):
#   Tumor - Immune (all) | Tumor - T cells | Tumor - Plasma/B | Tumor - Monocytes |
#   Tumor - Fibroblast   | T cells - Fibroblast
#   Tumor se mantiene separado en Tumor-Malignant y Tumor-Normal.
#
# FAMILIAS: cada par L-R se asigna a una familia si el gen del ligando O del
# receptor encaja con su patron (regex). Editables en FAMILIES. Para anadir una
# familia nueva: una linea con su regex, p.ej.  WNT = "(^|_)WNT[0-9]+[AB]?(_|$)"
# o una lista explicita de genes  MiLista = "(^|_)(GEN1|GEN2|GEN3)(_|$)".
#
# LECTURA DE LOS DOTPLOTS: cada fila es un par L-R (ligando -> receptor); el color
# es el mayor lr.mean entre las combinaciones de grupos del conjunto y el tamano es
# en cuantas combinaciones de grupos el par es significativo. Solo se dibujan
# pares significativos (p < PVAL_CUTOFF).
#
# CAUTELAS
#   - "Plasma/B" reune los grupos Bcell / Plasma-like / B cell que existan. Con
#     BCELL_HANDLING = "keep" en el script 70 es la categoria Bcell original.
#   - Fibroblast solo llega a 10 celulas en Niche_metastasis (46). En las otras
#     condiciones tiene 5-7 y no entra en liana: los emparejamientos con
#     fibroblastos solo tienen datos en Niche_metastasis.
#   - lr.mean y p-valor son los de CellPhoneDB (permutacion, sin correccion).

library(dplyr)
library(tidyr)
library(ggplot2)
library(svglite)

# Fijar verbos de dplyr por si una sesion abierta tiene paquetes que los enmascaran
count <- dplyr::count;       select <- dplyr::select;     filter <- dplyr::filter
mutate <- dplyr::mutate;     summarise <- dplyr::summarise; arrange <- dplyr::arrange
distinct <- dplyr::distinct; slice <- dplyr::slice;       rename <- dplyr::rename
desc <- dplyr::desc;         first <- dplyr::first

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

# =============================================================================
# AJUSTES
# =============================================================================
PVAL_CUTOFF        <- 0.05
FAMILIES_TO_PLOT   <- c("COL", "FGF", "LGALS")   # familias con dotplot detallado por emparejamiento
TOP_N_PER_FAMILY   <- 20                          # pares por familia y direccion en esos dotplots
TOP_N_TUMOR_IMMUNE <- 25                          # pares (todos los genes) en el dotplot tumor <-> immune

FAMILIES <- list(
  COL           = "(^|_)COL[0-9]+A[0-9]+(_|$)",                                        # colagenos
  FGF           = "(^|_)FGFR?[0-9]+(_|$)",                                              # FGF y FGFR
  LGALS         = "(^|_)LGALS[0-9]+(BP)?(_|$)",                                         # galectinas (+ LGALS3BP)
  Integrin      = "(^|_)ITG[ABM][0-9A-Z]+(_|$)",
  ECM_glycoprot = "(^|_)(FN1|LAM[ABC][0-9]|THBS[0-9]|SPP1|TNC|VTN|POSTN)(_|$)",
  TGFB          = "(^|_)(TGFB[0-9]|TGFBR[0-9])(_|$)",
  CD44_SDC      = "(^|_)(CD44|SDC[0-9])(_|$)",
  MIF_CD74      = "(^|_)(MIF|CD74)(_|$)",
  Chemokine     = "(^|_)(CCL[0-9]+|CXCL[0-9]+|CCR[0-9]+|CXCR[0-9]+|ACKR[0-9])(_|$)",
  GrowthFactor  = "(^|_)(VEGF[A-D]|FLT1|KDR|PDGF[ABCD]|PDGFR[AB]|EGF|EGFR|ERBB[2-4]|HBEGF|AREG|HGF|MET)(_|$)"
)

# T cells: subtipos T (CD4/CD8/gd/MAIT/NKT y los estados de Masopust); NK cells no entra
T_REGEX <- "^(CD4 |CD8 |gamma delta|MAIT|NKT|T |TCM|TEM|TEX|TPEX|TRM|TSCM)"

dir.create("liana_results_v2", showWarnings = FALSE)
dir.create("figures_liana", showWarnings = FALSE)
save_plot_multi <- function(p, filename_base, width = 12, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# PASO 1: tabla de liana y conjuntos de grupos
# =============================================================================
condition_levels <- c("Niche_metastasis", "Niche_nonmetastasis",
                      "Nonniche_metastasis", "Nonniche_nonmetastasis")

liana_all <- read.csv("liana_results_v2/TABLE_liana_v2_all_conditions.csv", stringsAsFactors = FALSE) %>%
  mutate(condition = factor(condition, levels = condition_levels),
         sig       = pvalue < PVAL_CUTOFF)

all_groups    <- sort(unique(c(liana_all$source, liana_all$target)))
tumor_like    <- function(x) grepl("^Tumor-", x) | x == "Fibroblast"
immune_groups <- all_groups[!tumor_like(all_groups)]

sets <- list(
  "Tumor"        = intersect(c("Tumor-Malignant", "Tumor-Normal"), all_groups),
  "Immune (all)" = immune_groups,
  "T cells"      = immune_groups[grepl(T_REGEX, immune_groups)],
  "Plasma/B"     = immune_groups[grepl("^Plasma|^Bcell|^B cell", immune_groups)],
  "Monocytes"    = immune_groups[grepl("^Monocyte", immune_groups)],
  "Fibroblast"   = intersect("Fibroblast", all_groups)
)
message("Grupos de cada conjunto:")
for (s in names(sets)) message("  ", s, " (", length(sets[[s]]), "): ", paste(sets[[s]], collapse = ", "))

message("\nCondiciones en las que existe el grupo Fibroblast:")
print(liana_all %>% group_by(condition) %>%
        summarise(fibroblast_present = any(source == "Fibroblast" | target == "Fibroblast")))

pairings <- list(c("Tumor", "Immune (all)"), c("Tumor", "T cells"), c("Tumor", "Plasma/B"),
                 c("Tumor", "Monocytes"),    c("Tumor", "Fibroblast"), c("T cells", "Fibroblast"))
pairing_names <- sapply(pairings, paste, collapse = " - ")

# =============================================================================
# PASO 2: filas de cada emparejamiento (dos direcciones)
# =============================================================================
extract_pairing <- function(df, setA, setB) {
  gA <- sets[[setA]]; gB <- sets[[setB]]
  if (length(gA) == 0 || length(gB) == 0) {
    message("Emparejamiento omitido (conjunto vacio): ", setA, " - ", setB)
    return(NULL)
  }
  # en Tumor se conserva el grupo concreto (Malignant / Normal); en el resto, el nombre del conjunto
  lab <- function(g, setname) if (setname == "Tumor") g else rep(setname, length(g))

  a2b <- df %>% filter(source %in% gA, target %in% gB) %>%
    mutate(from = lab(source, setA), to = lab(target, setB), from_set = setA, to_set = setB)
  b2a <- df %>% filter(source %in% gB, target %in% gA) %>%
    mutate(from = lab(source, setB), to = lab(target, setA), from_set = setB, to_set = setA)

  bind_rows(a2b, b2a) %>%
    mutate(pairing       = paste(setA, "-", setB),
           direction     = paste(from, "->", to),
           direction_set = paste(from_set, "->", to_set))
}

pair_rows <- bind_rows(lapply(pairings, function(p) extract_pairing(liana_all, p[1], p[2])))

# =============================================================================
# PASO 3: tumor <-> immune, TODOS los genes: tabla, top pares y genes mas frecuentes
# =============================================================================
ti <- pair_rows %>% filter(pairing == "Tumor - Immune (all)", sig)
write.csv(ti, "liana_results_v2/TABLE_liana_tumor_immune_significant_pairs.csv", row.names = FALSE)

ti_agg <- ti %>%
  group_by(direction, pair_label, condition) %>%
  summarise(max_lr = max(lr.mean), n_combos = n(), .groups = "drop")
ti_top <- ti_agg %>%
  group_by(direction, pair_label) %>% summarise(m = max(max_lr), .groups = "drop") %>%
  group_by(direction) %>% slice_max(m, n = TOP_N_TUMOR_IMMUNE, with_ties = FALSE) %>% ungroup()
ti_plot <- ti_agg %>% semi_join(ti_top, by = c("direction", "pair_label"))

p_ti <- ggplot(ti_plot, aes(x = condition, y = pair_label, size = n_combos, color = max_lr)) +
  geom_point() +
  facet_wrap(~ direction, nrow = 1, scales = "free_y") +
  scale_x_discrete(limits = condition_levels, drop = FALSE) +
  scale_color_gradient(low = "#377EB8", high = "#E41A1C", name = "max lr.mean") +
  scale_size(range = c(1.5, 6), name = "Group\ncombinations") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = "Tumor <-> immune: top significant ligand-receptor pairs (all genes)",
       subtitle = paste0("Top ", TOP_N_TUMOR_IMMUNE, " pairs per direction by lr.mean; 'Immune (all)' aggregates every immune group"),
       x = NULL, y = NULL)
save_plot_multi(p_ti, "figures_liana/LIANA_families_tumor_immune_top_pairs", width = 17, height = 9)

# genes mas frecuentes y prefijos (pista para decidir que otras familias mirar)
top_genes <- bind_rows(
  ti %>% transmute(role = "ligand",   gene = ligand,   pair_label, lr.mean, condition),
  ti %>% transmute(role = "receptor", gene = receptor, pair_label, lr.mean, condition)) %>%
  group_by(gene, role) %>%
  summarise(n_pairs = n_distinct(pair_label), n_conditions = n_distinct(condition),
            max_lr = max(lr.mean), .groups = "drop") %>%
  arrange(desc(n_pairs))
write.csv(top_genes, "liana_results_v2/TABLE_liana_tumor_immune_top_genes.csv", row.names = FALSE)

prefix_tab <- top_genes %>%
  mutate(prefix = sub("^([A-Za-z]+).*$", "\\1", gene)) %>%
  group_by(prefix) %>%
  summarise(n_genes = n_distinct(gene), n_pairs = sum(n_pairs), .groups = "drop") %>%
  arrange(desc(n_pairs))
write.csv(prefix_tab, "liana_results_v2/TABLE_liana_tumor_immune_gene_prefixes.csv", row.names = FALSE)
message("\nPrefijos de gen mas representados en pares significativos tumor <-> immune",
        " (pista para anadir familias en FAMILIES):")
print(as.data.frame(head(prefix_tab, 25)))

# =============================================================================
# PASO 4: asignar familias a los pares significativos de todos los emparejamientos
# =============================================================================
sig_rows <- pair_rows %>% filter(sig)
fam_rows <- bind_rows(lapply(names(FAMILIES), function(f) {
  hit <- grepl(FAMILIES[[f]], sig_rows$ligand.complex) | grepl(FAMILIES[[f]], sig_rows$receptor.complex)
  if (!any(hit)) return(NULL)
  sig_rows[hit, ] %>% mutate(family = f)
}))
if (is.null(fam_rows) || nrow(fam_rows) == 0) stop("Ningun par significativo encaja con las familias definidas.")
write.csv(fam_rows, "liana_results_v2/TABLE_liana_families_significant_pairs.csv", row.names = FALSE)

# =============================================================================
# FIGURA A: mapa de familias -- n de pares L-R distintos por emparejamiento,
# direccion y condicion (tumor sin separar Malignant/Normal)
# =============================================================================
overview <- fam_rows %>%
  group_by(condition, pairing, direction_set, family) %>%
  summarise(n_pairs = n_distinct(pair_label), .groups = "drop") %>%
  mutate(pairing = factor(pairing, levels = pairing_names))
write.csv(overview, "liana_results_v2/TABLE_liana_families_overview.csv", row.names = FALSE)

dir_levels <- overview %>% distinct(pairing, direction_set) %>% arrange(pairing, direction_set) %>% pull(direction_set)

p_over <- ggplot(overview, aes(x = direction_set, y = family, fill = n_pairs)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = n_pairs), size = 2.6) +
  facet_wrap(~ condition, ncol = 1) +
  scale_x_discrete(limits = dir_levels) +
  scale_y_discrete(limits = rev(names(FAMILIES))) +
  scale_fill_gradient(low = "#FDE0DD", high = "#B2182B", name = "Distinct\nL-R pairs") +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  labs(title = "Gene families among significant ligand-receptor pairs",
       subtitle = "Distinct L-R pairs per pairing and direction (tumor Malignant + Normal pooled); blank = none",
       x = NULL, y = NULL)
save_plot_multi(p_over, "figures_liana/LIANA_families_overview", width = 14, height = 13)

# =============================================================================
# FIGURAS B: un dotplot por emparejamiento con las familias de FAMILIES_TO_PLOT
# =============================================================================
agg <- fam_rows %>%
  group_by(pairing, direction, family, pair_label, condition) %>%
  summarise(max_lr = max(lr.mean), n_combos = n(), min_p = min(pvalue), .groups = "drop")
write.csv(agg, "liana_results_v2/TABLE_liana_families_aggregated.csv", row.names = FALSE)

for (pn in pairing_names) {
  d <- agg %>% filter(pairing == pn, family %in% FAMILIES_TO_PLOT)
  if (nrow(d) == 0) {
    message("Sin pares significativos de ", paste(FAMILIES_TO_PLOT, collapse = "/"), " en: ", pn)
    next
  }
  top <- d %>%
    group_by(direction, family, pair_label) %>% summarise(m = max(max_lr), .groups = "drop") %>%
    group_by(direction, family) %>% slice_max(m, n = TOP_N_PER_FAMILY, with_ties = FALSE) %>% ungroup()
  d   <- d %>% semi_join(top, by = c("direction", "family", "pair_label"))
  n_y <- d %>% distinct(family, pair_label) %>% nrow()

  p <- ggplot(d, aes(x = condition, y = pair_label, size = n_combos, color = max_lr)) +
    geom_point() +
    facet_grid(family ~ direction, scales = "free_y", space = "free_y") +
    scale_x_discrete(limits = condition_levels, drop = FALSE) +
    scale_color_gradient(low = "#377EB8", high = "#E41A1C", name = "max lr.mean") +
    scale_size(range = c(1.5, 6), name = "Group\ncombinations") +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
    labs(title = paste0(pn, ": ", paste(FAMILIES_TO_PLOT, collapse = " / "), " ligand-receptor pairs"),
         subtitle = paste0("Top ", TOP_N_PER_FAMILY, " pairs per family and direction by lr.mean; significant pairs only"),
         x = NULL, y = NULL)

  slug <- gsub("(^_+|_+$)", "", gsub("[^A-Za-z0-9]+", "_", pn))
  save_plot_multi(p, paste0("figures_liana/LIANA_families_", slug),
                  width = 15, height = min(28, max(5, 0.17 * n_y + 3)))
  message("Figura guardada: ", slug)
}

message("\n============================================================")
message("LISTO:")
message("  figures_liana/LIANA_families_tumor_immune_top_pairs.*")
message("  figures_liana/LIANA_families_overview.*")
message("  figures_liana/LIANA_families_<emparejamiento>.*  (uno por emparejamiento con datos)")
message("  liana_results_v2/TABLE_liana_families_*.csv, TABLE_liana_tumor_immune_*.csv")
message("============================================================")
