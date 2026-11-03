# =============================================================================
# 98_UMAP_projection_cleaned_CD4.R
# Proyeccion sobre el atlas (Kroehling 2026) de las celulas tras el filtro del script 97:
#   CD4+ Immune (sin contaminacion epitelial)  y  CD4- Tumor (sin celulas inmunes).
# 4 paneles por vista: Niche meta, Niche nonmeta, Nonniche meta, Nonniche nonmeta.
# Fondo = atlas coloreado por atlas_classification (paleta de 62/63/92); puntos con borde negro,
# relleno CD4- rojo #E41A1C, CD4+ cian #00CFCF (igual que 92).
# Vistas:
#   1_limpias   : solo celulas conservadas (kept) -> las de los .rds nuevos
#   2_removidas : solo celulas eliminadas (removed) -> donde cae la contaminacion
#   3_todas     : conservadas (circulos rellenos) + eliminadas (cruces negras)
#   4_CD4pos_limpias / 5_CD4neg_limpias : un solo grupo, para ver si se solapan con la region correcta
# Salidas (figures_umap_projection/): UMAP_cleaned<TAG>_<vista>.pdf/.png ; TABLE_UMAP_cleaned<TAG>_counts.csv ;
#   TABLE_UMAP_cleaned<TAG>_regions.csv (celulas por region del atlas segun kNN sobre el UMAP)
# Variables: TAG (defecto ""; debe coincidir con el TAG con el que corriste 97 -> lee
#   TABLE_CD4_filter_per_cell<TAG>.csv). Con TAG="" lee la ultima corrida sin sufijo (epi>=3).
# Uso (desde CellTyping):  source("98_UMAP_projection_cleaned_CD4.R")
# Requiere: TABLE_CD4_filter_per_cell<TAG>.csv (97), reference_atlas/query_*_mapped.rds y atlas_*_light.rds (60/61)
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count

TAG <- Sys.getenv("TAG", "")
f_cells <- paste0("TABLE_CD4_filter_per_cell", TAG, ".csv")
if (!file.exists(f_cells)) stop("No existe ", f_cells, " (corre 97 antes, o ajusta TAG)")
cells <- read.csv(f_cells, stringsAsFactors = FALSE)
message("Tabla: ", f_cells, " | celulas: ", nrow(cells))
print(table(cells$CD4grp, cells$fate))

atlas_colors <- c("T cells" = "#AAB8E8", "Epithelial" = "#F2A9A0", "Myeloid" = "#A8D8A8",
                  "Immune/Myeloid" = "#A8D8A8", "Fibroblasts" = "#E8EDA0", "B cells" = "#FFD199",
                  "Mast" = "#EFC2DE", "Endothelial" = "#C9B8DC", "Muscle" = "#D3D3D3")

# ---- atlas ligero --------------------------------------------------------------
meta_path <- "reference_atlas/atlas_metadata_light.rds"; umap_path <- "reference_atlas/atlas_umap_light.rds"
if (!file.exists(meta_path) || !file.exists(umap_path)) {
  message("Creando atlas ligero (lento, solo esta vez)...")
  af <- readRDS("reference_atlas/atlas_with_umap_model.rds")
  saveRDS(af@meta.data, meta_path); saveRDS(as.data.frame(Embeddings(af, "umap")), umap_path); rm(af); gc()
}
am <- readRDS(meta_path); au <- readRDS(umap_path)
atlas <- as.data.frame(au[rownames(am), 1:2]); colnames(atlas) <- c("UMAP_1", "UMAP_2")
atlas$atlas_classification <- am$atlas_classification

# ---- coordenadas ref.umap de las celulas query -----------------------------------
getxy <- function(path) {
  o <- readRDS(path); cl <- colnames(o); e <- Embeddings(o, "ref.umap")[cl, 1:2]
  data.frame(cell = cl, UMAP_1 = e[, 1], UMAP_2 = e[, 2],
             malig = if ("celltype_own" %in% colnames(o@meta.data)) as.character(o@meta.data[cl, "celltype_own"]) else NA_character_,
             stringsAsFactors = FALSE)
}
xy <- bind_rows(getxy("reference_atlas/query_niche_mapped.rds"), getxy("reference_atlas/query_nonniche_mapped.rds"))
xy <- xy[!duplicated(xy$cell), ]
d <- cells %>% inner_join(xy, by = "cell") %>%
  mutate(panel = factor(paste(niche, ifelse(status == "metastasis", "metastasis", "non-metastasis")),
                        levels = c("Niche metastasis", "Niche non-metastasis", "Nonniche metastasis", "Nonniche non-metastasis")),
         CD4 = CD4grp)
message("celulas con coordenadas: ", nrow(d), " de ", nrow(cells))

# region del atlas por kNN sobre el UMAP del atlas (k = 15, voto mayoritario)
if (requireNamespace("FNN", quietly = TRUE)) {
  nn <- FNN::get.knnx(as.matrix(atlas[, 1:2]), as.matrix(d[, c("UMAP_1", "UMAP_2")]), k = 15)$nn.index
  d$atlas_region <- apply(nn, 1, function(i) names(sort(table(atlas$atlas_classification[i]), decreasing = TRUE))[1])
} else {
  message("(FNN no instalado: se omite la tabla de regiones; install.packages('FNN'))"); d$atlas_region <- NA_character_
}

views <- list(
  "1_limpias"        = d %>% filter(fate == "kept"),
  "2_removidas"      = d %>% filter(fate == "removed"),
  "3_todas"          = d,
  "4_CD4pos_limpias" = d %>% filter(fate == "kept", CD4 == "CD4+"),
  "5_CD4neg_limpias" = d %>% filter(fate == "kept", CD4 == "CD4-"))
views <- views[sapply(views, nrow) > 0]

dir.create("figures_umap_projection", showWarnings = FALSE)
cnt <- bind_rows(lapply(names(views), function(v) views[[v]] %>% count(panel, CD4, name = "n") %>% mutate(vista = v)))
write.csv(cnt, file.path("figures_umap_projection", paste0("TABLE_UMAP_cleaned", TAG, "_counts.csv")), row.names = FALSE)
if (any(!is.na(d$atlas_region))) {
  rg <- d %>% count(CD4, fate, atlas_region, name = "n") %>% group_by(CD4, fate) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% ungroup()
  write.csv(rg, file.path("figures_umap_projection", paste0("TABLE_UMAP_cleaned", TAG, "_regions.csv")), row.names = FALSE)
  cat("\n=== Region del atlas donde cae cada grupo (% dentro de CD4grp x fate) ===\n"); print(as.data.frame(rg), row.names = FALSE)
}

OUTDIR_FIG <- "figures_umap_projection"; dir.create(OUTDIR_FIG, showWarnings = FALSE)   # subcarpeta: ggsave falla con dirname "." en el share SMB
fill_vals <- c("CD4-" = "#E41A1C", "CD4+" = "#00CFCF")
for (v in names(views)) {
  dv <- views[[v]]
  lab <- dv %>% group_by(panel) %>% summarise(n1 = sum(CD4 == "CD4-"), n2 = sum(CD4 == "CD4+"), .groups = "drop") %>%
    mutate(txt = paste0(panel, "   CD4neg n=", n1, ", CD4pos n=", n2))
  allp <- levels(dv$panel)
  lab <- lab[match(allp[allp %in% lab$panel], lab$panel), ]
  dv$panel_lab <- factor(lab$txt[match(dv$panel, lab$panel)], levels = lab$txt)
  bg <- do.call(rbind, lapply(levels(dv$panel_lab), function(p) transform(atlas, panel_lab = p)))
  bg$panel_lab <- factor(bg$panel_lab, levels = levels(dv$panel_lab))
  p <- ggplot() +
    geom_point(data = bg, aes(UMAP_1, UMAP_2, color = atlas_classification), size = 0.35, alpha = 0.6) +
    scale_color_manual(values = atlas_colors, name = "Atlas\ncell type") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    ggnewscale::new_scale_color() + ggnewscale::new_scale_fill()
  if (v == "3_todas") {
    p <- p + geom_point(data = dv %>% filter(fate == "kept"), aes(UMAP_1, UMAP_2, fill = CD4), shape = 21, color = "black", size = 1.6, stroke = 0.3) +
      geom_point(data = dv %>% filter(fate == "removed"), aes(UMAP_1, UMAP_2), shape = 4, color = "black", size = 1.8, stroke = 0.6)
  } else {
    p <- p + geom_point(data = dv, aes(UMAP_1, UMAP_2, fill = CD4), shape = 21, color = "black", size = 1.6, stroke = 0.3)
  }
  p <- p + scale_fill_manual(values = fill_vals, name = NULL) + guides(fill = guide_legend(override.aes = list(size = 4))) +
    facet_wrap(~ panel_lab, ncol = 2) +
    theme_classic(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(hjust = 0)) +
    labs(title = paste0("Proyeccion sobre el atlas tras el filtro (97): ", v),
         subtitle = if (v == "3_todas") "Circulos: conservadas; cruces negras: eliminadas por el filtro" else NULL,
         x = "UMAP 1", y = "UMAP 2")
  nm <- paste0("UMAP_cleaned", TAG, "_", v)
  ggsave(file.path(OUTDIR_FIG, paste0(nm, ".pdf")), p, width = 11, height = 9, device = cairo_pdf)
  ggsave(file.path(OUTDIR_FIG, paste0(nm, ".png")), p, width = 11, height = 9, dpi = 200)
}
message("\nLISTO: figures_umap_projection/UMAP_cleaned", TAG, "_<vista>.pdf/.png ; TABLE_UMAP_cleaned", TAG, "_counts.csv / _regions.csv")

# =============================================================================
# PROYECCION CONJUNTA: CD4+ en negro + CD4- separadas en Malignant (rojo) / Normal (cian)
#   6_conjunta_limpias   : solo celulas conservadas por el filtro (97)
#   7_conjunta_sin_filtrar: todas (conservadas + eliminadas), para comparar
# Malignant/Normal = celltype_own (scMalignantFinder) de los objetos mapeados; CD4- sin etiqueta se omiten.
# =============================================================================
mal_vals <- c("Malignant" = "#E41A1C", "Normal" = "#00CFCF")
d$malig_lab <- ifelse(d$CD4 == "CD4-" & d$malig %in% names(mal_vals), d$malig, NA)
joint_views <- list("6_conjunta_limpias" = d %>% filter(fate == "kept"), "7_conjunta_sin_filtrar" = d)
jc <- list()
for (v in names(joint_views)) {
  dj <- joint_views[[v]]
  pos <- dj %>% filter(CD4 == "CD4+"); neg <- dj %>% filter(CD4 == "CD4-", !is.na(malig_lab))
  lab <- dj %>% group_by(panel) %>% summarise(np = sum(CD4 == "CD4+"), nm = sum(malig_lab == "Malignant", na.rm = TRUE),
                                              nn = sum(malig_lab == "Normal", na.rm = TRUE), .groups = "drop") %>%
    mutate(txt = paste0(panel, "   CD4pos n=", np, ", CD4neg Malignant n=", nm, ", Normal n=", nn), vista = v)
  jc[[v]] <- lab %>% select(vista, panel, CD4pos = np, CD4neg_Malignant = nm, CD4neg_Normal = nn)
  lab <- lab[order(lab$panel), ]
  pos$panel_lab <- factor(lab$txt[match(pos$panel, lab$panel)], levels = lab$txt)
  neg$panel_lab <- factor(lab$txt[match(neg$panel, lab$panel)], levels = lab$txt)
  bg <- do.call(rbind, lapply(lab$txt, function(p) transform(atlas, panel_lab = p))); bg$panel_lab <- factor(bg$panel_lab, levels = lab$txt)
  p <- ggplot() +
    geom_point(data = bg, aes(UMAP_1, UMAP_2, color = atlas_classification), size = 0.35, alpha = 0.6) +
    scale_color_manual(values = atlas_colors, name = "Atlas\ncell type") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    ggnewscale::new_scale_color() + ggnewscale::new_scale_fill() +
    geom_point(data = pos, aes(UMAP_1, UMAP_2), color = "black", size = 0.8, alpha = 0.85) +
    geom_point(data = neg, aes(UMAP_1, UMAP_2, fill = malig_lab), shape = 21, color = "black", size = 1.6, stroke = 0.3) +
    scale_fill_manual(values = mal_vals, name = "CD4neg") + guides(fill = guide_legend(override.aes = list(size = 4))) +
    facet_wrap(~ panel_lab, ncol = 2) +
    theme_classic(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(hjust = 0)) +
    labs(title = paste0("Proyeccion conjunta sobre el atlas: ", v),
         subtitle = "Puntos negros: CD4+; circulos rojos/cian: CD4- Malignant/Normal", x = "UMAP 1", y = "UMAP 2")
  nm <- paste0("UMAP_cleaned", TAG, "_", v)
  ggsave(file.path(OUTDIR_FIG, paste0(nm, ".pdf")), p, width = 11, height = 9, device = cairo_pdf)
  ggsave(file.path(OUTDIR_FIG, paste0(nm, ".png")), p, width = 11, height = 9, dpi = 200)
}
jc <- bind_rows(jc); print(as.data.frame(jc), row.names = FALSE)
write.csv(jc, file.path(OUTDIR_FIG, paste0("TABLE_UMAP_cleaned", TAG, "_joint_counts.csv")), row.names = FALSE)
message("LISTO (conjunta): figures_umap_projection/UMAP_cleaned", TAG, "_6_conjunta_limpias / _7_conjunta_sin_filtrar .pdf/.png")
