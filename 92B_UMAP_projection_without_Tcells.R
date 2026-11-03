# =============================================================================
# 92_UMAP_projection_without_Tcells.R
# Proyeccion de las celulas Tumor sobre el atlas (Kroehling 2026), en 3 versiones:
#   1_todas      : todas las celulas anotadas como Tumor (como la figura original)
#   2_sin_T      : sin celulas CD3+ ("T cell-like"), quedan tumor + contaminacion CD3-CD4/CD8+
#   3_limpia     : solo CD3-CD4-CD8- ("Tumor cell", script 73)
#   4_limpia_epi : 3 + region de atlas "Epithelial" (script 72)  [si existe la tabla]
# 4 paneles por vista: Niche meta, Niche nonmeta, Nonniche meta, Nonniche nonmeta.
# Fondo = atlas coloreado por atlas_classification (paleta de 62/63); puntos = celulas con borde
# negro y relleno por CD4 (rojo #E41A1C CD4-, cian #00CFCF CD4+), igual que 62/63.
# Salidas: UMAP_proj_<vista>.pdf/.png (relleno CD4), UMAP_proj_malignancy_<vista>.pdf/.png (Malignant vs Normal), TABLE_UMAP_projection_counts.csv,
#          TABLE_UMAP_projection_regions.csv (cuantas celulas caen en cada region del atlas)
# Uso (desde CellTyping):  source("92_UMAP_projection_without_Tcells.R")
# Requiere: TABLE_CD3CD4CD8_per_cell.csv (73), reference_atlas/query_*_mapped.rds y
#           atlas_*_light.rds (60/61)
# =============================================================================
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
filter <- dplyr::filter; select <- dplyr::select; count <- dplyr::count

cls <- read.csv("TABLE_CD3CD4CD8_per_cell.csv", stringsAsFactors = FALSE)
reg_file <- "TABLE_marker_expression_tumor_atlas_region_knn.csv"
cls$atlas_region <- NA_character_
if (file.exists(reg_file)) {
  reg <- read.csv(reg_file, stringsAsFactors = FALSE)
  cls$atlas_region <- reg$atlas_region[match(cls$cell, reg$cell)]
}

# colores del atlas y de los puntos: los mismos de los scripts 62/63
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

# ---- coordenadas de las celulas tumor -------------------------------------------
getxy <- function(path) {
  o <- readRDS(path)
  cells <- rownames(o@meta.data)[o@meta.data$compartment == "Tumor"]
  e <- Embeddings(o, "ref.umap")[cells, 1:2]
  data.frame(cell = cells, UMAP_1 = e[, 1], UMAP_2 = e[, 2], stringsAsFactors = FALSE)
}
xy <- bind_rows(getxy("reference_atlas/query_niche_mapped.rds"), getxy("reference_atlas/query_nonniche_mapped.rds"))
d <- cls %>% inner_join(xy, by = "cell") %>%
  mutate(panel = factor(paste(niche, ifelse(status == "metastasis", "metastasis", "non-metastasis")),
                        levels = c("Niche metastasis", "Niche non-metastasis", "Nonniche metastasis", "Nonniche non-metastasis")),
         CD4 = ifelse(CD4_positive, "CD4+", "CD4-"))
message("celulas cruzadas con coordenadas: ", nrow(d), " de ", nrow(cls))

views <- list(
  "1_todas"      = d,
  "2_sin_T"      = d %>% filter(classification != "T cell-like (CD3+)"),
  "3_limpia"     = d %>% filter(classification == "Tumor cell"),
  "4_limpia_epi" = d %>% filter(classification == "Tumor cell", !is.na(atlas_region), atlas_region == "Epithelial"))
views <- views[sapply(views, nrow) > 0]

cnt <- bind_rows(lapply(names(views), function(v) views[[v]] %>% count(panel, name = "n") %>% mutate(vista = v)))
write.csv(cnt, "TABLE_UMAP_projection_counts.csv", row.names = FALSE)
print(as.data.frame(tidyr::pivot_wider(cnt, names_from = panel, values_from = n, values_fill = 0)), row.names = FALSE)

# a que region del atlas caen (columna atlas_region del script 72, si existe)
if (any(!is.na(d$atlas_region))) {
  rg <- bind_rows(lapply(names(views), function(v) views[[v]] %>% count(panel, atlas_region, name = "n") %>% mutate(vista = v)))
  write.csv(rg, "TABLE_UMAP_projection_regions.csv", row.names = FALSE)
}

# colorear por CD4 (como la figura de referencia) y por Malignant/Normal (scMalignantFinder)
d_has_malig <- "malignancy" %in% names(cls)
fill_defs <- list(CD4 = list(col = "CD4", vals = c("CD4-" = "#E41A1C", "CD4+" = "#00CFCF"), lab = c("CD4neg", "CD4pos"), neg = "CD4-"))
if (d_has_malig) fill_defs$malignancy <- list(col = "malignancy", vals = c("Malignant" = "#E41A1C", "Normal" = "#00CFCF"),
                                              lab = c("Malignant", "Normal"), neg = "Malignant")
for (cv in names(fill_defs)) for (v in names(views)) {
  fd <- fill_defs[[cv]]
  dv <- views[[v]]; dv$fillvar <- dv[[fd$col]]
  dv <- dv[dv$fillvar %in% names(fd$vals), ]
  lab <- dv %>% group_by(panel) %>% summarise(n1 = sum(fillvar == names(fd$vals)[1]), n2 = sum(fillvar == names(fd$vals)[2]), .groups = "drop") %>%
    mutate(txt = paste0(panel, "   ", fd$lab[1], " n=", n1, ", ", fd$lab[2], " n=", n2))
  dv$panel_lab <- factor(lab$txt[match(dv$panel, lab$panel)], levels = lab$txt[order(lab$panel)])
  bg <- do.call(rbind, lapply(levels(dv$panel_lab), function(p) transform(atlas, panel_lab = p)))
  bg$panel_lab <- factor(bg$panel_lab, levels = levels(dv$panel_lab))
  p <- ggplot() +
    geom_point(data = bg, aes(UMAP_1, UMAP_2, color = atlas_classification), size = 0.35, alpha = 0.6) +
    scale_color_manual(values = atlas_colors, name = "Atlas\ncell type") +
    guides(color = guide_legend(override.aes = list(size = 4, alpha = 1))) +
    ggnewscale::new_scale_color() + ggnewscale::new_scale_fill() +
    geom_point(data = dv, aes(UMAP_1, UMAP_2, fill = fillvar), shape = 21, color = "black", size = 1.6, stroke = 0.3) +
    scale_fill_manual(values = fd$vals, name = NULL) +
    guides(fill = guide_legend(override.aes = list(size = 4))) +
    facet_wrap(~ panel_lab, ncol = 2) +
    theme_classic(base_size = 11) + theme(strip.background = element_blank(), strip.text = element_text(hjust = 0)) +
    labs(title = paste0("Proyeccion sobre el atlas: ", v, " (color = ", cv, ")"), x = "UMAP 1", y = "UMAP 2")
  nm <- if (cv == "CD4") paste0("UMAP_proj_", v) else paste0("UMAP_proj_malignancy_", v)
  ggsave(paste0(nm, ".pdf"), p, width = 11, height = 9, device = cairo_pdf)
  ggsave(paste0(nm, ".png"), p, width = 11, height = 9, dpi = 200)
}
message("\nLISTO: UMAP_proj_<vista>.pdf/.png (color CD4), UMAP_proj_malignancy_<vista>.pdf/.png (Malignant vs Normal), TABLE_UMAP_projection_*.csv")
