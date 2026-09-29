# =============================================================================
# VOLCANO PLOTS -- mismo grid del script 56, coloreando genes CAF por
# subtipo (Cords et al. 2024), MISMOS colores que el heatmap del script 49
# =============================================================================
# No se recalcula ningun DE -- se reutilizan los 8 .rds ya generados por el
# script 56 (o los que ya existan en DE_results/). Aqui solo cambia el
# color: en vez de Up/Down/NS, los genes que pertenecen a alguna firma CAF
# se colorean por su subtipo (mismo criterio "primer subtipo en que
# aparece" y misma paleta Set2 que en el script 49), y el resto de genes
# quedan en gris de fondo.

library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggnewscale)
library(patchwork)
library(svglite)
library(RColorBrewer)
library(cowplot)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

CUTOFFpadj <- 0.05
CUTOFFfc   <- log2(1.1)
dir.create("figures_volcano", showWarnings = FALSE)

# =============================================================================
# PASO 1: cargar los 8 DE ya calculados (script 56) -- sin recalcular nada
# =============================================================================
de_paths <- c(
  tumor_meta      = "DE_results/scores_combined_niche_meta_vs_nonniche_meta.rds",
  tumor_niche     = "DE_results/scores_combined_niche_meta_vs_niche_nonmeta.rds",
  tumor_nonniche  = "DE_results/scores_combined_nonniche_meta_vs_nonniche_nonmeta.rds",
  tumor_nonmeta   = "DE_results/scores_combined_niche_nonmeta_vs_nonniche_nonmeta.rds",
  immune_meta     = "DE_results/scores_combined_immune_niche_meta_vs_nonniche_meta.rds",
  immune_niche    = "DE_results/scores_combined_immune_niche_meta_vs_niche_nonmeta.rds",
  immune_nonniche = "DE_results/scores_combined_immune_nonniche_meta_vs_nonniche_nonmeta.rds",
  immune_nonmeta  = "DE_results/scores_combined_immune_niche_nonmeta_vs_nonniche_nonmeta.rds"
)
missing <- de_paths[!file.exists(de_paths)]
if (length(missing) > 0) stop("Faltan estos DE (corre el script 56 primero): ", paste(missing, collapse = ", "))
de_list <- lapply(de_paths, readRDS)

# =============================================================================
# PASO 2: firmas CAF (Cords et al. 2024) y colores -- IDENTICAS al script 49
# =============================================================================
caf_sigs <- list(
  "mCAF (matrix)" = c("MMP11","POSTN","CTHRC1","LRRC15","FAP","COL11A1","PDPN","MMP14",
                       "COL1A1","VIM","ACTA2","S100A4","DCN","LUM","VCAN","COL14A1",
                       "FBLN1","FBLN2","LOX","LOXL1","CXCL14","COL6A3","FN1","COL3A1",
                       "SPON2","COL5A1","PDGFRA","INHBA"),
  "tCAF (tumor-like)" = c("NT5E","MME","FAP","PDPN","NDRG1","SLC2A1","TSPAN8"),
  "vCAF (vessel-assoc.)" = c("MCAM","ACTA2","NOTCH3","COL18A1","NR2F2","VEGFA"),
  "dCAF (dividing)" = c("MKI67","TUBA1B"),
  "iCAF (inflammatory)" = c("IL6","IL1B","CD34","PLA2G2A","DPP4","CFD","C3","PI16",
                             "CXCL12","CXCL14","ACTA2","CXCL2","PDGFRA","FAP","VIM",
                             "IGF1","CXCL13","ALDH1A1","CCL19","CCL21","CXCL8","CCL2",
                             "C4B","PTGDS","S100A4","DES"),
  "ifnCAF (interferon-resp.)" = c("CXCL9","CXCL10","CXCL11","IDO1","SLC14A1","NRG1",
                                    "BMP5","STC1","IL32"),
  "rCAF (reticular-like)" = c("CCL19","CCL21","CFD","CXCL14","MMP14","ADH1B","CXCL12",
                               "IL6","NOTCH3","VCAM1","CXCL13","CCL5"),
  "apCAF (antigen-present.)" = c("HLA-DRA","HLA-DQA1","CD74","IGFBP3","CXCL12","RBP1",
                                   "HLA-DPB1","COLEC11","TMEM56","CCL2")
)
subtype_colors <- setNames(RColorBrewer::brewer.pal(8, "Set2"), names(caf_sigs))

# Cada gen se asigna a su PRIMER subtipo (mismo criterio que el script 49,
# para genes compartidos entre varias firmas, p.ej. ACTA2)
gene_to_subtype <- function(gene) {
  hits <- names(caf_sigs)[sapply(caf_sigs, function(s) gene %in% s)]
  if (length(hits) == 0) NA_character_ else hits[1]
}
all_caf_genes <- unique(unlist(caf_sigs))
caf_gene_lookup <- setNames(sapply(all_caf_genes, gene_to_subtype), all_caf_genes)

# =============================================================================
# PASO 2b: genes "core matrisome" (ECM) -- Naba et al., Matrisome Project
# =============================================================================
# IMPORTANTE: no pude leer el contenido de tu imagen del diagrama de
# solapamiento entre bases de datos -- esta es la lista curada mas citada
# para "core matrisome" (colagenos + proteoglicanos + glicoproteinas ECM
# principales; Naba et al. 2011/2016, Matrisome Project), NO la lista
# exacta de tu figura. Si tu diagrama usa un conjunto distinto (p.ej.
# GO:0031012, KEGG ECM-receptor interaction, Reactome ECM organization, o
# la interseccion exacta que muestra tu Venn), sustituye ECM_GENES por esa
# lista y el resto del script funciona igual.
ECM_GENES <- c(
  # Colagenos (representativos de los ~44 genes COL)
  "COL1A1","COL1A2","COL2A1","COL3A1","COL4A1","COL4A2","COL4A3","COL4A4","COL4A5","COL4A6",
  "COL5A1","COL5A2","COL5A3","COL6A1","COL6A2","COL6A3","COL6A5","COL6A6","COL7A1",
  "COL8A1","COL8A2","COL9A1","COL9A2","COL9A3","COL10A1","COL11A1","COL11A2",
  "COL12A1","COL13A1","COL14A1","COL15A1","COL16A1","COL17A1","COL18A1",
  "COL19A1","COL21A1","COL22A1","COL23A1","COL24A1","COL25A1","COL27A1","COL28A1",
  # Proteoglicanos
  "DCN","BGN","LUM","FMOD","OGN","OMD","PRELP","ASPN","ECM2","KERA",
  "VCAN","ACAN","NCAN","BCAN","HSPG2","AGRN","SPOCK1","SPOCK2","SPOCK3",
  "GPC1","GPC2","GPC3","GPC4","GPC5","GPC6","SDC1","SDC2","SDC3","SDC4","SRGN","CSPG4","PODN",
  # Glicoproteinas ECM principales
  "FN1","LAMA1","LAMA2","LAMA3","LAMA4","LAMA5","LAMB1","LAMB2","LAMB3",
  "LAMC1","LAMC2","LAMC3","TNC","TNXB","TNR","SPARC","SPARCL1",
  "THBS1","THBS2","THBS3","THBS4","FBN1","FBN2","FBLN1","FBLN2","FBLN5",
  "EFEMP1","EFEMP2","MFAP2","MFAP4","MFAP5","POSTN","VTN","MATN1","MATN2","MATN3","MATN4",
  "COMP","NID1","NID2","LTBP1","LTBP2","LTBP3","LTBP4","EMILIN1","EMILIN2",
  "ELN","VWF","MGP","SPP1"
)
ECM_GENES <- unique(ECM_GENES)

# =============================================================================
# PASO 3: funcion de volcano -- fondo Up/Down/NS (igual que el script 56),
#         MAS los genes CAF resaltados encima, coloreados por subtipo
# =============================================================================
make_volcano_caf <- function(df, title_text, xlab_text) {
  df <- df %>%
    filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
    mutate(
      neg_log10_padj = -log10(pmax(limma_padj, 1e-300)),
      direction = case_when(
        limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up",
        limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Down",
        TRUE ~ "NS"
      ),
      caf_subtype = caf_gene_lookup[gene],
      is_caf = !is.na(caf_subtype),
      is_ecm = gene %in% ECM_GENES,
      is_sig = limma_padj < CUTOFFpadj & abs(limma_logFC) > CUTOFFfc
    )

  caf_points <- df %>% filter(is_caf)
  caf_labels <- caf_points %>% filter(is_sig)
  ecm_points <- df %>% filter(is_ecm, is_sig)   # solo se resaltan/etiquetan los ECM significativos

  ggplot(df, aes(x = limma_logFC, y = neg_log10_padj)) +
    geom_point(aes(color = direction), size = 0.6, alpha = 0.5) +
    geom_vline(xintercept = c(-CUTOFFfc, CUTOFFfc), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(CUTOFFpadj), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey80"), name = "Direction") +
    ggnewscale::new_scale_fill() +
    geom_point(data = caf_points, aes(fill = caf_subtype), shape = 21, color = "black",
               size = 2.2, stroke = 0.3) +
    geom_point(data = ecm_points, shape = 8, color = "black", size = 2.6, stroke = 0.6) +   # asterisco negro = ECM
    ggrepel::geom_text_repel(data = caf_labels, aes(label = gene), color = "black",
                              size = 2.5, fontface = "italic", max.overlaps = 40, segment.size = 0.2) +
    scale_fill_manual(values = subtype_colors, name = "CAF subtype", drop = FALSE) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "bold"), legend.position = "none") +
    labs(title = title_text, x = xlab_text, y = "-log10(padj)")
}

# =============================================================================
# PASO 4: construir el grid de 8 (2 columnas x 4 filas) + leyenda comun
# =============================================================================
p_tumor_meta     <- make_volcano_caf(de_list$tumor_meta,     "TUMOR -- Metastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")
p_tumor_niche    <- make_volcano_caf(de_list$tumor_niche,    "TUMOR -- Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_tumor_nonniche <- make_volcano_caf(de_list$tumor_nonniche, "TUMOR -- Non Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_tumor_nonmeta  <- make_volcano_caf(de_list$tumor_nonmeta,  "TUMOR -- Nonmetastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")

p_immune_meta     <- make_volcano_caf(de_list$immune_meta,     "IMMUNE -- Metastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")
p_immune_niche    <- make_volcano_caf(de_list$immune_niche,    "IMMUNE -- Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_immune_nonniche <- make_volcano_caf(de_list$immune_nonniche, "IMMUNE -- Non Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_immune_nonmeta  <- make_volcano_caf(de_list$immune_nonmeta,  "IMMUNE -- Nonmetastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")

# Leyenda comun -- se saca de un plot identico pero CON leyenda
p_for_legend <- make_volcano_caf(de_list$tumor_meta, "", "") + theme(legend.position = "right")
legend_grob <- cowplot::get_legend(p_for_legend)

grid_plot <- (p_tumor_meta | p_immune_meta) /
             (p_tumor_niche | p_immune_niche) /
             (p_tumor_nonniche | p_immune_nonniche) /
             (p_tumor_nonmeta | p_immune_nonmeta) +
  plot_annotation(title = "Volcano plots -- genes CAF (Cords et al. 2024) coloreados por subtipo",
                   theme = theme(plot.title = element_text(size = 13, face = "bold")))

grid_with_legend <- grid_plot | wrap_elements(legend_grob)
grid_with_legend <- grid_with_legend + plot_layout(widths = c(20, 3))

save_plot_multi <- function(p, filename_base, width = 13, height = 16, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_plot_multi(grid_with_legend, "figures_volcano/VOLCANO_grid_CAF_colored_by_subtype",
                 width = 13, height = 16)

message("\n============================================================")
message("LISTO:")
message("  figures_volcano/VOLCANO_grid_CAF_colored_by_subtype.pdf/.svg/.tiff")
message("  (reutiliza los 8 DE ya calculados en el script 56, no se recalculo nada)")
message("============================================================")
