# =============================================================================
# VOLCANO PLOTS -- mismo grid de 8 (2 columnas x 4 filas), SIN CAFs, solo
# marcando genes de MATRIZ EXTRACELULAR (lista proporcionada por el usuario)
# =============================================================================
# No se recalcula ningun DE -- se reutilizan los 8 .rds ya generados por el
# script 56. La lista de genes ECM viene de ECM_gene_list.txt (union de las
# 2 columnas que pegaste -- "GSEA" y "Human_NCBI_Gene_ID" -- 583 genes
# unicos tras deduplicar).

library(dplyr)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(svglite)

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
# PASO 2: lista de genes ECM (proporcionada por el usuario, 583 genes unicos)
# =============================================================================
ECM_GENES <- readLines("ECM_gene_list.txt")   # ajusta la ruta si guardaste el archivo en otro sitio
ECM_GENES <- unique(trimws(ECM_GENES))
ECM_GENES <- ECM_GENES[ECM_GENES != ""]
message("Genes ECM cargados: ", length(ECM_GENES))

# =============================================================================
# PASO 3: funcion de volcano -- fondo Up/Down/NS, genes ECM resaltados en negro
# =============================================================================
make_volcano_ecm <- function(df, title_text, xlab_text) {
  df <- df %>%
    filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
    mutate(
      neg_log10_padj = -log10(pmax(limma_padj, 1e-300)),
      direction = case_when(
        limma_padj < CUTOFFpadj & limma_logFC >  CUTOFFfc ~ "Up",
        limma_padj < CUTOFFpadj & limma_logFC < -CUTOFFfc ~ "Down",
        TRUE ~ "NS"
      ),
      is_ecm = gene %in% ECM_GENES,
      is_sig = limma_padj < CUTOFFpadj & abs(limma_logFC) > CUTOFFfc
    )

  ecm_points <- df %>% filter(is_ecm)
  ecm_labels <- ecm_points %>% filter(is_sig)   # solo se etiquetan los ECM significativos

  ggplot(df, aes(x = limma_logFC, y = neg_log10_padj)) +
    geom_point(aes(color = direction), size = 0.6, alpha = 0.5) +
    geom_vline(xintercept = c(-CUTOFFfc, CUTOFFfc), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(CUTOFFpadj), linetype = "dashed", color = "grey50", linewidth = 0.3) +
    scale_color_manual(values = c("Up" = "#E41A1C", "Down" = "#377EB8", "NS" = "grey80"), name = "Direction") +
    geom_point(data = ecm_points, shape = 21, fill = "black", color = "black", size = 1.6, stroke = 0.2) +
    ggrepel::geom_text_repel(data = ecm_labels, aes(label = gene), color = "black",
                              size = 2.5, fontface = "italic", max.overlaps = 40, segment.size = 0.2) +
    theme_classic(base_size = 9) +
    theme(plot.title = element_text(size = 9, face = "bold"), legend.position = "none") +
    labs(title = title_text, x = xlab_text, y = "-log10(padj)")
}

# =============================================================================
# PASO 4: construir el grid de 8 (2 columnas x 4 filas)
# =============================================================================
p_tumor_meta     <- make_volcano_ecm(de_list$tumor_meta,     "TUMOR -- Metastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")
p_tumor_niche    <- make_volcano_ecm(de_list$tumor_niche,    "TUMOR -- Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_tumor_nonniche <- make_volcano_ecm(de_list$tumor_nonniche, "TUMOR -- Non Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_tumor_nonmeta  <- make_volcano_ecm(de_list$tumor_nonmeta,  "TUMOR -- Nonmetastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")

p_immune_meta     <- make_volcano_ecm(de_list$immune_meta,     "IMMUNE -- Metastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")
p_immune_niche    <- make_volcano_ecm(de_list$immune_niche,    "IMMUNE -- Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_immune_nonniche <- make_volcano_ecm(de_list$immune_nonniche, "IMMUNE -- Non Niche (Metastasis vs Nonmetastasis)", "logFC (Meta - Nonmeta)")
p_immune_nonmeta  <- make_volcano_ecm(de_list$immune_nonmeta,  "IMMUNE -- Nonmetastasis (Niche vs Nonniche)", "logFC (Niche - Nonniche)")

grid_plot <- (p_tumor_meta | p_immune_meta) /
             (p_tumor_niche | p_immune_niche) /
             (p_tumor_nonniche | p_immune_nonniche) /
             (p_tumor_nonmeta | p_immune_nonmeta) +
  plot_annotation(title = "Volcano plots -- genes de matriz extracelular (ECM) resaltados",
                   theme = theme(plot.title = element_text(size = 13, face = "bold")))

save_plot_multi <- function(p, filename_base, width = 10, height = 16, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}
save_plot_multi(grid_plot, "figures_volcano/VOLCANO_grid_ECM_genes",
                 width = 10, height = 16)

# =============================================================================
# PASO 5: tabla resumen -- cuantos genes ECM aparecen y son significativos
#         en cada una de las 8 comparaciones
# =============================================================================
summary_rows <- lapply(names(de_list), function(nm) {
  df <- de_list[[nm]] %>%
    filter(!is.na(limma_logFC), !is.na(limma_padj)) %>%
    mutate(is_ecm = gene %in% ECM_GENES,
           is_sig = limma_padj < CUTOFFpadj & abs(limma_logFC) > CUTOFFfc)
  data.frame(comparison = nm,
             n_ecm_genes_present = sum(df$is_ecm),
             n_ecm_genes_significant = sum(df$is_ecm & df$is_sig))
})
summary_table <- bind_rows(summary_rows)
write.csv(summary_table, "TABLE_ECM_genes_summary_by_comparison.csv", row.names = FALSE)
message("\nResumen de cobertura ECM por comparacion:")
print(summary_table)

message("\n============================================================")
message("LISTO:")
message("  figures_volcano/VOLCANO_grid_ECM_genes.pdf/.svg/.tiff")
message("  TABLE_ECM_genes_summary_by_comparison.csv")
message("  (reutiliza los 8 DE ya calculados en el script 56, no se recalculo nada)")
message("============================================================")
