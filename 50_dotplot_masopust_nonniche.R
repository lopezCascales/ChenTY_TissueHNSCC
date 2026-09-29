# =============================================================================
# DOTPLOT MASOPUST -- version "Non Niche", reutilizando la tabla del script 22
# =============================================================================
# El script 22 (22_immune_masopust_niche_analysis.R) ya calcula el Wilcoxon
# pairwise entre LAS 4 combinaciones de niche_group (Niche-meta, Niche-
# nonmeta, Nonniche-meta, Nonniche-nonmeta) -- eso son 6 pares posibles,
# pero el script 22 solo generaba dotplot para 2 de ellos (los centrados en
# Niche). Aqui se genera el dotplot equivalente para Nonniche, LEYENDO la
# tabla ya guardada (TABLE_immune_niche_masopust_pvalues.csv) -- no se
# recalcula ningun test.
#
# Requiere haber corrido antes 22_immune_masopust_niche_analysis.R.

library(dplyr)
library(ggplot2)
library(forcats)
library(svglite)

setwd("/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping")

pval_path <- "TABLE_immune_niche_masopust_pvalues.csv"
stopifnot("No se encuentra TABLE_immune_niche_masopust_pvalues.csv -- corre 22_immune_masopust_niche_analysis.R primero" =
            file.exists(pval_path))

pval_table <- read.csv(pval_path, stringsAsFactors = FALSE)

dir.create("figures_immune_niche", showWarnings = FALSE)
save_ggplot_multi <- function(p, filename_base, width = 9, height = 8, dpi = 300) {
  ggsave(paste0(filename_base, ".pdf"), p, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(filename_base, ".svg"), p, width = width, height = height, device = svglite)
  ggsave(paste0(filename_base, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw", device = "tiff")
}

# =============================================================================
# Misma funcion de dotplot que en el script 22 (copiada tal cual, para no
# depender de que ese script siga cargado en el entorno)
# =============================================================================
make_summary_dotplot <- function(pval_table, groupA, groupB, title_suffix) {
  df <- pval_table %>% filter(group_A == groupA, group_B == groupB)
  if (nrow(df) == 0) df <- pval_table %>% filter(group_A == groupB, group_B == groupA) %>%
    mutate(diff_A_minus_B = -diff_A_minus_B,
           tmp = mean_A, mean_A = mean_B, mean_B = tmp)
  df <- df %>%
    mutate(signature = fct_reorder(signature, diff_A_minus_B),
           direction = ifelse(diff_A_minus_B > 0, paste0("Higher_", groupA), paste0("Higher_", groupB)),
           sig = padj < 0.05)

  ggplot(df, aes(x = diff_A_minus_B, y = signature, color = direction,
                 size = -log10(padj + 1e-10), shape = sig)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_point(alpha = 0.85) +
    geom_text(aes(label = sig_stars, x = diff_A_minus_B + ifelse(diff_A_minus_B > 0, 0.005, -0.005)),
              size = 3.5, color = "grey20",
              hjust = ifelse(df$diff_A_minus_B > 0, 0, 1)) +
    scale_size_continuous(range = c(2, 8), name = "-log10(padj)") +
    scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1), name = "padj<0.05") +
    theme_classic(base_size = 11) +
    labs(title = paste0("Masopust signatures -- ", title_suffix),
         subtitle = "Wilcoxon (padj BH global)  |  Size = significancia",
         x = paste0("Diff. module score (", groupA, " - ", groupB, ")"), y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 12),
          legend.position = "right")
}

# =============================================================================
# DOTPLOT -- Nonniche: metastasis vs nonmetastasis (efecto metastasis,
# DENTRO de Nonniche -- equivalente al de Niche del script 22)
# =============================================================================
p_dot_nonniche <- make_summary_dotplot(pval_table, "Nonniche - metastasis", "Nonniche - nonmetastasis",
                                        "efecto metastasis, dentro de Nonniche")
save_ggplot_multi(p_dot_nonniche, "figures_immune_niche/DOTPLOT_nonniche_meta_vs_nonniche_nonmeta",
                   width = 9, height = 8)

# =============================================================================
# DOTPLOT -- efecto niche, DENTRO de nonmetastasis (Niche-nonmeta vs
# Nonniche-nonmeta) -- el "opuesto" del segundo dotplot original del
# script 22 (que era Niche-meta vs Nonniche-meta)
# =============================================================================
p_dot_nichewithin_nonmeta <- make_summary_dotplot(pval_table, "Niche - nonmetastasis", "Nonniche - nonmetastasis",
                                                    "efecto niche, dentro de nonmetastasis")
save_ggplot_multi(p_dot_nichewithin_nonmeta, "figures_immune_niche/DOTPLOT_niche_nonmeta_vs_nonniche_nonmeta",
                   width = 9, height = 8)

message("\n============================================================")
message("LISTO (reutilizando TABLE_immune_niche_masopust_pvalues.csv, sin recalcular):")
message("  figures_immune_niche/DOTPLOT_nonniche_meta_vs_nonniche_nonmeta.*")
message("  figures_immune_niche/DOTPLOT_niche_nonmeta_vs_nonniche_nonmeta.*")
message("============================================================")
