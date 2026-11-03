# Pipeline HNSCC scRNA-seq 
# (Tumour + Immune, Niche / Non-niche)

**Author (script analysis):** Maria Teresa Lopez Cascales Chien lab, 2026

> Note on this Markdown version: console outputs are kept in code blocks (monospace keeps the alignment of R tables). Hand-written summary tables are converted to Markdown tables. Very long, uninformative logs (inferCNV PCA gene loadings, `INFO` lines, TRUST4 progress lines, package-attach messages, repeated warnings) have been shortened and marked with `[...]`.

---

## Data and access

```
lopez_cascales@BM-581122AEE16D:/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping$
```

## Computational environment

The packages needed are loaded inside each script.

<details>
<summary><code>sessionInfo()</code></summary>

```
R version 4.3.3 (2024-02-29)
Platform: x86_64-pc-linux-gnu (64-bit)
Running under: Ubuntu 22.04.4 LTS

Matrix products: default
BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0
LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.10.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C
 [3] LC_TIME=nl_NL.UTF-8        LC_COLLATE=en_US.UTF-8
 [5] LC_MONETARY=nl_NL.UTF-8    LC_MESSAGES=en_US.UTF-8
 [7] LC_PAPER=nl_NL.UTF-8       LC_NAME=C
 [9] LC_ADDRESS=C               LC_TELEPHONE=C
[11] LC_MEASUREMENT=nl_NL.UTF-8 LC_IDENTIFICATION=C

time zone: Europe/Amsterdam
tzcode source: system (glibc)

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base

other attached packages:
 [1] vegan_2.7-6         permute_0.9-10      limma_3.58.1
 [4] numbat_1.5.2        Matrix_1.7-0        data.table_1.18.6.1
 [7] svglite_2.2.2       ggplot2_4.0.3       tibble_3.3.1
[10] tidyr_1.3.2         dplyr_1.2.1         Seurat_5.6.0
[13] SeuratObject_5.4.0  sp_2.2-4

loaded via a namespace (and not attached):
  [1] fs_2.1.0                matrixStats_1.5.0       spatstat.sparse_3.2-0
  [4] bitops_1.1-0            httr_1.4.9              RColorBrewer_1.1-3
  [7] doParallel_1.0.17       tools_4.3.3             sctransform_0.4.3
 [10] utf8_1.2.6              R6_2.6.1                lazyeval_0.2.3
 [13] uwot_0.2.5              mgcv_1.9-3              GetoptLong_1.1.1
 [16] withr_3.0.3             gridExtra_2.3.1         parallelDist_0.2.7
 [19] progressr_1.0.0         cli_3.6.6               Biobase_2.62.0
 [22] textshaping_1.0.5       Cairo_1.7-0             spatstat.explore_3.8-3
 [25] fastDummies_1.7.6       scistreer_1.2.1         labeling_0.4.3
 [28] S7_0.2.2                spatstat.data_3.1-9     ggridges_0.5.7
 [31] pbapply_1.7-5           systemfonts_1.3.2       yulab.utils_0.2.5
 [34] R.utils_2.13.0          dichromat_2.0-1         parallelly_1.48.0
 [37] generics_0.1.4          gridGraphics_0.5-1      shape_1.4.6.1
 [40] ica_1.0-3               spatstat.random_3.5-2   dendextend_1.19.1
 [43] S4Vectors_0.40.2        logger_0.4.3            abind_1.4-8
 [46] R.methodsS3_1.8.2       lifecycle_1.0.5         Rtsne_0.17
 [49] grid_4.3.3              promises_1.5.0          crayon_1.5.3
 [52] miniUI_0.1.2            lattice_0.23-1          cowplot_1.2.0
 [55] magick_2.9.1            pillar_1.11.1           ComplexHeatmap_2.18.0
 [58] GenomicRanges_1.54.1    rjson_0.2.23            boot_1.3-32
 [61] future.apply_1.20.2     codetools_0.2-20        fastmatch_1.1-8
 [64] glue_1.8.1              ggfun_0.2.2             spatstat.univar_3.2-0
 [67] vctrs_0.7.3             png_0.1-9               treeio_1.26.0
 [70] spam_2.11-4             Rdpack_2.6.6            gtable_0.3.6
 [73] cachem_1.1.0            hahmmr_1.0.0            rbibutils_2.4.1
 [76] mime_0.13               tidygraph_1.3.1         reformulas_0.4.4
 [79] survival_3.8-12         iterators_1.0.14        statmod_1.5.2
 [82] fitdistrplus_1.2-6      ROCR_1.0-12             nlme_3.1-171
 [85] ggtree_3.10.1           RcppAnnoy_0.0.23        GenomeInfoDb_1.38.8
 [88] irlba_2.4.1             KernSmooth_2.23-27      otel_0.2.0
 [91] colorspace_2.1-4        BiocGenerics_0.48.1     phangorn_2.12.1
 [94] tidyselect_1.2.1        compiler_4.3.3          plotly_4.12.1
 [97] scales_1.4.0            caTools_1.18.4          lmtest_0.9-40
[100] quadprog_1.5-8          rappdirs_0.3.4          stringr_1.6.0
[103] digest_0.6.39           goftest_1.2-3           spatstat.utils_3.2-5
[106] minqa_1.2.8             XVector_0.42.0          RhpcBLASctl_0.23-42
[109] htmltools_0.5.9         pkgconfig_2.0.3         lme4_2.0-6
[112] fastmap_1.2.0           rlang_1.3.0             GlobalOptions_0.1.4
[115] htmlwidgets_1.6.4       shiny_1.14.0            farver_2.1.2
[118] zoo_1.9-1               jsonlite_2.0.0          R.oo_1.27.1
[121] RCurl_1.98-1.20         magrittr_2.0.5          GenomeInfoDbData_1.2.11
[124] ggplotify_0.1.4         dotCall64_1.2           patchwork_1.3.2
[127] Rcpp_1.1.2              ape_5.8-1               ggnewscale_0.5.2
[130] viridis_0.6.5           reticulate_1.47.0       stringi_1.8.9
[133] ggraph_2.2.2            zlibbioc_1.48.2         MASS_7.3-60
[136] plyr_1.8.9              parallel_4.3.3          listenv_1.1.0
[139] ggrepel_0.9.8           deldir_2.0-4            graphlayouts_1.2.5
[142] splines_4.3.3           tensor_1.5.1            circlize_0.4.18
[145] igraph_2.3.4            spatstat.geom_3.8-3     RcppHNSW_0.7.0
[148] reshape2_1.4.5          stats4_4.3.3            RcppParallel_6.2.1
[151] nloptr_2.2.1            foreach_1.5.2           tweenr_2.0.3
[154] httpuv_1.6.17           RANN_2.6.3              purrr_1.2.2
[157] polyclip_1.10-7         future_1.76.0           clue_0.3-68
[160] scattermore_1.2         ggforce_0.5.0           xtable_1.8-8
[163] RSpectra_0.16-2         tidytree_0.4.8          later_1.4.8
[166] viridisLite_0.4.3       ragg_1.5.2              aplot_0.3.2
[169] memoise_2.0.1           IRanges_2.36.0          cluster_2.1.8.3
[172] globals_0.20.0
```

</details>

---

## Workflow and current status

### `00_MASTER_PIPELINE.R`

MASTER INDEX of the complete CellTyping pipeline (HNSCC scRNA-seq, tumour + immune, niche/non-niche, malignant/normal). This script does **not** reproduce the code of each individual script (that would be thousands of lines, and several steps need manual confirmation, e.g. PART 10). Instead it **explains** each stage and calls the actual scripts via `source()`, in the correct order, with dependencies and methodological decisions documented inline.

**How to use it:** it is not meant to be run in one go without supervision. Several parts (marked **[MANUAL]**) require confirming something before continuing (column names, which comparison to use as reference, etc.). Run it step by step, checking the console messages.

```r
setwd('/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping')
```

#### PART 1 — Malignant cell classification

scMalignantFinder (Python, via pixi) classifies each cell in the **tumour** compartment as Malignant or Normal. Result: `scMalignantFinder_prediction` + `malignancy_probability` in the metadata. **1,147 Malignant / 850 Normal** out of 1,997 tumour cells.

```bash
01_export_tumor_counts_for_scMalignantFinder.R   # exports counts to Python
pixi run python 02_run_scMalignantFinder.py      # run separately, in terminal
```

Do NOT re-run here (it already generates `Tumor_scMalignantFinder.h5ad` / `.csv` on disk).

#### PART 2 — Cell typing: tumour and immune

- **Tumour:** SingleR (HPCA + Blueprint). No HNSCC-specific panel exists in Azimuth/CellTypist, so general reference panels are used.
- **Immune:** 4 independent methods (Azimuth, CellTypist, SingleR ×3, and the Masopust classifier with 23 T/NK signatures). Final consensus in `consensus_celltype` (Monocyte14/16/Bcell from the original + Masopust for the rest). `set.seed(1234)` in **all** `AddModuleScore` calls for reproducibility.

```r
source('06_tumor_celltyping_general_and_status_comparison.R')
source('03_immune_annotation_azimuth_celltypist_singleR.R')
source('14_immune_consensus_celltype_merge.R')
```

**[MANUAL]** Script 36 merges both objects with all clustering variables (`group4`, `niche_group`, `niche_status_malig`, `group6`) already calculated. Run it **once** after the above; from then on all later scripts can start directly from `Tumor_FINAL_annotated.rds` / `Immune_FINAL_annotated.rds`.

```r
source('36_consolidate_final_objects.R')
```

#### PART 3 — Niche × status × malignancy framework

Three orthogonal axes structure all later comparisons: **niche** (Niche / Non-niche) × **status** (metastasis / non-metastasis) × **malignancy** (Malignant / Normal, tumour only).

| Grouping variable | Levels | Meaning |
|---|---|---|
| `niche_group` | 4 | niche × status |
| `niche_status_malig` | up to 8 | niche × status × malignancy |
| `group6` | 6 | full niche within Niche; collapsed to niche × status within Nonniche |

There is no dedicated script; it is built inline in each script that needs it.

#### PART 4 — Differential expression (limma + Wilcoxon + LR + LSVC)

Single method reused in all DEs: cell-by-cell **limma** (main) + Wilcoxon (quick) + logistic regression + LSVC (LiblineaR) as cross-validation. BH, padj < 0.05, |log2FC| > log2(1.1). Cached in `DE_results/scores_combined_<comparison>.rds` — never recalculated if the `.rds` exists (`run_or_load()` pattern, scripts 28+).

```r
source('10_differential_expression_5_comparisons.R')   # 5 original comparisons (metastasis, malignancy within tumour)
source('21_DE_niche_comparisons.R')                    # 2 niche comparisons (tumour)
source('28_DE_niche_malignancy_comparisons.R')         # 4 niche × malignancy comparisons (tumour)
# 3 immune comparisons (niche × metastasis) are generated within script 56
```

#### PART 5 — Cell composition and cell typing (method comparison)

Agreement between methods, "true" composition (100 % normalised) by group, grouped heatmaps:

```r
source('07_compare_tumor_vs_immune_composition.R')
source('08_tumor_grouped_heatmap_4groups_by_method.R')
source('11_immune_grouped_heatmap_2groups_by_method.R')
source('12_celltyping_composition_real_by_method.R')
source('13_tumor_celltyping_composition_real_4groups.R')
```

Composition by cell type (Fisher's exact test — more accurate than the proportion test with low counts, decided after comparing both), excluding cell types with < 5 cells in any compared group:

```r
source('31_dotplot_composition_niche_filtered.R')                 # Niche: meta vs non-meta
source('51_dotplot_composition_nonniche_filtered.R')              # Nonniche: meta vs non-meta
source('52_dotplot_composition_niche_vs_nonniche_metastasis.R')
source('53_dotplot_composition_niche_vs_nonniche_nonmetastasis.R')
source('54_barplot_ncells_niche_nonniche.R')                      # raw counts, no test
source('55_violin_celltype_pct_by_patient_wilcoxon.R')            # patient level (Wilcoxon, unit = patient)
```

Masopust modules (T/NK, 23 signatures) by niche — dot plots of score differences (continuous expression, not composition):

```r
source('32_pipeline_completo_masopust_dotplot.R')   # includes 03 + 14 + Niche dot plot
source('50_dotplot_masopust_nonniche.R')            # non-niche version, reuses table from 32
```

#### PART 6 — CAF classification

**[Methodological decision]** Started with the 4-subtype scheme (myCAF / iCAF / apCAF / pan-fibroblast; Öhlund 2017 + Elyada 2019, both pancreatic cancer) and updated to the 8-subtype scheme of Cords, de Souza & Bodenmiller 2024 (*Cancer Cell*), multi-cancer (incl. HNSCC) and spatially informed: **mCAF, tCAF, vCAF, dCAF, iCAF, ifnCAF, rCAF, apCAF**. The 2024 scheme is used in the most recent analyses (49+).

CAF analysis by niche × status (composition + module scores + violins + heatmap), with significance reused from the DE of PART 4:

```r
source('33_CAF_niche_meta_malig_vs_normal.R')
source('34_CAF_niche_nonmeta_malig_vs_normal.R')
source('37_CAF_nonniche_meta_malig_vs_normal.R')
source('38_CAF_nonniche_nonmeta_malig_vs_normal.R')
```

Updated classification (Cords 2024), 8 subtypes, all 8 groups at once, overall Kruskal–Wallis + pairwise Wilcoxon vs reference.

#### PART 7 — Fibroblast composition: statistical evolution

**[Methodological decision — the most important of the pipeline]** Three methods tested in order, each fixing a limitation of the previous one:

| # | Method | Script | Limitation / role |
|---|---|---|---|
| 1 | Cell-by-cell Fisher's exact test | 42 | Pseudo-replication: thousands of cells from the same patient treated as independent |
| 2 | ANOVA at patient level | 44 / 45 | Fixes (1) but treats the design as completely randomised; niche and malignancy are **within-subject** factors |
| 3 | **Linear mixed model** — fixed effects niche × status × malignancy, patient as random effect (≈ split-plot ANOVA) | 46 | **Final, reported result.** (1) and (2) kept only for comparison |

Pairwise contrasts vs reference: `emmeans` "trt.vs.ctrl", **Dunnett correction** (`adjust = "mvt"`), not Benjamini–Hochberg.

```r
source('42_barplot_fibroblast_composition_8groups.R')   # (1) reference
source('43_fibroblast_logistic_regression.R')           # regression variant
source('44_fibroblast_ANOVA_sample_level.R')            # (2) reference
source('45_barplot_fibroblast_by_patient.R')            # (2) bar chart
```

#### PART 8 — Butterfly plots (two crossed logFC axes)

Cross two independent DE comparisons (logFC on X vs logFC on Y) to separate genes responding the same way on both axes from axis-specific ones. Pearson (and Spearman) correlation of overall logFC as summary.

```r
source('35_butterfly_niche_malignancy.R')       # malignancy within Niche: meta vs non-meta
source('40_butterfly_nonniche_malignancy.R')    # same, within Nonniche
source('39_butterfly_4way_niche_malignancy.R')  # the 6 combinations + correlation matrix
source('47_butterfly_styled_niche_nonniche.R')  # shaded regions + top 5 genes, top 200 genes; SHARED axes Niche/Nonniche
source('41_group8_correlation_matrix.R')        # correlation of EXPRESSION PROFILES (not logFC)
```

#### PART 9 — Volcano plots (Tumour × Immune grids, CAF/ECM labelling)

Same threshold as PART 4 (padj < 0.05, |log2FC| > log2(1.1)). Generates the missing immune comparisons.

```r
source('56_volcano_grid_tumor_immune.R')              # 2×4 grid: Tumour/Immune × 4 niche/status comparisons
source('57_volcano_grid_CAF_colored.R')               # + CAF genes coloured by subtype (Cords 2024)
source('58_volcano_grid_ECM_genes.R')                 # + ECM genes labelled (custom list, 583 genes)
source('59_volcano_grid_tumor_niche_malignancy.R')    # 4 tumour niche × malignancy comparisons
```

#### PART 10 — Projection onto an external reference atlas [MANUAL]

Kroehling et al. 2026 (*Commun Med*), integrated HPV-negative HNSCC atlas, 230,000+ cells / 54 patients. Downloaded manually from Zenodo (`202508_HPVnegHNSCCAtlas.rds`, in the root of this folder — the Zenodo API gave intermittent errors; browser download was more reliable).

Method: Seurat `FindTransferAnchors` + `MapQuery` (as in Azimuth, but without a pre-computed Annoy index — built here). The atlas `integrated` assay is an `SCTAssay` (normalisation.method = "SCT"), **not** LogNormalize, although a `NormalizeData.RNA` appears in the history (that was for the RNA assay). The atlas UMAP did not save the model (`return.model = TRUE` not used) — it is recalculated once and cached in `reference_atlas/atlas_with_umap_model.rds`.

**[MANUAL]** Before running the full script, check:
- `ATLAS_ANNOTATION_COL = 'atlas_classification'` (confirmed: 8 harmonised categories — Fibroblasts, B cells, Endothelial, Epithelial, Immune/Myeloid, Mast, Muscle, T cells)
- `NORM_METHOD = 'SCT'` (confirmed)

```r
source('60_reference_mapping_HNSCC_atlas.R')         # separate mapping of Niche and Nonniche (tumour + immune)
source('61_reference_mapping_malignancy_views.R')    # 5 extra views: niche × malignancy (reuses 60)
```

#### Cell–cell interaction — LIANA (CellPhoneDB) across the 4 conditions (niche × metastatic status)

#### Final note — output format for all figures

All scripts export **PDF + SVG + TIFF** (300 dpi, LZW). PDFs use `device = cairo_pdf` (ggsave) or `useDingbats = FALSE` (base `pdf()`, ComplexHeatmap), avoiding badly rendered symbols in Illustrator. All statistical tables underlying each figure are exported as CSV next to the figure for independent verification.

---

## Run log and results

### `46_fibroblast_mixed_ANOVA_repeated_measures.R`

```
Pacientes con MAS de un status distinto (deberia ser 0 si status es entre-sujetos): 0 / 17

N observaciones (paciente x grupo) en el modelo: 58
N pacientes distintos: 17
, ,  = Normal
           nonmetastasis metastasis
  Nonniche             6          8
  Niche                7          7

, ,  = Malignant
           nonmetastasis metastasis
  Nonniche             7          7
  Niche                8          8
```

**Mixed model:** `asin_pct ~ niche * status * malignancy + (1 | sample_id)` — REML criterion −35.7; 58 obs., 17 patients.

| Random effect | Variance | SD |
|---|---|---|
| sample_id (Intercept) | 0.005626 | 0.07501 |
| Residual | 0.016771 | 0.12950 |

**Fixed effects**

| Term | Estimate | SE | df | t | p |
|---|---|---|---|---|---|
| (Intercept) | −0.010736 | 0.060290 | 46.52 | −0.178 | 0.8594 |
| nicheNiche | 0.004357 | 0.072602 | 35.43 | 0.060 | 0.9525 |
| statusmetastasis | 0.023165 | 0.080095 | 45.29 | 0.289 | 0.7737 |
| malignancyMalignant | 0.128357 | 0.072602 | 35.43 | 1.768 | 0.0857 . |
| niche:status | 0.019667 | 0.099114 | 35.36 | 0.198 | 0.8438 |
| niche:malignancy | −0.017162 | 0.098419 | 34.17 | −0.174 | 0.8626 |
| status:malignancy | −0.054465 | 0.099065 | 35.20 | −0.550 | 0.5859 |
| niche:status:malignancy | 0.207540 | 0.137093 | 34.76 | 1.514 | 0.1391 |

**Type III ANOVA (Satterthwaite) ≈ split-plot ANOVA**

| Term | Sum Sq | Mean Sq | NumDF | DenDF | F | p |
|---|---|---|---|---|---|---|
| niche | 0.045893 | 0.045893 | 1 | 37.18 | 2.7364 | 0.1065 |
| status | 0.021708 | 0.021708 | 1 | 12.93 | 1.2943 | 0.2759 |
| **malignancy** | 0.293472 | 0.293472 | 1 | 36.00 | 17.4983 | **0.000176 \*\*\*** |
| niche:status | 0.052885 | 0.052885 | 1 | 37.18 | 3.1533 | 0.0840 . |
| niche:malignancy | 0.026774 | 0.026774 | 1 | 34.76 | 1.5964 | 0.2148 |
| status:malignancy | 0.008550 | 0.008550 | 1 | 36.00 | 0.5098 | 0.4798 |
| niche:status:malignancy | 0.038436 | 0.038436 | 1 | 34.76 | 2.2918 | 0.1391 |

**Contrasts vs reference (Nonniche – nonmetastasis – Normal), Dunnett adjustment (mvt, 7 tests), Kenward–Roger df**

| Contrast | Estimate | SE | df | t | p (adj) | |
|---|---|---|---|---|---|---|
| Niche nonmetastasis Normal | 0.00436 | 0.0728 | 36.75 | 0.060 | 1.0000 | ns |
| Nonniche metastasis Normal | 0.02317 | 0.0805 | 45.83 | 0.288 | 0.9998 | ns |
| Niche metastasis Normal | 0.04719 | 0.0828 | 46.56 | 0.570 | 0.9873 | ns |
| Nonniche nonmetastasis Malignant | 0.12836 | 0.0728 | 36.75 | 1.764 | 0.3306 | ns |
| Niche nonmetastasis Malignant | 0.11555 | 0.0712 | 37.66 | 1.622 | 0.4117 | ns |
| Nonniche metastasis Malignant | 0.09706 | 0.0827 | 46.62 | 1.173 | 0.7184 | ns |
| **Niche metastasis Malignant** | 0.31146 | 0.0804 | 46.03 | 3.874 | **0.0020** | \*\* |

Outputs: `TABLE_fibroblast_mixed_ANOVA_results.csv`, `_variance_components.csv`, `_estimated_means.csv`, `figures_fibroblast_CAF/BARPLOT_fibroblast_mixed_ANOVA_estimates.*`

### `47_butterfly_styled_niche_nonniche.R`

```
Limite de eje compartido (Niche y Non Niche): +/- 1.532
```

Outputs: `TABLE_butterfly_styled_Niche_all_genes.csv` / `top5_general.csv`, `TABLE_butterfly_styled_NonNiche_all_genes.csv` / `top5_general.csv`, `figures_fibroblast_CAF/BUTTERFLY_styled_niche_nonniche_panel.pdf/.svg/.tiff`

### `60_reference_mapping_HNSCC_atlas.R`

Atlas metadata columns: `nCount_RNA, nFeature_RNA, Phase, sRident_Blueprint, sRident_hpcad, dataset, doublet, primary_or_lymph, age, Tstage, Nstage, atlas_classification, integrated_snn_res.0.4, primary_or_lymph.1, originalpaper_classifications, Immune_Classification, Immune_res08, NonImmune_Classification, NonImmune_res07, Compartment, CompartmentUMAP1_Coordinates, CompartmentUMAP2_Coordinates`. Reductions: `pca`, `umap`. Assays: `RNA`, `integrated`; PCA computed on `integrated`.

**`atlas_classification` in the reference atlas**

| Fibroblasts | B cells | Endothelial | Epithelial | Immune/Myeloid | Mast | Muscle | T cells |
|---|---|---|---|---|---|---|---|
| 21,067 | 14,070 | 13,396 | 61,959 | 40,931 | 481 | 230 | 79,881 |

UMAP recalculated with `return.model = TRUE` (232,015 cells, uwot cosine) and cached in `reference_atlas/atlas_with_umap_model.rds`.

**Own cells:** Niche 2,123 (1,029 tumour, 1,094 immune); Non-niche 1,945 (968 tumour, 977 immune). Anchors found: Niche 3,512; Non-niche 3,004.

**Predicted atlas class**

| | B cells | Endothelial | Epithelial | Fibroblasts | Immune/Myeloid | Mast | Muscle | T cells |
|---|---|---|---|---|---|---|---|---|
| Niche | 197 | 60 | 867 | 262 | 507 | 22 | 0 | 208 |
| Non-niche | 198 | 27 | 854 | 119 | 495 | 31 | 1 | 220 |

Outputs: `reference_atlas/query_niche_mapped.rds`, `query_nonniche_mapped.rds`, `TABLE_reference_mapping_*_per_cell.csv / _summary.csv`, `figures_reference_mapping/PROJECTION_*`

### `62_reference_mapping_colored_background.R`

Outputs: `figures_reference_mapping/PROJECTION_colored_background_all4.*`, `PROJECTION_colored_background_malignancy.*`

### `63_reference_mapping_niche_status_malignancy.R`

**Cells per niche × status × compartment**

| Group | Immune | Tumour |
|---|---|---|
| Niche – metastasis | 507 | 497 |
| Niche – nonmetastasis | 587 | 532 |
| Nonniche – metastasis | 459 | 474 |
| Nonniche – nonmetastasis | 518 | 494 |

**Tumour cells per 8 groups**

| Group | n | % of tumour cells |
|---|---|---|
| Niche – metastasis – Malignant | 302 | 15.1 |
| Niche – metastasis – Normal | 195 | 9.8 |
| Niche – nonmetastasis – Malignant | 304 | 15.2 |
| Niche – nonmetastasis – Normal | 228 | 11.4 |
| Nonniche – metastasis – Malignant | 241 | 12.1 |
| Nonniche – metastasis – Normal | 233 | 11.7 |
| Nonniche – nonmetastasis – Malignant | 300 | 15.0 |
| Nonniche – nonmetastasis – Normal | 194 | 9.7 |

Outputs: `TABLE_reference_mapping_niche_status_malignancy_combined.csv`, `TABLE_reference_mapping_tumor_group8_niche_status_malignancy_counts.csv`, `PROJECTION_tumor_niche_status_malignancy.*`, `PROJECTION_immune_niche_status.*`

### `64_integration_projection_liana_masopust.R`

Significant Bcell ↔ Tumour interactions: metastasis = 7, nonmetastasis = 4.

**Tumour cells by atlas region**

| | Niche | Nonniche |
|---|---|---|
| Epithelial (expected) | 412 | 444 |
| Non-epithelial (T/Myeloid/Fibro) | 617 | 524 |

**Wilcoxon (Non-epithelial vs Epithelial), CAF/ECM genes**

| Gene | Mean epithelial | Mean non-epithelial | p | padj |
|---|---|---|---|---|
| COL1A1 | 0.2134 | 0.3405 | 7.45e-02 | 8.52e-02 |
| COL1A2 | 0.0850 | 0.2264 | 1.34e-07 | 2.38e-07 |
| COL3A1 | 0.0723 | 0.1875 | 1.10e-08 | 4.40e-08 |
| FN1 | 0.0334 | 0.1376 | 3.98e-08 | 1.06e-07 |
| ACTA2 | 0.0110 | 0.0897 | 1.49e-07 | 2.38e-07 |
| ITGB1 | 0.1032 | 0.1214 | 8.89e-02 | 8.89e-02 |
| VIM | 0.1973 | 0.8169 | 9.82e-89 | 7.85e-88 |
| PDGFRB | 0.0000 | 0.0077 | 3.98e-03 | 5.31e-03 |

Outputs: `TABLE_liana_Bcell_interactions_meta_vs_nonmeta.csv`, `TABLE_liana_Bcell_Tumor_pairs.csv`, `TABLE_tumor_CAF_ECM_epithelial_vs_nonepithelial_wilcoxon.csv`, `figures_liana/BARPLOT_Bcell_interactions_summary.*`, `figures_liana/DOTPLOT_Bcell_Tumor_pairs.*`, `figures_reference_mapping/VIOLIN_tumor_CAF_ECM_by_atlas_region.*`, `PROJECTION_immune_masopust_celltype.*`

### `65_liana_recompute_atlas_region.R`

```r
pak::pak("saezlab/liana")
```

**`liana_group` distribution (all Niche cells)**

| Group | n | Group | n | Group | n |
|---|---|---|---|---|---|
| Bcell | 115 | MAIT | 55 | T memory | 53 |
| CD4 TFH | 84 | Monocyte14 | 178 | T naive | 8 |
| CD4 TH1 | 55 | Monocyte16 | 51 | TCM | 25 |
| CD4 TH17 | 50 | NK cells | 18 | TEM | 29 |
| CD4 Treg | 44 | NKT | 31 | TEX int | 6 |
| CD8 LLEC | 6 | T activated | 80 | TEX term | 3 |
| CD8 MPEC | 25 | T effector | 9 | TPEX | 27 |
| CD8 SLEC | 22 | gamma delta T | 24 | TRM | 92 |
| TSCM | 4 | **Tumor-Epithelial** | 412 | **Tumor-Nonepithelial** | 617 |

LIANA (CellPhoneDB): meta_niche_atlasRegion 1,004 cells; nonmeta_niche_atlasRegion 1,119 cells. Groups with < 5 cells removed. p-value column: `pvalue`.

**Significant interactions, Tumor-Epithelial vs Tumor-Nonepithelial**

| | meta_niche_atlasRegion | nonmeta_niche_atlasRegion |
|---|---|---|
| Tumor-Epithelial | 2,127 | 902 |
| Tumor-Nonepithelial | 2,261 | 2,268 |

Significant Bcell interactions (updated grouping): 3,223.

Outputs: `liana_results/TABLE_liana_cellphonedb_atlasRegion_combined.csv`, `TABLE_liana_Tumor_epithelial_vs_nonepithelial_pairs.csv`, `TABLE_liana_Bcell_pairs_atlasRegion.csv`, `liana_raw_*_atlasRegion.rds`

### Atlas B cells: fine immune label

```r
unique(atlas_meta$Immune_Classification)
table(atlas_meta$atlas_classification[atlas_meta$atlas_classification == "B cells"],
      atlas_meta$Immune_Classification[atlas_meta$atlas_classification == "B cells"])
```

`Immune_Classification` among atlas cells classified as "B cells" (all other atlas classes are 0):

| B cells | CD16+ Mono | CD8T | cDC | CytotoxicT/NK | Dysfunctional | Mac/Mono/Neut | Macrophages | Mast | Naive | pDC | Plasma | Proliferating | Tcm | Tfh | Treg |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 9,059 | 4 | 112 | 44 | 17 | 38 | 3 | 6 | 15 | 393 | 674 | 3,577 | 3 | 41 | 32 | 52 |

### `67_Bcell_vs_Plasma_fine_atlas_label.R`

**Fine labels in the atlas (n cells)**

| Label | n | Label | n |
|---|---|---|---|
| (no fine label) Epithelial | 61,959 | Treg | 7,749 |
| (no fine label) Fibroblasts | 21,067 | Mac/Mono/Neut | 7,299 |
| Naive | 19,057 | Tcm | 5,926 |
| CytotoxicT/NK | 14,390 | Plasma | 5,074 |
| CD8T | 13,891 | cDC | 4,999 |
| (no fine label) Endothelial | 13,396 | Tfh | 4,676 |
| Dysfunctional | 11,328 | CD16+ Mono | 3,670 |
| B cells | 10,903 | Proliferating | 3,165 |
| CD14+ Mono | 10,300 | pDC | 2,359 |
| Macrophages | 9,323 | Mast | 1,254 |
| | | (no fine label) Muscle | 230 |

**Own Bcells — fine atlas label from the 15 nearest neighbours**

| Niche | Status | Predicted fine label | n | % |
|---|---|---|---|---|
| Niche | metastasis | Plasma | 33 | 55.0 |
| Niche | metastasis | pDC | 9 | 15.0 |
| Niche | metastasis | cDC | 8 | 13.3 |
| Niche | metastasis | B cells | 7 | 11.7 |
| Niche | metastasis | (no fine label) Epithelial | 1 | 1.7 |
| Niche | metastasis | Mac/Mono/Neut | 1 | 1.7 |
| Niche | metastasis | Naive | 1 | 1.7 |
| Niche | nonmetastasis | Plasma | 30 | 54.5 |
| Niche | nonmetastasis | (no fine label) Epithelial | 12 | 21.8 |
| Niche | nonmetastasis | pDC | 7 | 12.7 |
| Niche | nonmetastasis | (no fine label) Fibroblasts | 2 | 3.6 |
| Niche | nonmetastasis | B cells | 2 | 3.6 |
| Niche | nonmetastasis | (no fine label) Endothelial | 1 | 1.8 |
| Niche | nonmetastasis | cDC | 1 | 1.8 |
| Nonniche | metastasis | Plasma | 46 | 59.7 |
| Nonniche | metastasis | cDC | 13 | 16.9 |
| Nonniche | metastasis | pDC | 12 | 15.6 |
| Nonniche | metastasis | (no fine label) Epithelial | 4 | 5.2 |
| Nonniche | metastasis | B cells | 1 | 1.3 |
| Nonniche | metastasis | Mast | 1 | 1.3 |
| Nonniche | nonmetastasis | pDC | 13 | 34.2 |
| Nonniche | nonmetastasis | Plasma | 9 | 23.7 |
| Nonniche | nonmetastasis | cDC | 6 | 15.8 |
| Nonniche | nonmetastasis | (no fine label) Epithelial | 5 | 13.2 |
| Nonniche | nonmetastasis | B cells | 4 | 10.5 |
| Nonniche | nonmetastasis | Mac/Mono/Neut | 1 | 2.6 |

Outputs: `TABLE_immune_cells_atlas_fine_label_knn.csv`, `TABLE_Bcell_atlas_fine_label_by_niche_status.csv`, `TABLE_Bcell_marker_expression_by_atlas_fine_label.csv`, `DOTPLOT_Bcell_markers_by_atlas_fine_label.*`, `PROJECTION_Bcell_zoom_B_vs_Plasma.*`

### `68_reference_mapping_fine_background_umaps.R`

**Background categories (n atlas cells)**

| T/NK | Epithelial | Mono/Macro | Fibroblasts | Endothelial | B cells | Plasma | cDC | pDC | Mast | Muscle |
|---|---|---|---|---|---|---|---|---|---|---|
| 80,182 | 61,959 | 30,592 | 21,067 | 13,396 | 10,903 | 5,074 | 4,999 | 2,359 | 1,254 | 230 |

Own cells per group are identical to script 63. Tumour cells per niche × status × malignancy:

| Group | Malignant | Normal |
|---|---|---|
| Niche – metastasis | 302 | 195 |
| Niche – nonmetastasis | 304 | 228 |
| Nonniche – metastasis | 241 | 233 |
| Nonniche – nonmetastasis | 300 | 194 |

Outputs (`figures_reference_mapping/`): `PROJECTION_fineBG_tumor_4groups`, `_immune_4groups`, `_immune_consensus_celltype_4groups`, `_tumor_plus_immune_4groups` (pdf / svg / tiff)

### `69_marker_dotplots_tumor_immune.R`

**Cells per group**

| Group | n | Group | n | Group | n |
|---|---|---|---|---|---|
| Tumor – Malignant | 1,147 | Immune – CD4 TH1 | 101 | Immune – NK cells | 39 |
| Tumor – Normal | 850 | Immune – T memory | 82 | Immune – gamma delta T | 37 |
| Immune – Monocyte14 | 346 | Immune – CD4 Treg | 75 | Immune – TSCM | 14 |
| Immune – Bcell | 230 | Immune – TEM | 69 | Immune – T effector | 12 |
| Immune – T activated | 156 | Immune – NKT | 64 | Immune – T naive | 10 |
| Immune – CD4 TFH | 151 | Immune – CD8 SLEC | 54 | Immune – CD8 LLEC | 8 |
| Immune – TRM | 150 | Immune – TCM | 53 | Immune – TEX int | 8 |
| Immune – MAIT | 104 | Immune – TPEX | 50 | Immune – TEX term | 8 |
| Immune – CD4 TH17 | 103 | Immune – CD8 MPEC | 45 | | |
| Immune – Monocyte16 | 102 | | | | |

Outputs: `DOTPLOT_markers_tumor_immune.*`, `DOTPLOT_markers_tumor_8groups_vs_Bcell.*`, `TABLE_marker_dotplot_tumor_immune_all_groups.csv`, `TABLE_marker_dotplot_tumor_8groups_vs_Bcell.csv`

### `70_cell_cell_interaction_liana_niche_status.R`

Groups with < 10 cells removed per condition:

| Condition | Groups removed (n) | Cells | Groups kept | median nCount / nFeature |
|---|---|---|---|---|
| Niche_metastasis | CD4 TH17 (8), CD8 LLEC (4), T effector (4), T naive (3), TCM (8), TEX int (3), TEX term (1), TPEX (9) | 964 | 19 | 1050 / 622 |
| Niche_nonmetastasis | CD8 LLEC (2), Fibroblast (7), NK cells (7), T effector (5), T naive (5), TEM (9), TEX int (3), TEX term (2), TSCM (4) | 1075 | 19 | 794 / 447 |
| Nonniche_metastasis | CD4 TH1 (7), CD8 LLEC (1), CD8 MPEC (3), Fibroblast (5), gamma delta T (5), T effector (3), TEX term (3), TPEX (9), TSCM (2) | 895 | 17 | 630 / 363 |
| Nonniche_nonmetastasis | CD8 LLEC (1), Fibroblast (6), gamma delta T (8), NK cells (8), T naive (2), TEX int (2), TEX term (2), TSCM (8) | 975 | 19 | 500 / 271 |

**Significant interactions (p < 0.05)**

| Condition | Tested | Significant | % |
|---|---|---|---|
| Niche_metastasis | 48,785 | 16,807 | 34.5 |
| Niche_nonmetastasis | 40,941 | 13,508 | 33.0 |
| Nonniche_metastasis | 13,037 | 3,750 | 28.8 |
| Nonniche_nonmetastasis | 35,370 | 13,512 | 38.2 |

**Comparisons between conditions (significant pairs)**

| Comparison | Class | Both | Only A | Only B |
|---|---|---|---|---|
| Metastasis: A = Niche, B = Nonniche | Immune–immune only | 783 | 355 | 583 |
| Metastasis: A = Niche, B = Nonniche | Tumour compartment involved | 486 | 218 | 329 |
| Niche: A = metastasis, B = nonmetastasis | Immune–immune only | 1,818 | 940 | 1,827 |
| Niche: A = metastasis, B = nonmetastasis | Tumour compartment involved | 602 | 390 | 442 |
| Nonmetastasis: A = Niche, B = Nonniche | Immune–immune only | 3,070 | 1,513 | 1,830 |
| Nonmetastasis: A = Niche, B = Nonniche | Tumour compartment involved | 923 | 334 | 610 |
| Nonniche: A = metastasis, B = nonmetastasis | Immune–immune only | 682 | 296 | 507 |
| Nonniche: A = metastasis, B = nonmetastasis | Tumour compartment involved | 396 | 188 | 247 |

Outputs: `liana_results_v2/` (5 tables), `figures_liana/LIANA_v2_heatmap_source_target_by_condition.*`, `LIANA_v2_tumor_vs_immune_partners.*`, `LIANA_v2_tumor_Bplasma_pairs.*`, `LIANA_v2_condition_comparison.*`

### `71_liana_families_tumor_immune_pairings.R`

| Set | n groups | Members |
|---|---|---|
| Tumor | 2 | Tumor-Malignant, Tumor-Normal |
| Immune (all) | 19 | Bcell, CD4 TFH, CD4 TH1, CD4 TH17, CD4 Treg, CD8 MPEC, CD8 SLEC, gamma delta T, MAIT, Monocyte14, Monocyte16, NK cells, NKT, T activated, T memory, TCM, TEM, TPEX, TRM |
| T cells | 15 | CD4 TFH, CD4 TH1, CD4 TH17, CD4 Treg, CD8 MPEC, CD8 SLEC, gamma delta T, MAIT, NKT, T activated, T memory, TCM, TEM, TPEX, TRM |
| Plasma/B | 1 | Bcell |
| Monocytes | 2 | Monocyte14, Monocyte16 |
| Fibroblast | 1 | Fibroblast (present only in Niche_metastasis) |

**Most represented gene prefixes in significant tumour ↔ immune pairs**

| Prefix | Genes | Pairs | Prefix | Genes | Pairs |
|---|---|---|---|---|---|
| CD | 42 | 164 | ITGAV | 1 | 25 |
| ITGA | 8 | 159 | LAMB | 3 | 24 |
| COL | 33 | 126 | THBS | 3 | 20 |
| ITGB | 6 | 88 | NOTCH | 4 | 19 |
| HLA | 17 | 52 | TGFB | 2 | 19 |
| SDC | 4 | 48 | APP | 1 | 17 |
| LAMA | 5 | 34 | LAMC | 2 | 17 |
| EGFR | 1 | 32 | FN | 1 | 16 |
| LRP | 5 | 32 | GNAI | 1 | 16 |
| ADAM | 5 | 30 | LGALS | 5 | 16 |
| CALM | 3 | 30 | S | 6 | 16 |
| IL | 14 | 28 | CXCL | 6 | 14 |
| | | | TLR | 3 | 14 |

Figures saved: Tumor_Immune_all, Tumor_T_cells, Tumor_Plasma_B, Tumor_Monocytes, Tumor_Fibroblast, T_cells_Fibroblast. Outputs in `figures_liana/LIANA_families_*` and `liana_results_v2/TABLE_liana_families_*.csv`, `TABLE_liana_tumor_immune_*.csv`.

### `72_marker_expression_tumor_immune_atlas_region.R`

**PART 1 — Niche-metastasis tumour cells (n = 497)**

| Gene | Mean expr | SEM |
|---|---|---|
| CD3E | 0.240 | 0.0322 |
| TRAC | 0.310 | 0.0398 |
| CD3D | 0.186 | 0.0295 |
| KRT14 | 0.129 | 0.0245 |
| KRT5 | 0.252 | 0.0371 |
| PECAM1 | 0.0814 | 0.0187 |
| COL1A2 | 0.678 | 0.0636 |
| COL1A1 | 0.914 | 0.0752 |

PART 2 — Niche-metastasis: tumour n = 497, immune n = 507. PART 3 — tumour cells per niche × status: 497 / 532 / 474 / 494.

**Tumour cells by fine atlas region (all)**

| Epithelial | Mono/Macro/cDC/pDC | Plasma | T cells | Fibroblasts | Mast | Endothelial | B cells |
|---|---|---|---|---|---|---|---|
| 712 | 496 | 273 | 165 | 163 | 91 | 55 | 42 |

**Tumour cells in the 5 requested regions (used in parts 5–6)**

| Region | Niche | Nonniche |
|---|---|---|
| Epithelial | 340 | 372 |
| Fibroblasts | 99 | 64 |
| Mono/Macro/cDC/pDC | 250 | 246 |
| Plasma | 136 | 137 |
| T cells | 104 | 61 |

First run produced violins; the final run produces dot plots (`figures_marker_expression/`): `PART1_niche_meta_tumor_mean_barplot`, `PART2_niche_meta_tumor_vs_immune_dotplot`, `PART3_tumor_4groups_dotplot`, `PART4_tumor_immune_8groups_dotplot`, `PART5_tumor_atlas_region_dotplot`, `PART6a_tumor_8groups_malignancy_dotplot`, `PART6b_tumor_malignancy_immune_dotplot`, `PART6c_tumor_atlas_region_malignancy_dotplot`. All dot plots share the same colour scale (0–3.6).

### `73_tumor_CD3_CD8_reclassification.R`

**Tumour-annotated cells: CD3/CD4/CD8 classification, 4 groups**

| Group | Non-conventional (CD3−, marker+) | T cell-like (CD3+) | Tumour cell | Total | % T cell-like |
|---|---|---|---|---|---|
| Niche – metastasis | 95 | 73 | 329 | 497 | 14.7 |
| Niche – nonmetastasis | 38 | 14 | 480 | 532 | 2.6 |
| Nonniche – metastasis | 53 | 46 | 375 | 474 | 9.7 |
| Nonniche – nonmetastasis | 40 | 19 | 435 | 494 | 3.8 |

**Same, 8 groups (niche × status × malignancy)**

| Group | Non-conventional | T cell-like | Tumour cell | Total | % T cell-like |
|---|---|---|---|---|---|
| Niche – metastasis – Malignant | 58 | 45 | 199 | 302 | 14.9 |
| Niche – metastasis – Normal | 37 | 28 | 130 | 195 | 14.4 |
| Niche – nonmetastasis – Malignant | 22 | 10 | 272 | 304 | 3.3 |
| Niche – nonmetastasis – Normal | 16 | 4 | 208 | 228 | 1.8 |
| Nonniche – metastasis – Malignant | 23 | 29 | 189 | 241 | 12.0 |
| Nonniche – metastasis – Normal | 30 | 17 | 186 | 233 | 7.3 |
| Nonniche – nonmetastasis – Malignant | 15 | 11 | 274 | 300 | 3.7 |
| Nonniche – nonmetastasis – Normal | 25 | 8 | 161 | 194 | 4.1 |

**Overall**

| Classification | n | % |
|---|---|---|
| Non-conventional (CD3−, marker+) | 226 | 11.3 |
| T cell-like (CD3+) | 152 | 7.6 |
| Tumour cell | 1,619 | 81.1 |

**Full biological breakdown**

| Label | n |
|---|---|
| Tumour cell | 1,619 |
| CD4+ non-T (non-conventional) | 203 |
| Double-negative T cell (DNT) | 84 |
| CD4 T cell | 44 |
| CD8 T cell | 19 |
| CD8+ non-T (non-conventional) | 19 |
| Double-positive T cell (DPT, atypical) | 5 |
| CD4+CD8+ non-T (non-conventional) | 4 |

**T-cell subtypes among CD3+ cells, 4 groups**

| Group | CD4 T | CD8 T | DNT |
|---|---|---|---|
| Niche – metastasis | 21 | 9 | 39 |
| Niche – nonmetastasis | 2 | 1 | 10 |
| Nonniche – metastasis | 12 | 8 | 26 |
| Nonniche – nonmetastasis | 9 | 1 | 9 |

**Cross-check: CD3/CD4/CD8 classification vs fine atlas region (script 72)**

| Atlas region | Non-conventional | T cell-like | Tumour cell |
|---|---|---|---|
| B cells | 2 | 1 | 39 |
| Endothelial | 3 | 3 | 49 |
| Epithelial | 20 | 11 | 681 |
| Fibroblasts | 16 | 8 | 139 |
| Mast | 20 | 5 | 66 |
| Mono/Macro/cDC/pDC | 122 | 27 | 347 |
| Plasma | 17 | 11 | 245 |
| **T cells** | 26 | **86** | 53 |

If "T cell-like (CD3+)" concentrates in the "T cells" atlas region, the two independent checks (marker detection and reference-mapping position) agree. "Non-conventional (CD3−, marker+)" cells falling in "Mono/Macro/cDC/pDC" fit low-level CD4 on myeloid cells rather than a T-cell signal.

Outputs: `TABLE_CD3CD4CD8_per_cell.csv`, `_counts_4groups.csv`, `_counts_8groups.csv`, `_detail_4groups.csv`, `_Tcell_subtypes_4groups.csv`, `BARPLOT_CD3CD4CD8_classification_*`, `BARPLOT_Tcell_subtypes_among_CD3pos_4groups.*`, `DOTPLOT_CD3_CD4_CD8_genes_by_group.*`

### `75_DE_cd8Tcells_global_meta_vs_nonmeta.R`

| CD8 T cells (tumour-annotated) | metastasis | nonmetastasis |
|---|---|---|
| Niche | 9 | 1 |
| Nonniche | 8 | 1 |
| **Global** | 17 | 2 |

Warning: some group has < 10 cells. Error:

```
Error in UseMethod(generic = "JoinLayers", object = object) :
  no applicable method for 'JoinLayers' applied to an object of class "c('SCTAssay', 'Assay', 'KeyMixin')"
```

**`TABLE_CD3CD4CD8_detail_8groups.csv`**

| Group | CD4 T | CD4+ non-T | CD4+CD8+ non-T | CD8 T | CD8+ non-T | DNT | DPT | Tumour cell |
|---|---|---|---|---|---|---|---|---|
| Niche – meta – Malignant | 17 | 50 | 1 | 4 | 7 | 20 | 4 | 199 |
| Niche – meta – Normal | 4 | 33 | 0 | 5 | 4 | 19 | 0 | 130 |
| Niche – nonmeta – Malignant | 2 | 19 | 1 | 0 | 2 | 8 | 0 | 272 |
| Niche – nonmeta – Normal | 0 | 14 | 0 | 1 | 2 | 2 | 1 | 208 |
| Nonniche – meta – Malignant | 8 | 20 | 1 | 7 | 2 | 14 | 0 | 189 |
| Nonniche – meta – Normal | 4 | 28 | 1 | 1 | 1 | 12 | 0 | 186 |
| Nonniche – nonmeta – Malignant | 4 | 15 | 0 | 1 | 0 | 6 | 0 | 274 |
| Nonniche – nonmeta – Normal | 5 | 24 | 0 | 0 | 1 | 3 | 0 | 161 |

### `76_DE_CD3_CD4_CD8_global_meta_vs_nonmeta.R`

| Subset | Niche meta / nonmeta | Nonniche meta / nonmeta | Cells meta vs nonmeta | Significant genes | Up meta | Up nonmeta |
|---|---|---|---|---|---|---|
| CD3+ OR CD8+ | 85 / 19 | 51 / 20 | 136 vs 39 | 13 | 2 | 11 |
| CD4+ | 109 / 37 | 62 / 48 | 171 vs 85 | 51 | 4 | 47 |

### `77_DE_CD3_CD4_CD8_global_meta_vs_nonmeta.R`

| Subset | Niche meta / nonmeta | Nonniche meta / nonmeta | Cells meta vs nonmeta | Significant genes | Up meta | Up nonmeta |
|---|---|---|---|---|---|---|
| CD3+ | 73 / 14 | 46 / 19 | 119 vs 33 | 7 | 1 | 6 |
| CD8+ | 25 / 7 | 13 / 2 | 38 vs 9 | 3 | 1 | 2 |
| CD4+ | 109 / 37 | 62 / 48 | 171 vs 85 | 51 | 4 | 47 |

Outputs: `DE_results/scores_combined_{CD3pos,CD8pos,CD4pos}_global_meta_vs_nonmeta.rds/.csv`, `TABLE_DE_*_global_significant.csv`, `figures_volcano/VOLCANO_*_global_meta_vs_nonmeta.*`

### `77_pEMT_validation_lineage_scores_quantification.R`

Score columns available: `malignancy_probability`, `predicted.atlas_subcluster.score`, patient column `orig.ident` — 17 levels found (6 expected; alternative: `batch`).

**Malignant cells in the 4 regions shown:** Epithelial 465, Fibroblasts 147, Mono/Macro/cDC/pDC 247, T cells 96.

| Region | Median malignancy prob. | % below 0.7 | Median mapping score | n |
|---|---|---|---|---|
| Epithelial | 0.932 | 17.0 | 1.000 | 465 |
| Fibroblasts | 0.954 | 7.5 | 1.000 | 147 |
| Mono/Macro/cDC/pDC | 0.758 | 41.3 | 0.904 | 247 |
| T cells | 0.742 | 39.6 | 0.979 | 96 |

Outputs: `TABLE_pEMT_*.csv`, `DOTPLOT_pEMT_lineage_markers_by_region.*`, `VIOLIN_pEMT_malignancy_probability_by_region.*`, `VIOLIN_pEMT_mapping_score_by_region.*`, `BARPLOT_pEMT_quantification_by_cell.*`, `BARPLOT_pEMT_quantification_by_patient.*`

### inferCNV gene order file

```bash
wget https://data.broadinstitute.org/Trinity/CTAT/cnv/hg38_gencode_v27.txt
mkdir -p infercnv_output
cp hg38_gencode_v27.txt infercnv_output/gene_order_file.txt
head -3 infercnv_output/gene_order_file.txt
# DDX11L1  chr1  11869  14409
# WASH7P   chr1  14404  29570
# MIR6859-1 chr1 17369  17436
```

### `78_inferCNV_validation_malignant_atlas_region.R`

First run: biomaRt could not generate the gene order file → downloaded manually (above). Second run: inferCNV completed, but `add_to_seurat` failed (cell names did not match), and the CNV × region × malignancy merge returned 0 cells. Third run (fixed) below.

Setup: Niche – metastasis, 497 tumour cells; reference = 1,352 immune cells (Monocyte14, Monocyte16, Bcell, NKcell, Th17, Th1, Th2, nsCD4, Th1_17, Tfh, nCD4, mTreg, nCD8, nTreg, nsCD8). 24,370 common genes → 22,600 after gene-order filter → 3,244 genes after mean-expression filter (0.1); 1,828 cells. Malignancy from `TABLE_pEMT_cell_metadata_full.csv` (1,147 Malignant / 850 Normal). 493/497 tumour cells with CNV score. Score: `cnv_mean_abs_dev`.

```
[... inferCNV run log (steps 1–22, Leiden subclusters, PCA loadings per reference group) omitted ...]
```

**CNV score by atlas region × malignancy (Niche – metastasis)**

| Region | Malignancy | Median | Mean | n |
|---|---|---|---|---|
| B cells | Malignant | 0.00404 | 0.00590 | 9 |
| B cells | Normal | 0.00368 | 0.00463 | 3 |
| Endothelial | Malignant | 0.00369 | 0.00369 | 2 |
| Endothelial | Normal | 0.00585 | 0.00585 | 2 |
| Epithelial | Malignant | 0.0102 | 0.00998 | 58 |
| Epithelial | Normal | 0.00873 | 0.00810 | 28 |
| Fibroblasts | Malignant | 0.00309 | 0.00373 | 77 |
| Fibroblasts | Normal | 0.00692 | 0.00636 | 5 |
| Mast | Malignant | 0.0114 | 0.00999 | 11 |
| Mast | Normal | 0.0103 | 0.00949 | 17 |
| Mono/Macro/cDC/pDC | Malignant | 0.00556 | 0.00593 | 73 |
| Mono/Macro/cDC/pDC | Normal | 0.00682 | 0.00669 | 60 |
| Plasma | Malignant | 0.00849 | 0.00796 | 16 |
| Plasma | Normal | 0.00412 | 0.00505 | 45 |
| Reference (immune) | Reference | 0.00539 | 0.00602 | 1,335 |
| T cells | Malignant | 0.00376 | 0.00522 | 54 |
| T cells | Normal | 0.00585 | 0.00613 | 33 |

**Malignant cells: CNV burden tests**

| Region | p vs Epithelial-Malignant | padj | p vs immune reference | padj |
|---|---|---|---|---|
| Epithelial | — | — | 6.97e-15 | 4.88e-14 |
| Fibroblasts | 3.29e-18 | 1.98e-17 | 4.11e-08 | 1.44e-07 |
| T cells | 4.24e-10 | 8.47e-10 | 7.92e-02 | 1.11e-01 |
| Mono/Macro/cDC/pDC | 3.79e-10 | 8.47e-10 | 8.57e-01 | 8.57e-01 |
| Plasma | 5.28e-02 | 6.33e-02 | 2.43e-02 | 4.25e-02 |
| B cells | 5.05e-03 | 7.57e-03 | 6.75e-01 | 7.87e-01 |
| Mast | 5.72e-01 | 5.72e-01 | 6.23e-03 | 1.45e-02 |
| Endothelial | NA | NA | NA | NA |

**Fraction of cells above the reference p95 (threshold 0.01237)**

| Region | Malignancy | n | n high | % high | p binom vs 5 % | padj |
|---|---|---|---|---|---|---|
| Mast | Malignant | 11 | 4 | 36.4 | 0.0016 | 0.0157 |
| Epithelial | Malignant | 58 | 9 | 15.5 | 0.0022 | 0.0157 |
| Plasma | Malignant | 16 | 2 | 12.5 | 0.189 | 0.442 |
| B cells | Malignant | 9 | 1 | 11.1 | 0.370 | 0.740 |
| T cells | Malignant | 54 | 3 | 5.6 | 0.511 | 0.894 |
| Mono/Macro/cDC/pDC | Malignant | 73 | 3 | 4.1 | 0.713 | 1.000 |
| Fibroblasts | Malignant | 77 | 1 | 1.3 | 0.981 | 1.000 |
| Endothelial | Malignant | 2 | 0 | 0.0 | NA | NA |
| Mast | Normal | 17 | 3 | 17.6 | 0.050 | 0.235 |
| Epithelial | Normal | 28 | 3 | 10.7 | 0.163 | 0.442 |
| Mono/Macro/cDC/pDC | Normal | 60 | 5 | 8.3 | 0.180 | 0.442 |
| T cells | Normal | 33 | 1 | 3.0 | 0.816 | 1.000 |
| Plasma | Normal | 45 | 1 | 2.2 | 0.901 | 1.000 |
| B cells | Normal | 3 | 0 | 0.0 | 1.000 | 1.000 |
| Endothelial | Normal | 2 | 0 | 0.0 | NA | NA |
| Fibroblasts | Normal | 5 | 0 | 0.0 | 1.000 | 1.000 |

**inferCNV subclusters (ordered by CNV burden)**

| Subcluster | n | Median CNV | % > ref p95 | % Malignant |
|---|---|---|---|---|
| tumor_obs_s11 | 1 | 0.01273 | 100.0 | 0.0 |
| tumor_obs_s13 | 10 | 0.01106 | 40.0 | 50.0 |
| tumor_obs_s10 | 10 | 0.01064 | 30.0 | 70.0 |
| tumor_obs_s12 | 7 | 0.01027 | 42.9 | 14.3 |
| tumor_obs_s1 | 40 | 0.01026 | 20.0 | 92.5 |
| tumor_obs_s7 | 23 | 0.00933 | 8.7 | 43.5 |
| tumor_obs_s2 | 18 | 0.00907 | 0.0 | 55.6 |
| tumor_obs_s9 | 9 | 0.00874 | 22.2 | 66.7 |
| tumor_obs_s14 | 27 | 0.00837 | 3.7 | 55.6 |
| tumor_obs_s8 | 36 | 0.00836 | 5.6 | 58.3 |
| tumor_obs_s6 | 23 | 0.00412 | 0.0 | 13.0 |
| tumor_obs_s4 | 120 | 0.00405 | 4.2 | 53.3 |
| tumor_obs_s5 | 86 | 0.00367 | 3.5 | 53.5 |
| tumor_obs_s3 | 83 | 0.00322 | 2.4 | 90.4 |

**Doublets (scDblFinder) by atlas region × malignancy — all cells with atlas region**

| Region | Malignancy | n | n doublet | % doublet | Median score |
|---|---|---|---|---|---|
| B cells | Malignant | 23 | 0 | 0.0 | 0.532 |
| B cells | Normal | 19 | 0 | 0.0 | 0.518 |
| Endothelial | Malignant | 45 | 4 | 8.9 | 0.616 |
| Endothelial | Normal | 10 | 0 | 0.0 | 0.550 |
| Epithelial | Malignant | 465 | 11 | 2.4 | 0.519 |
| Epithelial | Normal | 247 | 1 | 0.4 | 0.484 |
| Fibroblasts | Malignant | 147 | 9 | 6.1 | 0.570 |
| Fibroblasts | Normal | 16 | 0 | 0.0 | 0.489 |
| Mast | Malignant | 48 | 2 | 4.2 | 0.516 |
| Mast | Normal | 43 | 0 | 0.0 | 0.504 |
| Mono/Macro/cDC/pDC | Malignant | 247 | 13 | 5.3 | 0.562 |
| Mono/Macro/cDC/pDC | Normal | 249 | 15 | 6.0 | 0.579 |
| Plasma | Malignant | 76 | 2 | 2.6 | 0.467 |
| Plasma | Normal | 197 | 5 | 2.5 | 0.526 |
| T cells | Malignant | 96 | 6 | 6.3 | 0.561 |
| T cells | Normal | 69 | 2 | 2.9 | 0.529 |

Warnings (50+): "scDblFinder might not work well with very low numbers of cells" (4×) — samples with few cells; "Some cells have extremely low read counts" (4×); the rest are xgboost deprecation notices. No errors.

### `79_scDblFinder_tumor_immune_merged.R`

24,370 common genes; 1,997 tumour + 2,071 immune cells. **505 / 4,068 cells (12 %) excluded for < 200 UMIs** (tumour 1,997 → 1,732).

**Cells per sample × compartment**

| Sample | Immune | Tumour | Sample | Immune | Tumour |
|---|---|---|---|---|---|
| X167 | 40 | 45 | X214 | 124 | 108 |
| X168 | 52 | 92 | X215 | 115 | 102 |
| X175 | 93 | 74 | X217 | 171 | 167 |
| X176 | 111 | 82 | X218 | 154 | 145 |
| X209 | 137 | 139 | X219 | 110 | 115 |
| X210 | 151 | 153 | X220 | 140 | 139 |
| X211 | 165 | 156 | X221 | 151 | 141 |
| X212 | 105 | 91 | X222 | 157 | 142 |
| X213 | 95 | 106 | | | |

**Agreement between modes (all cells)**

| per_sample \ pooled | doublet | singlet |
|---|---|---|
| doublet | 64 | 83 |
| singlet | 166 | 3,250 |

**Doublets per sample × compartment (per_sample mode)**

| Sample | Immune n | Immune % | Tumour n | Tumour % |
|---|---|---|---|---|
| X167 | 40 | 0.0 | 45 | 4.4 |
| X168 | 52 | 1.9 | 92 | 3.3 |
| X175 | 93 | 4.3 | 74 | 0.0 |
| X176 | 111 | 3.6 | 82 | 1.2 |
| X209 | 110 | 3.6 | 106 | 3.8 |
| X210 | 121 | 3.3 | 116 | 4.3 |
| X211 | 138 | 2.2 | 117 | 3.4 |
| X212 | 101 | 4.0 | 91 | 1.1 |
| X213 | 95 | 5.3 | 98 | 4.1 |
| X214 | 124 | 2.4 | 107 | 2.8 |
| X215 | 108 | 2.8 | 99 | 3.0 |
| X217 | 122 | 2.5 | 127 | 2.4 |
| X218 | 112 | 3.6 | 96 | 2.1 |
| X219 | 73 | 5.5 | 82 | **9.8** |
| X220 | 132 | 1.5 | 123 | 3.3 |
| X221 | 143 | 4.2 | 136 | 0.7 |
| X222 | 156 | **17.3** | 141 | **12.8** |

**Doublets by atlas region × malignancy (tumour cells with region + malignancy: 1,732)**

| Region | Malignancy | n | % per_sample | % pooled | Median score per_sample | Median score pooled |
|---|---|---|---|---|---|---|
| B cells | Malignant | 20 | 0.0 | 10.0 | 0.478 | 0.343 |
| B cells | Normal | 15 | 0.0 | 6.7 | 0.475 | 0.415 |
| Endothelial | Malignant | 43 | 2.3 | 14.0 | 0.561 | 0.381 |
| Endothelial | Normal | 9 | 0.0 | 0.0 | 0.507 | 0.286 |
| Epithelial | Malignant | 430 | 4.7 | 1.6 | 0.493 | 0.213 |
| Epithelial | Normal | 203 | 2.0 | 3.4 | 0.447 | 0.177 |
| Fibroblasts | Malignant | 138 | 6.5 | 13.8 | 0.541 | 0.467 |
| Fibroblasts | Normal | 13 | 0.0 | 15.4 | 0.440 | 0.120 |
| Mast | Malignant | 29 | 10.3 | 3.4 | 0.510 | 0.090 |
| Mast | Normal | 25 | 0.0 | 0.0 | 0.504 | 0.182 |
| Mono/Macro/cDC/pDC | Malignant | 217 | 5.1 | 5.5 | 0.526 | 0.267 |
| Mono/Macro/cDC/pDC | Normal | 212 | 4.2 | 6.6 | 0.547 | 0.314 |
| Plasma | Malignant | 53 | 5.7 | 11.3 | 0.403 | 0.134 |
| Plasma | Normal | 181 | 2.2 | 7.7 | 0.505 | 0.385 |
| T cells | Malignant | 85 | 2.4 | 5.9 | 0.527 | 0.215 |
| T cells | Normal | 59 | 0.0 | 0.0 | 0.502 | 0.217 |

**Baseline (immune cells by type, per_sample)**

| Type | n | % doublet | Median score |
|---|---|---|---|
| NA | 630 | 4.8 | 0.483 |
| Monocyte14 | 335 | 5.7 | 0.534 |
| Bcell | 212 | 8.0 | 0.580 |
| Monocyte16 | 92 | 6.5 | 0.524 |
| nsCD8 | 81 | 4.9 | 0.539 |
| Th1 | 62 | 1.6 | 0.489 |
| nsCD4 | 60 | 1.7 | 0.528 |
| nCD8 | 59 | 0.0 | 0.431 |
| Th2 | 57 | 1.8 | 0.503 |
| mTreg | 53 | 1.9 | 0.504 |
| Th1_17 | 43 | 0.0 | 0.487 |
| nCD4 | 34 | 0.0 | 0.427 |
| Th17 | 32 | 3.1 | 0.458 |
| nTreg | 29 | 0.0 | 0.403 |
| NKcell | 26 | 0.0 | 0.449 |
| Tfh | 26 | 0.0 | 0.450 |

**Tests: Malignant, each region vs Epithelial-Malignant**

| Mode | Region | n | % doublet | % Epithelial | padj Fisher | padj Wilcoxon (score) |
|---|---|---|---|---|---|---|
| per_sample | Fibroblasts | 138 | 6.5 | 4.7 | 0.987 | 2.2e-04 |
| per_sample | T cells | 85 | 2.4 | 4.7 | 0.987 | 0.013 |
| per_sample | Mono/Macro/cDC/pDC | 217 | 5.1 | 4.7 | 0.987 | 6.3e-05 |
| per_sample | Plasma | 53 | 5.7 | 4.7 | 0.987 | 0.014 |
| per_sample | Endothelial | 43 | 2.3 | 4.7 | 0.987 | 3.3e-04 |
| per_sample | B cells | 20 | 0.0 | 4.7 | 1.000 | 0.347 |
| per_sample | Mast | 29 | 10.3 | 4.7 | 0.987 | 0.347 |
| pooled | Fibroblasts | 138 | 13.8 | 1.6 | **7.1e-07** | 1.6e-19 |
| pooled | T cells | 85 | 5.9 | 1.6 | 0.047 | 0.234 |
| pooled | Mono/Macro/cDC/pDC | 217 | 5.5 | 1.6 | 0.020 | 0.025 |
| pooled | Plasma | 53 | 11.3 | 1.6 | 0.0029 | 0.170 |
| pooled | Endothelial | 43 | 14.0 | 1.6 | 0.0015 | 5.1e-07 |
| pooled | B cells | 20 | 10.0 | 1.6 | 0.065 | 0.201 |
| pooled | Mast | 29 | 3.4 | 1.6 | 0.409 | 0.0063 |

Outputs: `TABLE_scDblFinder_v2_*.csv`, `figures_scDblFinder/BARPLOT_scDblFinder_v2_pct_by_region.*`, `BOXPLOT_scDblFinder_v2_score_by_region.*`

#### Interpretation — doublets

This doublet test is inconclusive. Markers and CNVs remain the most robust evidence.

- **Per-sample mode:** no region differs from Epithelial-Malignant (padj ≈ 0.99): Fibroblasts 6.5 %, Mono/Macro 5.1 %, T cells 2.4 % vs 4.7 % Epithelial. But median scores for all groups, including reference immune cells, fall in ~0.4–0.58. A score with no separation means poor discriminatory power with only 85–330 cells per sample. **Uninformative rather than negative.**
- **Pooled mode:** 13.8 % Fibroblasts-Malignant vs 1.6 % Epithelial (padj = 7e-7; Wilcoxon p = 2e-19). Endothelial and Plasma also high (padj ~2e-3); Mono/Macro and T cells marginal (0.02, 0.047). Ambiguous: pooled mode mixes samples and flags any cell intermediate between two clusters — or a distinct population — as a doublet.
- **Marker dot plot is decisive:** a tumour–fibroblast doublet would express both keratins and COL1A1/DCN. In the fibroblast group keratins are virtually absent → not hybrids. Doublets are not the main explanation; this is the weakest of the four lines of evidence.

Points to investigate: X222 is atypical (17 % immune, 13 % tumour doublets); X219 has 9.8 % tumour doublets — possibly overloaded capture.

```r
tum <- read.csv("TABLE_scDblFinder_v2_tumor_x_atlas_region.csv")
with(subset(tum, malignancy == "Malignant"), table(sample, atlas_region))
```

**Malignant cells: sample × atlas region**

| Sample | B cells | Endothelial | Epithelial | Fibroblasts | Mast | Mono/Macro | Plasma | T cells |
|---|---|---|---|---|---|---|---|---|
| X167 | 0 | 0 | 39 | 4 | 0 | 0 | 0 | 0 |
| X168 | 0 | 1 | 45 | 17 | 0 | 2 | 1 | 10 |
| X175 | 0 | 5 | 54 | 0 | 0 | 8 | 0 | 0 |
| X176 | 0 | 3 | 41 | 1 | 0 | 9 | 0 | 1 |
| X209 | 2 | 6 | 3 | 8 | 0 | 24 | 5 | 5 |
| X210 | 1 | 5 | 6 | 4 | 7 | 27 | 4 | 5 |
| X211 | 3 | 4 | 8 | 9 | 5 | 20 | 5 | 3 |
| X212 | 3 | 0 | 2 | 22 | 0 | 13 | 6 | 7 |
| X213 | 2 | 1 | 2 | 19 | 1 | 7 | 5 | 5 |
| X214 | 3 | 0 | 5 | 17 | 0 | 12 | 2 | 5 |
| X215 | 1 | 0 | 2 | 19 | 0 | 10 | 2 | 7 |
| X217 | 2 | 5 | 10 | 5 | 1 | 31 | 2 | 10 |
| X218 | 1 | 2 | 3 | 1 | 14 | 21 | 2 | 14 |
| X219 | 0 | 0 | 3 | 3 | 1 | 27 | 4 | 13 |
| X220 | 1 | 4 | 51 | 3 | 0 | 2 | 5 | 0 |
| X221 | 1 | 6 | 70 | 3 | 0 | 2 | 7 | 0 |
| X222 | 0 | 1 | 86 | 3 | 0 | 2 | 3 | 0 |

The 200-UMI filter excluded 12 % of cells (tumour 1,997 → 1,732). `MIN_COUNTS` can be lowered to check it does not bias results.

**X222 does not explain the pattern.** It contains 86 Epithelial-Malignant cells and only 3 fibroblasts, so its doublets (13 %) are epithelial, not "fibroblastic" — a sample-specific quality issue. Same for X219 (27 Mono/Macro, 3 fibroblasts).

The "Malignant Fibroblasts" cluster is concentrated: **X212, X213, X214, X215 and X168 account for 94 of 138 (68 %)**. With < 10 samples, cell-level p-values (e.g. 1e-7 in pooled mode) are pseudoreplication, and pooled mode conflates region with sample — not citable.

Implication: the Fibroblast/T/Myeloid-Malignant population does not look like a tumour phenotype spread across patients; it comes from a specific set of samples where scMalignantFinder labels almost everything non-epithelial as Malignant. Possible explanations (not distinguishable with these data):

1. Few true tumour cells + high ambient RNA / contamination.
2. Batch effect (sequential samples X209–X219).
3. Classifier issue on this tissue type.

```r
meta <- read.csv("TABLE_pEMT_cell_metadata_full.csv")
meta$cell <- sub("^Tumor_", "", meta$cell)
tum$cell  <- sub("^Tumor_", "", tum$cell)
m <- merge(tum, meta[, c("cell", "niche", "status")], by = "cell")
m$bloque <- ifelse(m$sample %in% paste0("X", c(167,168,175,176,220,221,222)), "A_epitelial", "B_resto")
with(m, table(sample, niche, status))
with(m, table(bloque, atlas_region, malignancy))
```

**Sample × niche × status (tumour cells)**

| Sample | Status | Niche | Nonniche |
|---|---|---|---|
| X167 | metastasis | 45 | 0 |
| X168 | metastasis | 0 | 92 |
| X175 | nonmetastasis | 18 | 56 |
| X176 | nonmetastasis | 82 | 0 |
| X209 | nonmetastasis | 52 | 54 |
| X210 | nonmetastasis | 60 | 56 |
| X211 | nonmetastasis | 60 | 57 |
| X212 | metastasis | 59 | 32 |
| X213 | metastasis | 58 | 40 |
| X214 | metastasis | 56 | 51 |
| X215 | metastasis | 60 | 39 |
| X217 | metastasis | 69 | 58 |
| X218 | metastasis | 51 | 45 |
| X219 | metastasis | 48 | 34 |
| X220 | nonmetastasis | 69 | 54 |
| X221 | nonmetastasis | 65 | 71 |
| X222 | nonmetastasis | 66 | 75 |

**Block × atlas region × malignancy**

| Block | Malignancy | B cells | Endothelial | Epithelial | Fibroblasts | Mast | Mono/Macro | Plasma | T cells |
|---|---|---|---|---|---|---|---|---|---|
| A (epithelial) | Malignant | 2 | 20 | 386 | 31 | 0 | 25 | 16 | 11 |
| B (rest) | Malignant | 18 | 23 | 44 | 107 | 29 | 192 | 37 | 74 |
| A (epithelial) | Normal | 2 | 3 | 140 | 2 | 1 | 15 | 36 | 3 |
| B (rest) | Normal | 13 | 6 | 63 | 11 | 24 | 197 | 145 | 56 |

**The blocks cut across metastasis status.**

- Block B (X209–X219): X209, X210, X211 non-metastatic; X212–X219 metastatic.
- Block A (epithelial): X167, X168 metastatic; X175, X176, X220–X222 non-metastatic.
- X209–X211 have many "Mono/Macro-Malignant" cells (24, 27, 20), like the metastatic samples; X167/X168 (metastatic) are mostly Epithelial-Malignant.

→ "Malignant" cells in non-epithelial regions are a **sample/batch effect, not a metastasis effect**. This must be accounted for in any metastatic vs non-metastatic comparison.

In block B the "Normal" cells are also non-epithelial (63 Epithelial, 197 Mono/Macro, 145 Plasma vs 140 Epithelial in block A): these specimens contain much stroma and immune tissue.

**% of cells classified Malignant, per region**

| Region | Block A | Block B |
|---|---|---|
| Epithelial | 73 % (386/526) | 41 % (44/107) |
| Mono/Macro | 62 % | 49 % |
| Fibroblasts | 94 % (31/33) | 91 % (107/118) |

The **Fibroblasts** group is different: ~91 % of cells in that region (138/151) are "Malignant", in both blocks and in non-metastatic samples. This looks systematic, not sample-dependent contamination: either scMalignantFinder labels all mesenchymal cells Malignant, or there are true mesenchymal tumour cells. Markers (loss of KRT, gain of COL1A1/DCN/LUM) and the inferCNV result for "s3" point to the former — so far verified only in Niche-metastasis.

For Mono/Macro and T cells (~50–60 % Malignant), this fits a noisy classifier on mixed tissue; no biological explanation required.

**Next steps:**

1. Run inferCNV on the other three groups (`GROUP_FILTER`), especially X209–X211 and block A. If Fibroblast-Malignant cells still show no CNVs, the conclusion holds beyond Niche-metastasis.
2. With patient metadata, re-analyse with patient as unit (the 138 Fibroblast-Malignant cells come from 17 samples, 68 % in 5).
3. Numbat with the BAM files for lineage-independent CNV profiles — the cleanest evidence.

### `80_inferCNV_validation_remaining_groups.R`

Tumour cells per group: Niche–meta 497, Niche–nonmeta 532, Nonniche–meta 474, Nonniche–nonmeta 494. Reference: 1,352 immune cells.

```
[... inferCNV run logs for the 3 groups (PCA loadings per reference group, INFO lines) omitted ...]
```

| Group | Genes after filter | Cells | Tumour cells with score |
|---|---|---|---|
| Niche – nonmetastasis | 2,734 | 1,862 | 527 / 532 |
| Nonniche – metastasis | 2,891 | 1,802 | 467 / 474 |
| Nonniche – nonmetastasis | 2,832 | 1,827 | 492 / 494 |

**CNV score by region × malignancy (median / n)**

| Region | Malignancy | Niche–nonmeta | Nonniche–meta | Nonniche–nonmeta |
|---|---|---|---|---|
| B cells | Malignant | 0.00699 / 3 | 0.00774 / 3 | 0.00661 / 8 |
| B cells | Normal | 0.01265 / 1 | 0.00839 / 3 | 0.00467 / 12 |
| Endothelial | Malignant | 0.00270 / 28 | 0.00862 / 9 | 0.00356 / 6 |
| Endothelial | Normal | 0.00582 / 3 | 0.00585 / 1 | 0.00728 / 4 |
| Epithelial | Malignant | 0.00725 / 156 | 0.01009 / 68 | 0.00604 / 182 |
| Epithelial | Normal | 0.00619 / 95 | 0.00794 / 44 | 0.00658 / 76 |
| Fibroblasts | Malignant | 0.00405 / 16 | 0.00427 / 32 | 0.00721 / 22 |
| Fibroblasts | Normal | 0.00490 / 1 | 0.00709 / 6 | 0.00793 / 4 |
| Mast | Malignant | 0.00884 / 12 | 0.00914 / 14 | 0.00596 / 8 |
| Mast | Normal | 0.00563 / 8 | 0.00631 / 10 | 0.00930 / 7 |
| Mono/Macro/cDC/pDC | Malignant | 0.00498 / 58 | 0.00627 / 67 | 0.00378 / 48 |
| Mono/Macro/cDC/pDC | Normal | 0.00524 / 56 | 0.00530 / 77 | 0.00408 / 52 |
| Plasma | Malignant | 0.00704 / 24 | 0.00900 / 18 | 0.00796 / 15 |
| Plasma | Normal | 0.00387 / 49 | 0.00488 / 67 | 0.00459 / 35 |
| Reference (immune) | — | 0.00513 / 1,335 | 0.00488 / 1,335 | 0.00460 / 1,335 |
| T cells | Malignant | 0.00346 / 6 | 0.00325 / 26 | 0.00275 / 10 |
| T cells | Normal | 0.00622 / 11 | 0.00576 / 22 | 0.01007 / 3 |

**Tests (Malignant), padj**

| Region | Niche–nonmeta vs Epi-Mal | vs reference | Nonniche–meta vs Epi-Mal | vs reference | Nonniche–nonmeta vs Epi-Mal | vs reference |
|---|---|---|---|---|---|---|
| Epithelial | — | 1.38e-07 | — | 3.58e-15 | — | 7.21e-06 |
| Endothelial | 3.03e-08 | 1.96e-03 | 0.144 | 0.249 | 0.068 | 0.475 |
| Mono/Macro/cDC/pDC | 2.81e-05 | 0.350 | 4.37e-05 | 0.032 | 3.49e-04 | 0.277 |
| T cells | 0.157 | 0.350 | 4.13e-08 | 0.132 | 0.068 | 0.277 |
| Fibroblasts | 9.34e-04 | 0.350 | 4.99e-06 | 0.813 | 0.862 | 0.237 |
| B cells | 0.795 | 0.350 | 0.504 | 0.258 | 0.862 | 0.475 |
| Plasma | 0.315 | 0.350 | 0.504 | 2.95e-03 | 0.149 | 0.022 |
| Mast | 0.659 | 0.317 | 0.510 | 2.95e-03 | 0.707 | 0.925 |

**Fraction > reference p95, Malignant cells, all 4 groups**

| Region | Niche–meta | Niche–nonmeta | Nonniche–meta | Nonniche–nonmeta |
|---|---|---|---|---|
| B cells | 1/9 (11.1 %) | 0/3 | 0/3 | 1/8 (12.5 %) |
| Endothelial | 0/2 | 0/28 | 0/9 | 0/6 |
| **Epithelial** | 9/58 (15.5 %, padj 0.033) | 8/156 (5.1 %) | 16/68 (23.5 %, padj 1.1e-05) | 7/182 (3.8 %) |
| Fibroblasts | 1/77 (1.3 %) | 0/16 | 3/32 (9.4 %) | 3/22 (13.6 %) |
| Mast | 4/11 (36.4 %, padj 0.031) | 1/12 (8.3 %) | 3/14 (21.4 %) | 0/8 |
| Mono/Macro/cDC/pDC | 3/73 (4.1 %) | 0/58 | 6/67 (9.0 %) | 2/48 (4.2 %) |
| Plasma | 2/16 (12.5 %) | 1/24 (4.2 %) | 5/18 (27.8 %, padj 0.031) | 1/15 (6.7 %) |
| T cells | 3/54 (5.6 %) | 0/6 | 0/26 | 1/10 (10.0 %) |

Normal cells (per group): no region significantly above 5 % except Epithelial-Normal in Nonniche–meta (6/44, 13.6 %, p = 0.022, padj 0.108).

**Subclusters (top by CNV burden)**

| Group | Subcluster | n | Median CNV | % > p95 | % Malignant |
|---|---|---|---|---|---|
| Niche–nonmeta | s13 | 2 | 0.01012 | 50.0 | 100.0 |
| Niche–nonmeta | s10 | 14 | 0.00965 | 21.4 | 71.4 |
| Niche–nonmeta | s4 | 28 | 0.00911 | 7.1 | 92.9 |
| Niche–nonmeta | s3 (largest) | 149 | 0.00309 | 0.7 | 53.0 |
| Nonniche–meta | s12 | 6 | 0.01369 | 83.3 | 66.7 |
| Nonniche–meta | s1 | 38 | 0.01138 | 42.1 | 84.2 |
| Nonniche–meta | s8 | 10 | 0.01087 | 20.0 | 70.0 |
| Nonniche–meta | s6 (largest) | 136 | 0.00370 | 0.7 | 40.4 |
| Nonniche–nonmeta | s13 | 4 | 0.01260 | 50.0 | 25.0 |
| Nonniche–nonmeta | s16 | 2 | 0.01183 | 50.0 | 100.0 |
| Nonniche–nonmeta | s17 | 5 | 0.01161 | 40.0 | 40.0 |
| Nonniche–nonmeta | s1 (largest) | 127 | 0.00318 | 0.0 | 44.1 |

(Full subcluster tables in `TABLE_inferCNV_<grupo>_*.csv`.)

**Sample level (Malignant, samples with ≥ 5 cells in the region)**

| Region | n samples | Median % high | Min | Max |
|---|---|---|---|---|
| Plasma | 5 | 20.0 | 0 | 20.0 |
| Mast | 3 | 16.7 | 0 | 20.0 |
| Epithelial | 11 | 4.7 | 0 | 28.6 |
| Endothelial | 2 | 0.0 | 0 | 0.0 |
| Fibroblasts | 8 | 0.0 | 0 | 40.0 |
| Mono/Macro/cDC/pDC | 11 | 0.0 | 0 | 14.3 |
| T cells | 6 | 0.0 | 0 | 14.3 |

Outputs: `infercnv_output_<grupo>/`, `TABLE_inferCNV_<grupo>_*.csv`, `TABLE_inferCNV_ALLGROUPS_*.csv`, `figures_infercnv/*_<grupo>.*`, `BARPLOT_inferCNV_ALLGROUPS_fraction_high.*`, `HEATMAP_inferCNV_Malignant_sample_x_region.*`

---

## Numbat (haplotype-aware CNV) validation

### `81_numbat_haplotype_CNV_validation.R` — first run

```
Error: No existia numbat_samples.csv. Se ha creado una PLANTILLA: rellena la columna 'bam'
(y opcionalmente 'barcodes') con tus rutas y vuelve a correr el script.
```

→ We need the BAM files split / mapped by cell barcode.

#### Looking for batch / patient columns

```r
md  <- tumor@meta.data          # repeat with immune@meta.data
n_s <- dplyr::n_distinct(md$orig.ident)
grep("batch|plate|run|lane|date|donor|patient|seq|library|chip|flow",
     colnames(md), value = TRUE, ignore.case = TRUE)
cand <- sapply(md, function(x) {
  x <- as.character(x); k <- dplyr::n_distinct(x)
  k > 1 && k < n_s && dplyr::n_distinct(paste(md$orig.ident, x)) == n_s
})
names(cand)[cand]
for (cc in names(cand)[cand]) { cat("\n==", cc, "\n"); print(table(md$orig.ident, md[[cc]])) }
```

Result (tumour and immune): only `batch` and `status`. No patient column groups samples.

| Sample | Status | Tumour cells | Immune cells |
|---|---|---|---|
| X167 | metastasis | 45 | 40 |
| X168 | metastasis | 92 | 52 |
| X175 | nonmetastasis | 74 | 93 |
| X176 | nonmetastasis | 82 | 111 |
| X209 | nonmetastasis | 139 | 137 |
| X210 | nonmetastasis | 153 | 151 |
| X211 | nonmetastasis | 156 | 165 |
| X212 | metastasis | 91 | 105 |
| X213 | metastasis | 106 | 95 |
| X214 | metastasis | 108 | 124 |
| X215 | metastasis | 102 | 115 |
| X217 | metastasis | 167 | 171 |
| X218 | metastasis | 145 | 154 |
| X219 | metastasis | 115 | 110 |
| X220 | nonmetastasis | 139 | 140 |
| X221 | nonmetastasis | 141 | 151 |
| X222 | nonmetastasis | 142 | 157 |

#### BAM files

```
/media/lopez_cascales/DATA2/MAYTE/tissue_TYC/bamfiles/
ERA-MC-s167 ... s222 .Aligned.sortedByCoord.out.bam   (17 files)
```

```bash
cd /media/lopez_cascales/DATA2/MAYTE/tissue_TYC/bamfiles
bash 82_split_bam_by_barcode.sh -b barcodesSORTseq.csv -I   # -I = inspection only
```

samtools 1.13, tag `CB`, 8 threads, 384 barcodes (length 8), direct orientation. All reads carry tags `AS CB GN GX HI NH UB nM`.

| Sample | Distinct barcodes | Match with CSV (direct) | Match (rev-comp) |
|---|---|---|---|
| s167 | 291 | 0.979 | 0.000 |
| s168 | 303 | 0.976 | 0.010 |
| s175 | 363 | 0.969 | 0.002 |
| s176 | 362 | 0.964 | 0.002 |
| s209 | 338 | 0.966 | 0.007 |
| s210 | 327 | 0.972 | 0.000 |
| s211 | 360 | 0.976 | 0.014 |
| s212 | 332 | 0.969 | 0.002 |
| s213 | 354 | 0.975 | 0.003 |
| s214 | 366 | 0.971 | 0.003 |
| s215 | 347 | 0.976 | 0.002 |
| s217 | 316 | 0.979 | 0.037 |
| s218 | 339 | 0.980 | 0.000 |
| s219 | 328 | 0.983 | 0.000 |
| s220 | 379 | 0.959 | 0.008 |
| s221 | 377 | 0.963 | 0.010 |
| s222 | 384 | 0.964 | 0.006 |

Inspection finished: 0 / 17 samples with problems.

#### Cell → barcode map and validation (stages `map`, `validate`)

Excluded (cell names without well): X175 (167 cells), X176 (193 cells). 100 % of included cell names have a recognised well. Map: `TABLE_numbat_cell_barcode_map.csv`.

| Sample | Cells in object | % cells with reads | Spearman reads vs nCount | % top-50 barcodes in object | % reads without barcode |
|---|---|---|---|---|---|
| X167 | 85 | 100 | 0.934 | 100 | 4.1 |
| X212 | 196 | 100 | 0.673 | 98 | 5.8 |
| X222 | 299 | 100 | 0.824 | 100 | 6.8 |

Mapping consistent with the BAMs (rho ≥ 0.3).

#### Reference panels

```bash
# 1000G hg38 phasing panel: https://pklab.med.harvard.edu/teng/data/1000G_hg38.zip  (9.0 GB)
df -h /media/lopez_cascales/DATA2          # needs ~10-12 GB free
mkdir -p /media/lopez_cascales/DATA2/MAYTE/ref_numbat
unzip -o 1000G_hg38.zip -d /media/lopez_cascales/DATA2/MAYTE/ref_numbat
# -> 1000G_hg38/chr{1..22}.genotypes.bcf (+ .csi)

cp genetic_map_hg38_withX.txt.gz \
   genome1K.phase3.SNP_AF5e2.chr1toX.hg38.chr.sorted.vcf.gz \
   genome1K.phase3.SNP_AF5e2.chr1toX.hg38.chr.sorted.vcf.gz.tbi \
   /media/lopez_cascales/DATA2/MAYTE/ref_numbat/
```

`pileup_and_phase.R` (numbat) options: `--paneldir` (BCF panel), `--UMItag` (UB for 10x-like), `--cellTAG` (CB); expects `{paneldir}/chr{chr}.genotypes.bcf`.

#### BAM indexing

```bash
cd /media/lopez_cascales/DATA2/MAYTE/tissue_TYC/bamfiles
samtools index -@ 8 ERA-MC-s167.Aligned.sortedByCoord.out.bam
for s in 168 209 210 211 212 213 214 215 217 218 219 220 221 222; do
  [ -f ERA-MC-s$s.Aligned.sortedByCoord.out.bam.bai ] || \
    samtools index -@ 16 ERA-MC-s$s.Aligned.sortedByCoord.out.bam
done
ls *.bai | wc -l      # 15
```

#### Pileup X167

cellsnp-lite 1.2.4, Eagle, samtools found. Contig `chr1` in both BAM and VCF. Pileup took ~12 min (cellsnp) + phasing (~23 min total).

```bash
D=/media/lopez_cascales/DATA2/MAYTE/numbat_output/X167
tail -n 15 $D/pileup.log
ls -lh $D/pileup $D/phasing
ps aux | grep -E "cellsnp|eagle" | grep -v grep | wc -l   # >0 = still running
```

```r
library(data.table); library(dplyr)
al <- fread("/media/lopez_cascales/DATA2/MAYTE/numbat_output/X167/X167_allele_counts.tsv.gz")
per_cell <- al %>% filter(DP > 0) %>% count(cell, name = "n_snps")
```

```
rows: 29585 | cells: 85
SNPs per cell:  Min 24 | Q1 107 | Median 263 | Mean 348.1 | Q3 534 | Max 1320
cells with >=10 SNPs: 85 / 85 | cells with >=100 SNPs: 65 | total SNPs with DP>=5: 1655
```

#### Numbat X167

```r
Sys.setenv(NUMBAT_SAMPLES = "X167", NUMBAT_STEPS = "numbat,collect")
source("81_numbat_haplotype_CNV_validation.R")
```

Internal reference: Bcell 230 | Myeloid 448 | NK 34 | Tcell 640. 5.4 % of non-zero counts were non-integer → rounded. 85 cells × 24,370 genes.

- **Run 1 (`min_cells = 50`):** 47 normal cells found; iteration 2 → "No clones remain after filtering by size".
- **Run 2 (`min_cells = 20`, `NUMBAT_FORCE = 1`):** 13 CNVs used for phylogeny, 48 normal cells; completed.

| Group | n | Run 1 "tumour" | Run 2 "tumour" | Median SNPs |
|---|---|---|---|---|
| Immune control | 40 | 5 (12.5 %) | 4 (10 %) | 219.5 |
| Malignant – Epithelial | 39 | 32 (82.1 %) | 32 (82.1 %) | 342 |
| Malignant – Fibroblasts | 4 | 0 | 0 | 270.5 |
| Normal – Epithelial | 2 | 1 (50 %) | 1 (50 %) | 417 |

Epithelial-Malignant vs control (run 2): padj = 2.3e-25. Allelic coverage: Immune median 219.5 SNPs/cell, Tumour 312; 100 % of cells ≥ 10 SNPs.

```r
num <- read.csv("TABLE_numbat_per_cell.csv")
subset(num, compartment == "Immune" & tumor_called)[, c("cell","p_cnv","n_snps","region_label")]
```

| Cell | p_cnv | n_snps |
|---|---|---|
| X167_PT_Denseimm_109_metast | 0.99997 | 55 |
| X167_PT_Denseimm_124_metast | 1.00000 | 1320 |
| X167_PT_Denseimm_105_metast | 1.00000 | 701 |
| X167_PT_Denseimm_123_metast | 1.00000 | 162 |

#### Full run (all samples)

```bash
cd path/to/CellTyping
ps aux | grep -E "cellsnp|eagle|81_numbat" | grep -v grep | wc -l   # must be 0
unset NUMBAT_FORCE NUMBAT_SAMPLES NUMBAT_STEPS
NUMBAT_STEPS=pileup,numbat,collect NUMBAT_SAMPLES=ALL nohup Rscript 81_numbat_haplotype_CNV_validation.R > numbat_all.log 2>&1 &

# monitoring
tail -f numbat_all.log
ls numbat_output/*/*_allele_counts.tsv.gz     # pileup done
ls numbat_output/*/clone_post_*.tsv           # numbat done
cat numbat_output/timing_log.csv
ls numbat_output/*/.running 2>/dev/null        # sample in progress
```

Status: pileup 15/15, numbat with `clone_post`: 3/15 (X167, X168 only produced clones).

**Timing (minutes, final runs)**

| Sample | Pileup | Numbat | Sample | Pileup | Numbat |
|---|---|---|---|---|---|
| X167 | 22.65 | 2.08 | X215 | 24.77 | 0.38 |
| X168 | 22.59 | 1.46 | X217 | 32.32 | 0.43 |
| X209 | 26.55 | 0.42 | X218 | 24.67 | 0.46 |
| X210 | 26.83 | 0.47 | X219 | 21.79 | 0.33 |
| X211 | 27.84 | 0.39 | X220 | 23.80 | 0.41 |
| X212 | 24.48 | 0.36 | X221 | 23.56 | 2.45 |
| X213 | 23.17 | 0.35 | X222 | 19.69 | 2.51 |
| X214 | 28.33 | 0.39 | **Total** | | **385.9 min (6.4 h)** |

Example `X209/log.txt`: expression noise low (0.29); "No CNV remains after filtering by LLR in pseudobulks. Consider reducing min_LLR." X221: "No CNV remains after filtering by entropy in single cells. Consider increasing max_entropy."

**Allelic coverage per sample**

```bash
for s in X1* X2*; do echo -n "$s "; zcat $s/${s}_allele_counts.tsv.gz | awk 'NR>1{c[$1]++} END{n=0;t=0;for(k in c){n++;t+=c[k]}; printf "%d celulas, %.0f SNPs/celula\n", n, t/n}'; done
```

| Sample | Cells | SNPs / cell | Sample | Cells | SNPs / cell |
|---|---|---|---|---|---|
| X167 | 85 | 348 | X215 | 217 | 64 |
| X168 | 144 | 190 | X217 | 335 | 59 |
| X209 | 275 | 78 | X218 | 299 | 58 |
| X210 | 304 | 77 | X219 | 223 | 56 |
| X211 | 321 | 76 | X220 | 276 | 45 |
| X212 | 194 | 53 | X221 | 289 | 55 |
| X213 | 199 | 54 | X222 | 296 | 44 |
| X214 | 232 | 69 | | | |

### `84_numbat_annotated_heatmaps.R` — X222

```r
Sys.setenv(HM_SAMPLES = "X222")
source("84_numbat_annotated_heatmaps.R")
```

No `clone_post` (Numbat called no clones) → no native heatmap. Expression heatmap slice composition:

| Slice | Immune (control) | Epithelial Malignant | Epithelial Normal | Other |
|---|---|---|---|---|
| 1 (aberrant, top) | 12 | 19 | 0 | 0 |
| 2 | 109 | 49 | 29 | Fibro-Mal 1, Mono-Mal 2, Plasma-Mal 1, Endo-N 1, Fibro-N 1, Mono-N 3, Plasma-N 2 |
| 3 | 36 | 19 | 9 | Endo-Mal 1, Fibro-Mal 2, Plasma-Mal 2, Plasma-N 1 |

**The 12 immune cells of the aberrant slice**

```r
o <- read.csv("figures_numbat/heatmaps/TABLE_numbat_heatmap_order_X222.csv")
im <- subset(o, compartment == "Immune")
im$tissue   <- sub("^X[0-9]+_(PT|NT)_.*", "\\1", im$cell)
im$plate    <- ifelse(grepl("Spars", im$cell), "Spars", "Dense")
im$well     <- as.integer(sub(".*_([0-9]+)$", "\\1", im$cell))
im$aberrant <- im$heatmap_slice == 1
fisher.test(table(im$tissue, im$aberrant))
```

| | Not aberrant | Aberrant |
|---|---|---|
| NT | 68 | 10 |
| PT | 77 | 2 |
| Dense plate | 68 | 10 |
| Spars plate | 77 | 2 |

Fisher (tissue): p = 0.017, OR = 0.18. Aberrant wells: 27, 43, 44, 90, 92, 94, 133, 138, 139, 186, 317, 332.

```r
FetchData(immune, c("PTPRC","CD3E","LYZ","EPCAM","KRT5","KRT19"), cells = ab, layer = "data")
```

| Cell | PTPRC | CD3E | LYZ | EPCAM | KRT5 | KRT19 |
|---|---|---|---|---|---|---|
| X222_NT_Denseimm_43 | 0 | 0 | 0 | 1.63 | 3.39 | 0 |
| X222_NT_Denseimm_44 | 0 | 0 | 0 | 1.63 | 3.40 | 0 |
| X222_NT_Denseimm_133 | 0 | 0 | 0 | 2.29 | 3.24 | 0 |
| X222_NT_Denseimm_139 | 0 | 0 | 0 | 1.18 | 3.77 | 0 |
| X222_NT_Denseimm_138 | 0 | 0 | 0 | 1.95 | 3.44 | 0 |
| X222_PT_Sparsimm_332 | 0 | 0 | 0 | 1.21 | 2.86 | 0 |
| X222_NT_Denseimm_94 | 0 | 0 | 0 | 0 | 1.78 | 1.78 |
| X222_NT_Denseimm_27 | 0 | 0 | 1.07 | 0 | 2.67 | 1.07 |
| X222_NT_Denseimm_92 | 0 | 0 | 0 | 0 | 3.46 | 0 |
| X222_PT_Sparsimm_317 | 0 | 0 | 0 | 0 | 2.69 | 0 |
| X222_NT_Denseimm_90 | 0 | 0 | 0 | 1.10 | 3.37 | 0 |
| X222_NT_Denseimm_186 | 0 | 0 | 0 | 1.76 | 3.25 | 0 |

PTPRC and CD3E are 0 in all 12; LYZ only residual in one → no immune-lineage signal. KRT5 high in all 12 (1.8–3.8 log-normalised), EPCAM in 8/12.

**These are basal epithelial cells sorted into immune-control wells.** Not Numbat false positives but true positives: cells with a tumour signature (gains 3q, 17, 19) contaminating the control. This explains the ~8 % immune "false positives" in X222; the 10 % in X167 may share this origin. Clustering in neighbouring wells (43–44, 90–92–94, 138–139) and mostly on the Dense plate fits a sorting problem. Permutation test still pending.

**Control correction:** define the control as "immune well without epithelial markers" — a rule that does not use the CNV, so it is not circular.

#### Choosing the epithelial-marker threshold

Lax rule (KRT5 > 1 | KRT19 > 1 | EPCAM > 1) flags far too many wells (e.g. X175 90/93, X176 101/111, X222 91/157) — saved as `TABLE_immune_well_marker_flags_LAXO.csv`. In X222 it flags all 12 aberrant cells but also 79 non-aberrant ones.

Counting detected epithelial genes (KRT5, KRT14, KRT17, KRT15, KRT19, KRT8, KRT18, EPCAM, SFN, S100A2):

| n epithelial genes | X222 immune, not aberrant | X222 immune, aberrant | X222 tumour cells |
|---|---|---|---|
| 0 | 4 | 0 | 1 |
| 1 | 15 | 0 | 11 |
| 2 | 20 | 0 | 22 |
| 3 | 36 | 0 | 36 |
| 4 | 28 | 0 | 20 |
| 5 | 23 | 0 | 15 |
| 6 | 15 | 1 | 9 |
| 7 | 3 | 1 | 14 |
| 8 | 1 | 3 | 7 |
| 9 | 0 | 7 | 7 |

→ Final rule: **`epi_like = n_epi ≥ 8`**, saved to `TABLE_immune_well_marker_flags.csv`.

| Sample | Kept | epi_like | Sample | Kept | epi_like |
|---|---|---|---|---|---|
| X167 | 35 | 5 | X214 | 124 | 0 |
| X168 | 51 | 1 | X215 | 115 | 0 |
| X175 | 89 | 4 | X217 | 171 | 0 |
| X176 | 111 | 0 | X218 | 154 | 0 |
| X209 | 137 | 0 | X219 | 110 | 0 |
| X210 | 151 | 0 | X220 | 136 | 4 |
| X211 | 165 | 0 | X221 | 144 | 7 |
| X212 | 105 | 0 | X222 | 146 | 11 |
| X213 | 95 | 0 | | | |

### `84B_numbat_annotated_heatmaps_origen.R` — all samples

```r
Sys.setenv(HM_SAMPLES = "ALL")
source("84B_numbat_annotated_heatmaps_origen.R")
```

28 / 1,867 immune wells flagged as epithelial-like. Numbat column from `clone_post` (X167, X168), `joint_post` (X221, X222) or none (X209–X220). Full slice compositions in `TABLE_numbat_heatmap_slice_composition.csv`; key samples:

**X167**

| Slice | Immune control | Immune epi-like | Epi-Malignant | Fibro-Malignant | Epi-Normal |
|---|---|---|---|---|---|
| 1 | 35 | 2 | 11 | 4 | 1 |
| 2 | 0 | 1 | 7 | 0 | 1 |
| 3 | 0 | 2 | 21 | 0 | 0 |

**X168**

| Slice | Immune control | Immune epi-like | Epi-Malignant | Non-epithelial Malignant | Epi-Normal | Other Normal |
|---|---|---|---|---|---|---|
| 1 | 1 | 0 | 15 | 0 | 0 | 0 |
| 2 | 0 | 1 | 8 | 0 | 4 | 0 |
| 3 | 50 | 0 | 22 | 31 (Fibro 17, T 10, Mono 2, Plasma 1, Endo 1) | 6 | 6 |

**% cells above the immune-control P95 (same sample) — Epithelial-Malignant and notable rows**

| Sample | Region | Malignancy | n | Median score | % > P95 | padj |
|---|---|---|---|---|---|---|
| X167 | Epithelial | Malignant | 39 | 0.322 | 61.5 | 0.0009 |
| X168 | Epithelial | Malignant | 45 | 0.209 | 40.0 | 0.035 |
| X209 | Epithelial | Malignant | 8 | 0.060 | 25.0 | 0.80 |
| X210 | Epithelial | Malignant | 10 | 0.064 | 10.0 | 0.35 |
| X211 | Epithelial | Malignant | 11 | 0.076 | 27.3 | 0.95 |
| X217 | Epithelial | Malignant | 15 | 0.065 | 0.0 | 0.79 |
| X218 | Epithelial | Malignant | 10 | 0.065 | 0.0 | 0.94 |
| X220 | Epithelial | Malignant | 56 | 0.080 | 12.5 | 0.94 |
| X221 | Epithelial | Malignant | 71 | 0.079 | 12.7 | 0.32 |
| X222 | Epithelial | Malignant | 87 | 0.088 | 21.8 | — |
| X212 | Fibroblasts | Malignant | 22 | 0.162 | 4.5 | 0.018 |
| X213 | Fibroblasts | Malignant | 20 | 0.161 | 10.0 | 0.047 |
| X214 | Fibroblasts | Malignant | 17 | 0.166 | 5.9 | 0.0008 |
| X215 | Fibroblasts | Malignant | 19 | 0.162 | 10.5 | 0.014 |
| X217 | T cells | Malignant | 11 | 0.137 | 9.1 | 0.030 |
| X218 | T cells | Malignant | 18 | 0.147 | 11.1 | 0.034 |
| X221 | Endothelial | Malignant | 6 | 0.168 | 33.3 | 0.029 |

(Full table, ~100 rows, in the 84B output.)

#### Interpretation — Numbat heatmaps

1. **Filtered immune control:** 28 / 1,867 immune wells (1.5 %) contain epithelial markers, all in block A (X167, X168, X220, X221, X222); none in block B. Each aberrant cluster contains the expected epithelial cells.
2. **Block A includes a functional positive control (X167, X168).** Malignant epithelial cells fall into CNV clusters (72 % [28/39] and 51 % [23/45]); non-epithelial cells do not:
   - X167: 0/4 malignant fibroblasts in aberrant clusters — all group with the immune control.
   - X168: 0/31 malignant non-epithelial cells (17 fibroblasts, 10 T cells, 2 Mono/Macro, 1 plasma, 1 endothelial) in aberrant clusters — all in the large cluster with immune cells.
   - X220, X221, X222: 0/18, 0/19, 0/9 in the aberrant cluster, but sensitivity is low (11–22 % of malignant epithelial cells) → little information.
   - If they were tumour cells (same sensitivity as epithelial), P(0/31) in X168 ≈ 2 × 10⁻¹⁰ → in these two samples they are stromal or mislabelled immune cells.

   ⚠️ Heatmap groups come from clustering, not a calibrated call. In X168 a chr1 gain is also visible in the large group, so the separation is approximate. The Numbat column for X168 is not discriminatory (labels almost all cells, incl. immune, as "tumour"); for X168 the heatmap is more trustworthy than the formal call.
3. **Block B (X209–X219): non-informative.** Numbat detected no CNVs and the positive control failed: malignant epithelial cells are indistinguishable from the immune control (p 0.56–0.94 in X209–X211; 0/15 and 0/10 above P95 in X217, X218). Absence of CNVs in fibroblasts, T cells or Mono/Macro "malignant" cells is therefore inconclusive.
4. **The CNV score partly reflects lineage.** Malignant fibroblasts from X212–X215 have median ~0.16 vs ~0.065 for epithelial cells and look significant vs immune (padj 0.0008–0.05), yet only 5–10 % exceed P95 (≈ chance). Malignant T cells from X217/X218 also look significant (padj 0.03), confounded by lineage. A cleaner comparison is Malignant vs Normal within the same region, centred per sample:

```r
sc <- read.csv("TABLE_numbat_expression_cnv_score_per_cell.csv")
imm <- aggregate(cnv_score ~ sample, subset(sc, compartment == "Immune" & !epi_like), median)
names(imm)[2] <- "imm_med"
sc <- merge(sc, imm, by = "sample"); sc$cnv_c <- sc$cnv_score - sc$imm_med
d <- subset(sc, compartment != "Immune" & Malignancy %in% c("Malignant","Normal") & Region != "Epithelial")
d$block <- ifelse(d$sample %in% paste0("X", 209:219), "B", "A")
# Wilcoxon Malignant vs Normal per block x region (>= 5 cells each)
```

| Block | Region | n Mal | n Norm | Median Mal | Median Norm | p |
|---|---|---|---|---|---|---|
| A | B cells | 3 | 2 | −0.015 | −0.006 | NA |
| B | B cells | 20 | 17 | 0.005 | 0.012 | 0.94 |
| A | Endothelial | 12 | 2 | 0.088 | 0.021 | NA |
| B | Endothelial | 25 | 7 | 0.037 | 0.039 | 0.37 |
| A | Fibroblasts | 32 | 2 | 0.033 | −0.002 | NA |
| **B** | **Fibroblasts** | 114 | 14 | 0.043 | −0.020 | **3.5e-06** |
| B | Mast | 48 | 42 | −0.008 | −0.012 | 0.37 |
| A | Mono/Macro/cDC/pDC | 8 | 11 | 0.014 | 0.021 | 0.15 |
| B | Mono/Macro/cDC/pDC | 222 | 234 | 0.005 | 0.003 | 0.30 |
| A | Plasma | 16 | 37 | 0.070 | 0.044 | 0.36 |
| B | Plasma | 60 | 160 | −0.015 | −0.006 | 0.12 |
| A | T cells | 10 | 2 | −0.023 | −0.025 | NA |
| **B** | **T cells** | 85 | 66 | 0.044 | 0.006 | **0.0011** |

Malignant fibroblasts and T cells deviate more from the immune reference than their normal counterparts; Mono/Macro (largest region, 222 vs 234) shows no difference.

### `81` — collect step (all samples)

```r
Sys.setenv(NUMBAT_SAMPLES = "ALL", NUMBAT_STEPS = "collect")
source("81_numbat_haplotype_CNV_validation.R")
```

X209–X222 skipped (no `clone_post`). Epithelial-like control wells excluded: 6/92. Immune control called "tumour": 45/86 (52.3 %) — driven by X168.

| Region | Malignancy | n | % "tumour" | Median p_cnv | Median SNPs | padj vs control |
|---|---|---|---|---|---|---|
| Immune (control) | Control | 86 | 52.3 | 0.53 | 132 | — |
| Immune well, epithelial-like | Control | 6 | 66.7 | 0.99 | 700 | 0.45 |
| Endothelial | Malignant | 1 | 100 | 0.75 | 35 | NA |
| Plasma | Malignant | 1 | 100 | 1.00 | 325 | NA |
| T cells | Malignant | 10 | 100 | 0.85 | 87 | 0.0054 |
| Epithelial | Malignant | 84 | 91.7 | 1.00 | 244.5 | 4.3e-14 |
| Fibroblasts | Malignant | 21 | 81.0 | 0.73 | 238 | 0.012 |
| Mono/Macro/cDC/pDC | Malignant | 2 | 50 | 0.56 | 123.5 | NA |
| Mono/Macro/cDC/pDC | Normal | 1 | 100 | 0.69 | 234 | NA |
| Plasma | Normal | 3 | 100 | 1.00 | 252 | 0.20 |
| Epithelial | Normal | 12 | 91.7 | 0.99 | 137.5 | 0.012 |
| T cells | Normal | 2 | 50 | 0.62 | 82.5 | NA |

| Sample | Compartment | Cells | Median SNPs / cell | % ≥ 10 SNPs |
|---|---|---|---|---|
| X167 | Immune | 40 | 219.5 | 100 |
| X167 | Tumour | 45 | 312 | 100 |
| X168 | Immune | 52 | 115.5 | 96.2 |
| X168 | Tumour | 92 | 137 | 100 |

### `85_blockB_checks.R`

Three steps: (1) Numbat immune control per sample + % tumour per region + clone composition; (2) block B paired Malignant vs Normal per sample (fibroblasts, T cells) to remove pseudoreplication; (3) ambient epithelial RNA in those cells and its correlation with the CNV score.

**(1) Immune control called "tumour"**

| Sample | n control | n "tumour" | % |
|---|---|---|---|
| X167 | 35 | 1 | 2.9 |
| X168 | 51 | 44 | **86.3** |

**(1b) % "tumour" per sample × region × malignancy**

| Sample | Region | Malignancy | n | % tumour |
|---|---|---|---|---|
| X167 | Epithelial | Malignant | 39 | 82.1 |
| X167 | Epithelial | Normal | 2 | 50.0 |
| X167 | Fibroblasts | Malignant | 4 | 0.0 |
| X168 | Endothelial | Malignant | 1 | 100 |
| X168 | Epithelial | Malignant | 45 | 100 |
| X168 | Epithelial | Normal | 10 | 100 |
| X168 | Fibroblasts | Malignant | 17 | 100 |
| X168 | Mono/Macro/cDC/pDC | Malignant | 2 | 50 |
| X168 | Mono/Macro/cDC/pDC | Normal | 1 | 100 |
| X168 | Plasma | Malignant | 1 | 100 |
| X168 | Plasma | Normal | 3 | 100 |
| X168 | T cells | Malignant | 10 | 100 |
| X168 | T cells | Normal | 2 | 50 |

**(1c) Numbat clones**

| Sample | Clone | Immune control | Other |
|---|---|---|---|
| X167 | 1 | 34 | 14 |
| X167 | 2 | 1 | 36 |
| X168 | 1 | 7 | 2 |
| X168 | 2 | 44 | 91 |

→ Decide whether to re-run X168 with `min_cells = 50` (Numbat default, likely more specific) or exclude its formal call.

**(2) Block B, per-sample median score (≥ 3 cells per group)**

| Sample | Region | Malignant | Normal |
|---|---|---|---|
| X209 | T cells | 0.0508 | −0.0137 |
| X211 | T cells | 0.0809 | 0.0271 |
| X212 | T cells | 0.0067 | −0.0050 |
| X213 | T cells | 0.0171 | −0.0426 |
| X214 | Fibroblasts | 0.0520 | −0.0016 |
| X214 | T cells | 0.0031 | −0.0001 |
| X215 | T cells | 0.0004 | −0.0075 |
| X217 | T cells | 0.0679 | 0.0564 |
| X218 | T cells | 0.0736 | 0.0394 |
| X219 | T cells | 0.0609 | 0.0404 |

T cells: 9 samples, Malignant > Normal in 9/9, paired Wilcoxon p = 0.0039. Fibroblasts: 1 sample only.

**(3) Ambient epithelial RNA (279/279 cells crossed)**

| Region | Malignancy | n | Median n_epi | Median cnv_c |
|---|---|---|---|---|
| Fibroblasts | Malignant | 114 | 0 | 0.043 |
| Fibroblasts | Normal | 14 | 0 | −0.020 |
| T cells | Malignant | 85 | 0 | 0.044 |
| T cells | Normal | 66 | 0 | 0.006 |

n_epi Malignant vs Normal: Fibroblasts p = 0.080; T cells p = 0.776. Spearman n_epi vs CNV score: rho = 0.308, p = 1.5e-07.

**Interpretation:** ambient epithelial RNA does not distinguish Malignant from Normal (median n_epi = 0 in all four groups), so "labelling by contamination" does not explain the difference. The overall correlation mixes fibroblasts and T cells (region effect). The consistent difference in malignant T cells (9/9) remains unexplained; options: real CNV in a subpopulation, cell quality (UMIs, genes), or a global non-CNV profile shift. Key test: the pattern across chromosome arms (a tumour CNV is arm-specific and varies between samples — e.g. HNSCC 3q gain, 8p/9p loss; a technical/state effect shifts all arms similarly).

### `86_blockB_arm_profile.R`

For each block-B cell: mean relative expression per chromosome arm (Numbat matrices), minus the immune-control median of the same sample; Malignant vs Normal arm by arm and sample by sample; plus nCount / nFeature / percent.mt. 2,609 cells, 39 arms.

**Global vs arm-specific shift (Malignant − Normal)**

| Region | Arms | Global shift | SD across arms | Arms positive |
|---|---|---|---|---|
| Fibroblasts | 39 | 0.0024 | 0.0538 | 22 |
| Mono/Macro/cDC/pDC | 39 | 0.0008 | 0.0071 | 22 |
| T cells | 39 | −0.0015 | 0.0157 | 19 |

**Top arms by |difference|**

| Region | Arm | n samples | Mean diff | % samples positive |
|---|---|---|---|---|
| Fibroblasts | 18p | 1 | 0.164 | 100 |
| Fibroblasts | 4p | 1 | −0.134 | 0 |
| Fibroblasts | 22q | 1 | −0.082 | 0 |
| Fibroblasts | 11p | 1 | 0.079 | 100 |
| Mono/Macro | 18p | 10 | 0.017 | 60 |
| Mono/Macro | 3p | 10 | −0.017 | 20 |
| Mono/Macro | 6q | 10 | −0.015 | 10 |
| Mono/Macro | 16p | 10 | 0.014 | 70 |
| T cells | 12q | 9 | 0.031 | 100 |
| T cells | 18p | 9 | 0.031 | 67 |
| T cells | 20p | 9 | −0.027 | 22 |
| T cells | 4p | 9 | 0.023 | 67 |
| T cells | 20q | 9 | 0.023 | 78 |

**Quality (block B, medians)**

| Region | Malignancy | n | nCount_RNA | nFeature_RNA |
|---|---|---|---|---|
| Fibroblasts | Malignant | 114 | 2,569 | 1,252 |
| Fibroblasts | Normal | 14 | 254 | 158 |
| Mono/Macro/cDC/pDC | Malignant | 222 | 593 | 369 |
| Mono/Macro/cDC/pDC | Normal | 234 | 611 | 371 |
| T cells | Malignant | 85 | 1,302 | 862 |
| T cells | Normal | 66 | 876 | 548 |

Wilcoxon Malignant vs Normal: T cells nCount p = 0.0015, nFeature p = 0.0006; Fibroblasts nCount p = 2.9e-05, nFeature p = 6.0e-06; Mono/Macro no difference.

**Interpretation:** the global shift is ~0 (no global effect) and no arm stands out — largest T-cell differences ≤ 0.031, Mono/Macro ≤ 0.017, ~10× smaller than the ±0.3 arms of the aberrant groups in X168/X222. 12q positive in 9/9 T-cell samples but magnitude 0.03; with 39 arms, a 9/9 by chance is not unexpected (p ≈ 0.15 overall). Fibroblasts: one usable sample → unreliable. Where depth differs (T cells, fibroblasts) the CNV score differs; where it is equal (Mono/Macro) it does not → consistent with a **depth effect**, not CNV. "Normal" fibroblasts have only 254 UMIs (very low quality). That "Malignant" non-epithelial cells are the richest in UMIs/genes suggests the label is biased towards higher-detection cells (hypothesis).

### `87_depth_adjusted.R`

735 cells (block B: T cells, fibroblasts, Mono/Macro). Score dependence on log10(nCount), Malignant effect with and without adjustment (sample as fixed effect), and within the shared depth range.

| Region | n | Spearman score vs log10 nCount (Normal / Malignant) | Effect unadjusted (p) | Effect adjusted for depth (p) | Shared-range effect (p) |
|---|---|---|---|---|---|
| T cells | 151 | 0.845 / 0.891 | 0.0269 (5.8e-04) | **0.0018 (0.28)** | 0.0159 (0.021); range 131–2,961; 66 N / 74 M |
| Fibroblasts | 128 | 0.415 (p 0.14) / 0.849 | 0.0740 (3.6e-08) | **0.0054 (0.099)** | 0.0489 (7.9e-05); range 153–2,996; 14 N / 65 M |
| Mono/Macro/cDC/pDC | 456 | 0.807 / 0.832 | 0.0036 (0.36) | 0.0011 (0.19) | 0.0039 (0.32); range 128–11,337 |

**Interpretation:** in this dataset the CNV score is largely a readout of sequencing depth (ρ ≈ 0.81–0.89). After adjustment the Malignant vs Normal difference disappears (~93 % reduction in T cells and fibroblasts). The consistent 9/9 difference in malignant T cells is a **depth** effect, not CNV. The shared-range result is not a depth-matched comparison (ranges are wide and malignant cells stay at the high end). Limitations: fibroblast fit rests on only 14 Normal cells (~250 UMIs), p = 0.099 weak; linear log-space fit assumes a simple depth relationship.

Broader implication: "% above immune P95" and Wilcoxon vs control are depth-biased. Script 84 is modified to adjust the score by depth (using each sample's immune control) and analyse residuals → script 88.

### `88_numbat_annotated_heatmaps_modify84_depthadjusted.R`

Slice compositions identical to 84B. Score adjusted by log10(nCount) in each sample's immune control (3,708 cells).

**% above immune-control P95, depth-adjusted — rows with padj < 0.15**

| Sample | Region | Malignancy | n | Median score | % > P95 | padj |
|---|---|---|---|---|---|---|
| X167 | Epithelial | Malignant | 39 | 0.0964 | 69.2 | **1.2e-06** |
| X168 | Epithelial | Malignant | 45 | 0.0205 | 48.9 | **1.2e-04** |
| X222 | Epithelial | Malignant | 87 | 0.0078 | 31.0 | **6.1e-06** |
| X220 | Epithelial | Malignant | 56 | 0.0058 | 14.3 | **0.0072** |
| X209 | Epithelial | Malignant | 8 | 0.0099 | 12.5 | 0.036 |
| X217 | Mono/Macro/cDC/pDC | Malignant | 37 | −0.0065 | 5.4 | 0.036 (lower) |
| X212 | Fibroblasts | Malignant | 22 | −0.0078 | 0.0 | 0.019 (lower) |
| X213 | Fibroblasts | Malignant | 20 | −0.0083 | 5.0 | 0.094 (lower) |
| X214 | Fibroblasts | Malignant | 17 | −0.0085 | 0.0 | 0.071 (lower) |
| X215 | Fibroblasts | Malignant | 19 | −0.0081 | 0.0 | 0.084 (lower) |
| X218 | Epithelial | Malignant | 10 | 0.0066 | 10.0 | 0.13 |
| X221 | Epithelial | Malignant | 71 | 0.0024 | 12.7 | 0.13 |
| X210 | Endothelial | Malignant | 5 | −0.0097 | 0.0 | 0.13 |
| X219 | Mono/Macro/cDC/pDC | Malignant | 31 | −0.0065 | 3.2 | 0.13 |
| X213 | Plasma | Malignant | 5 | 0.0080 | 18.2 | 0.13 |
| X218 | T cells | Malignant | 18 | 0.0048 | 16.7 | — (p 0.060, padj 0.18) |

After depth adjustment, the epithelial-malignant signal remains (strongest in X167, X168, X222, X220), whereas malignant fibroblasts in X212–X215 now score **below** the immune control and T cells are no longer significant. (Full ~100-row table in the script output.)

---

## Tumour enrichment, UMAP projections and TCR

### `91_tumor_enrichment_CD4neg_DE_3v3.R`

**(1) Tumour cells after removing immune contamination**

| Niche | Status | Total | A: tumour CD3−CD4−CD8− | B: A + atlas Epithelial |
|---|---|---|---|---|
| Niche | metastasis | 497 | 329 | 74 |
| Niche | nonmetastasis | 532 | 480 | 246 |
| Nonniche | metastasis | 474 | 375 | 107 |
| Nonniche | nonmetastasis | 494 | 435 | 254 |

**Cells per patient (definition A)**

| Patient | Group | Niche | Nonniche |
|---|---|---|---|
| X167 | meta | 43 | — |
| X168 | meta | — | 76 |
| X175 | nonmeta | 18 | 51 |
| X176 | nonmeta | 78 | — |
| X209 | nonmeta | 55 | 52 |
| X210 | nonmeta | 58 | 60 |
| X211 | nonmeta | 68 | 59 |
| X212 | meta | 44 | 26 |
| X213 | meta | 41 | 41 |
| X214 | meta | 34 | 38 |
| X215 | meta | 41 | 32 |
| X217 | meta | 58 | 69 |
| X218 | meta | 36 | 54 |
| X219 | meta | 32 | 39 |
| X220 | nonmeta | 74 | 62 |
| X221 | nonmeta | 64 | 76 |
| X222 | nonmeta | 65 | 75 |

⚠️ Patients: Niche 8 meta / 8 nonmeta; Nonniche 8 meta / 7 nonmeta — **not 3 vs 3** (check `PATIENT_COL` / `MIN_CELLS`).

| Comparison | Cells meta / nonmeta | limma significant | Concordant 3v3 (Up meta / Down meta) |
|---|---|---|---|
| Niche | 329 / 480 | 291 | 1 (0 / 1) |
| Nonniche | 375 / 435 | 211 | 2 (1 / 1) |

### `92_UMAP_projection_without_Tcells.R`

1,997 / 1,997 cells crossed with coordinates.

| View | Niche meta | Niche non-meta | Nonniche meta | Nonniche non-meta |
|---|---|---|---|---|
| 1_todas | 497 | 532 | 474 | 494 |
| 2_sin_T | 424 | 518 | 428 | 475 |
| 3_limpia | 329 | 480 | 375 | 435 |
| 4_limpia_epi | 74 | 246 | 107 | 254 |

Outputs: `UMAP_proj_<vista>.pdf/.png`, `UMAP_proj_malignancy_<vista>.*`, `TABLE_UMAP_projection_counts.csv`, `_regions.csv`

### `93_CD4_TCR_segment_usage.R`

CD4 T (CD3+CD4+CD8−): Niche 53, Nonniche 46. TCR genes in panel: 8 (TRAC, TRAV9-2, TRBC1, TRBC2, TRBV28, TRDC, TRGC1, TRGC2).

| Niche | Status | n CD4 T | n patients | % TRAC/TRBC | % TRBV | % TRAV |
|---|---|---|---|---|---|---|
| Niche | metastasis | 44 | 8 | 75.0 | 0.0 | 2.3 |
| Niche | nonmetastasis | 9 | 3 | 66.7 | 11.1 | 0.0 |
| Nonniche | metastasis | 27 | 7 | 70.4 | 0.0 | 0.0 |
| Nonniche | nonmetastasis | 19 | 3 | 52.6 | 5.3 | 0.0 |

Per-patient CD4 T counts range 1–19 (table in `TABLE_CD4_TCR_segments_*.csv`). Wilcoxon per patient: Niche %TRAC/TRBC p = 0.756, %TRBV p = 0.153; Nonniche p = 0.64, p = 0.19. Shannon_TRBV: no data.

### `95_trust4_test.sh` — TRUST4 TCR reconstruction

```bash
export PATH="$HOME/TRUST4:$PATH"
cd /media/lopez_cascales/DATA2/MAYTE/tissue_TYC/bamfiles
ids=$(ls ERA-MC-s*.Aligned.sortedByCoord.out.bam | sed 's/ERA-MC-s\([0-9]*\)\..*/\1/')
TRUST4_REF_DIR="$HOME/TRUST4" bash 95_trust4_test.sh $ids 2>&1 | tee trust4_all_samples.log
grep -A1 "^--- s" trust4_all_samples.log | grep -v '^--$' | paste - -
```

```
[... TRUST4 v1.1.11 per-sample extraction/assembly logs omitted ...]
```

**Cells with a TCR V+J contig (complete CDR3)**

| Sample | Cells | Sample | Cells | Sample | Cells |
|---|---|---|---|---|---|
| s167 | 0 | s211 | 1 | s217 | 6 |
| s168 | 0 | s212 | 0 | s218 | 6 |
| s175 | 0 | s213 | 0 | s219 | 3 |
| s176 | 0 | s214 | 0 | s220 | 0 |
| s209 | 2 | s215 | 1 | s221 | 0 |
| s210 | 2 | | | s222 | 0 |

Check for repeated CDR3 sequences:

```bash
for f in trust4_out/s*_cdr3.out; do s=$(basename $f _cdr3.out)
  awk -F'\t' -v s=$s '$1 !~ /^-_/ && $3 ~ /^TR[ABDG]V/ && $5 ~ /^TR[ABDG]J/ {for(i=6;i<=NF;i++) if($i ~ /^\*?TG[TC][ACGT]{9,}$/){x=$i; sub(/^\*/,"",x); print s"\t"x; break}}' $f
done | sort | uniq -c | sort -k1,1nr | head
```

**Conclusion:** with 3' SORT-seq, TRUST4 recovers a complete CDR3 in ~21 cells across 17 samples (max 6 per sample; none in 10 samples). Clonotype size would need the same CDR3 in several cells of one patient — not feasible. These 21 cells span several T types (CD4, CD8, DNT…); restricted to CD4+ and stratified by niche/status, 0–2 cells per group. s175 and s176 were already excluded elsewhere.

---

## TAM signatures (CD4+ / CD4− cells)

### `96_TAM_signatures_CD4_meta_vs_nonmeta.R` / `96B_..._global.R` (RESTRICT = all)

Provisional signatures (genes from text/figure). Missing from panel: CCL3L3 (7_IFNMac, 10_InflamMac), MT1H (11_MetalloMac), H4C3 (14_ProliMac). 4,068 cells.

| Niche | Status | CD4+ | CD4− |
|---|---|---|---|
| Niche | metastasis | 196 | 808 |
| Niche | nonmetastasis | 97 | 1,022 |
| Nonniche | metastasis | 137 | 796 |
| Nonniche | nonmetastasis | 122 | 890 |

**Top 15 (by cell-level p; see also patient-level p)**

| Signature | Niche | CD4 | n meta | n nonmeta | Diff (meta − nonmeta) | padj (cell) | p (patient) |
|---|---|---|---|---|---|---|---|
| 20_TDoub | All | CD4− | 1,604 | 1,912 | −0.397 | 1.2e-61 | 0.092 |
| 20_TDoub | Nonniche | CD4− | 796 | 890 | −0.493 | 1.3e-47 | 0.024 |
| 18_ECMMac | All | CD4− | 1,604 | 1,912 | −0.198 | 6.7e-38 | 0.075 |
| 18_ECMMac | Nonniche | CD4− | 796 | 890 | −0.309 | 5.8e-27 | 0.073 |
| 20_TDoub | Niche | CD4− | 808 | 1,022 | −0.317 | 3.0e-20 | 0.104 |
| 16_ECMHomeoMac | All | CD4− | 1,604 | 1,912 | +0.248 | 1.7e-17 | **0.0045** |
| 13_CalciumMac | Nonniche | CD4− | 796 | 890 | −0.242 | 4.7e-16 | 0.056 |
| 16_ECMHomeoMac | Niche | CD4− | 808 | 1,022 | +0.321 | 4.6e-14 | **0.0028** |
| 5_StressMac | All | CD4− | 1,604 | 1,912 | −0.064 | 2.9e-14 | 0.413 |
| 18_ECMMac | Niche | CD4− | 808 | 1,022 | −0.095 | 4.6e-14 | 0.128 |
| 13_CalciumMac | All | CD4− | 1,604 | 1,912 | −0.155 | 2.3e-13 | 0.229 |
| 11_MetalloMac | Nonniche | CD4− | 796 | 890 | −0.067 | 3.3e-11 | 0.093 |
| 20_TDoub | All | CD4+ | 333 | 219 | −0.358 | 3.2e-10 | 0.413 |
| 2_C3Mac | Nonniche | CD4− | 796 | 890 | +0.205 | 2.2e-09 | 0.272 |
| 5_StressMac | Nonniche | CD4− | 796 | 890 | −0.058 | 1.4e-08 | 0.385 |

**Global (Niche + Nonniche), CD4+ — 333 vs 219 cells, 9 vs 8 patients (selected)**

| Signature | Diff | padj (cell) | p (patient) |
|---|---|---|---|
| 20_TDoub | −0.358 | 3.2e-10 | 0.413 |
| 14_ProliMac | +0.046 | 0.073 | 0.810 |
| 9_AngioMac | −0.130 | 0.078 | 0.075 |
| 8_IFNGMac | −0.002 | 0.439 | **0.039** |

**Global, CD4− — 1,604 vs 1,912 cells (selected)**

| Signature | Diff | padj (cell) | p (patient) |
|---|---|---|---|
| 20_TDoub | −0.397 | 1.2e-61 | 0.092 |
| 18_ECMMac | −0.198 | 6.7e-38 | 0.075 |
| 16_ECMHomeoMac | +0.248 | 1.7e-17 | **0.0045** |
| 5_StressMac | −0.064 | 2.9e-14 | 0.413 |
| 13_CalciumMac | −0.155 | 2.3e-13 | 0.229 |
| 11_MetalloMac | −0.010 | 9.5e-04 | 0.061 |

### `96C_..._corrected.R` / `96C2` (RESTRICT = myeloid)

Myeloid cells = CD3− and ≥ 2 of 10 myeloid genes.

| Niche | Status | CD4+ | CD4− |
|---|---|---|---|
| Niche | metastasis | 48 | 101 |
| Niche | nonmetastasis | 38 | 129 |
| Nonniche | metastasis | 32 | 113 |
| Nonniche | nonmetastasis | 32 | 94 |

**CD4− (global; 214 vs 223 cells, 9 vs 8 patients)**

| Signature | Diff (meta − nonmeta) | padj (cell) | p (patient) | padj (patient) |
|---|---|---|---|---|
| 16_ECMHomeoMac | +0.436 | 1.3e-04 | 0.061 | 0.68 |
| 17_IFNMac3 | −0.177 | 1.3e-04 | 0.136 | 0.68 |
| 22_IFNMac4 | −0.174 | 0.003 | 0.736 | 0.86 |
| 18_ECMMac | −0.181 | 0.004 | 0.163 | 0.68 |
| 20_TDoub | −0.121 | 0.017 | 0.194 | 0.68 |
| 6_SPP1AREGMac | +0.286 | 0.036 | 0.361 | 0.82 |

**CD4+ (global; 80 vs 70 cells, 7 vs 5 patients)**

| Signature | Diff (meta − nonmeta) | padj (cell) | p (patient) | padj (patient) |
|---|---|---|---|---|
| 14_ProliMac | +0.051 | 0.035 | **0.0058** | 0.12 |
| 19_ClassMono | +0.273 | 0.045 | **0.0149** | 0.16 |
| 16_ECMHomeoMac | +0.358 | 0.226 | 0.074 | 0.52 |

Other notable (by niche): 17_IFNMac3 Niche CD4− (−0.206, padj 0.0015, p patient 0.066); 13_CalciumMac Nonniche CD4− (−0.261, padj 0.030, p patient 0.018); 10_InflamMac Niche CD4+ (−0.480, padj 0.094).

No signature survives patient-level multiple-testing correction.

---

## CD4+ / CD4− cleaning and DE

### `97_filter_CD4pos_CD4neg_DE.R` (original rule: ≥ 1 immune gene incl. MHC-II)

CD4+ from all compartments, CD4− from Tumour. Kept: CD4+ 549, CD4− 193.

| CD4 | Niche | Status | Kept | Removed | Total | % removed |
|---|---|---|---|---|---|---|
| CD4+ | Niche | metastasis | 194 | 2 | 196 | 1.0 |
| CD4+ | Niche | nonmetastasis | 97 | 0 | 97 | 0.0 |
| CD4+ | Nonniche | metastasis | 137 | 0 | 137 | 0.0 |
| CD4+ | Nonniche | nonmetastasis | 121 | 1 | 122 | 0.8 |
| CD4− | Niche | metastasis | 32 | 356 | 388 | 91.8 |
| CD4− | Niche | nonmetastasis | 40 | 455 | 495 | 91.9 |
| CD4− | Nonniche | metastasis | 45 | 367 | 412 | 89.1 |
| CD4− | Nonniche | nonmetastasis | 76 | 370 | 446 | 83.0 |lopez_cascales@BM-581122AEE16D:/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData$ BASE=/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData 
ls -lh $BASE/Homo_sapiens.GRCh38.dna.primary_assembly.fa $BASE/Homo_sapiens.GRCh38.109.gtf
-rw-rw-r-- 1 lopez_cascales lopez_cascales 1,4G dec 15  2022 /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/Homo_sapiens.GRCh38.109.gtf
-rw-rw-r-- 1 lopez_cascales lopez_cascales 3,0G dec 13  2022 /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/Homo_sapiens.GRCh38.dna.primary_assembly.fa
lopez_cascales@BM-581122AEE16D:/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData$ BASE=/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData 
FA=$BASE/Homo_sapiens.GRCh38.dna.primary_assembly.fa
GTF=$BASE/Homo_sapiens.GRCh38.109.gtf
IDX=$BASE/STAR_index_GRCh38_109
OVERHANG=149
mkdir -p "$IDX"
[[ -f $FA.fai ]] || samtools faidx "$FA"
STAR --runMode genomeGenerate --runThreadN 64 --genomeDir "$IDX" \
     --genomeFastaFiles "$FA" --sjdbGTFfile "$GTF" --sjdbOverhang "$OVERHANG" \
     --genomeSAindexNbases 14 --outFileNamePrefix "$IDX/"
	/usr/lib/rna-star/bin/STAR-avx2 --runMode genomeGenerate --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --genomeFastaFiles /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/Homo_sapiens.GRCh38.dna.primary_assembly.fa --sjdbGTFfile /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/Homo_sapiens.GRCh38.109.gtf --sjdbOverhang 149 --genomeSAindexNbases 14 --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 11:36:15 ..... started STAR run
Nov 02 11:36:15 ... starting to generate Genome files
Nov 02 11:36:52 ..... processing annotations GTF
Nov 02 11:37:09 ... starting to sort Suffix Array. This may take a long time...
Nov 02 11:37:21 ... sorting Suffix Array chunks and saving them to disk...
Nov 02 14:22:07 ... loading chunks from disk, packing SA...
Nov 02 14:24:43 ... finished generating suffix array
Nov 02 14:24:43 ... generating Suffix Array index
Nov 02 14:27:35 ... completed Suffix Array index
Nov 02 14:27:35 ..... inserting junctions into the genome indices
Nov 02 14:37:32 ... writing Genome to disk ...
Nov 02 14:37:34 ... writing Suffix Array to disk ...
Nov 02 14:39:08 ... writing SAindex to disk
Nov 02 14:39:17 ..... finished successfully


**Immune genes in CD4− cells**

| Gene | % CD4− detecting | Removed only by this gene |
|---|---|---|
| CD3E | 6.3 | 3 |
| CD3D | 3.8 | 3 |
| TRAC | 6.4 | 3 |
| NCAM1 | 1.0 | 3 |
| NCR1 | 0.5 | 0 |
| CD19 | 1.1 | 2 |
| IGHM | 11.8 | 38 |
| LYZ | 17.8 | 12 |
| CD14 | 1.9 | 1 |
| FCGR3A | 0.9 | 0 |
| **CD74** | **82.1** | **599** |
| HLA-DRA | 50.6 | 72 |
| HLA-DPB1 | 30.3 | 29 |
| CPA3 | 4.0 | 6 |
| TPSAB1 | 25.2 | 30 |
| CTSG | 1.1 | 1 |

**Sensitivity: CD4− cells removed by threshold and list**

| Min genes | List | % removed |
|---|---|---|
| 1 | with MHC-II | 91.6 |
| 1 | without CD74/HLA-DRA/HLA-DPB1 | 50.2 |
| 2 | with MHC-II | 66.3 |
| **2** | **without CD74/HLA-DRA/HLA-DPB1** | **20.6** |
| 3 | with MHC-II | 42.6 |
| 3 | without CD74/HLA-DRA/HLA-DPB1 | 7.6 |

**DEGs (limma padj < 0.05, |log2FC| > log2(1.1))**

| Comparison | n meta | n nonmeta | Genes tested | DEG | Up meta | Up nonmeta | limma ∩ Wilcoxon |
|---|---|---|---|---|---|---|---|
| CD4+ Niche | 194 | 97 | 3,479 | 54 | 9 | 45 | 33 |
| CD4+ Nonniche | 137 | 121 | 3,266 | 36 | 7 | 29 | 14 |
| CD4+ Global | 331 | 218 | 3,398 | 123 | 22 | 101 | 72 |
| CD4− Niche | 32 | 40 | 1,438 | 17 | 16 | 1 | 0 |
| CD4− Nonniche | 45 | 76 | 1,306 | 142 | 126 | 16 | 52 |
| CD4− Global | 77 | 116 | 1,361 | 223 | 204 | 19 | 159 |

**Problem:** the filter is far too aggressive for CD4− (88.9 % removed, 193 left). Cause: CD74 (82.1 %, 599 cells removed by it alone), plus HLA-DRA and HLA-DPB1 — MHC-II genes expressed by endothelium, fibroblasts and tumour cells, or ambient RNA, not immune-specific.

### `97B_filter_CD4pos_CD4neg_DE_smooth.R` — MHC-II excluded, ≥ 2 immune genes

```r
Sys.setenv(EXCL_MHC2 = "yes", MIN_IMMUNE = "2", TAG = "_MHC2out_min2")
```

| CD4− group | Kept | Removed | % removed |
|---|---|---|---|
| Niche meta | 301 | 87 | 22.4 |
| Niche nonmeta | 420 | 75 | 15.2 |
| Nonniche meta | 329 | 83 | 20.1 |
| Nonniche nonmeta | 392 | 54 | 12.1 |
| **Total** | **1,442** | **299** | **17.2** |

**CD4+ sensitivity: removed by number of epithelial genes (of 10)**

| Min epithelial genes | % removed |
|---|---|
| 1 | 42.2 |
| 2 | 25.5 |
| 3 | 15.6 |
| 5 | 7.1 |
| 8 | 0.5 |

| Comparison | DEG | Up meta | Up nonmeta | limma ∩ Wilcoxon |
|---|---|---|---|---|
| CD4− Niche (301 vs 420) | 319 | 259 | 60 | 270 |
| CD4− Nonniche (329 vs 392) | 188 | 128 | 60 | 101 |
| CD4− Global (630 vs 812) | 246 | 179 | 67 | 220 |

CD4+ DEGs (unchanged) are heavily skewed to non-metastatic (45 / 29 / 101 up in nonmeta vs 9 / 7 / 22 up in meta), consistent with keratins in immune cells of non-metastatic cases → re-run excluding CD4+ cells with ≥ 3 epithelial genes.

### `97` — MHC-II out, ≥ 2 immune genes, epithelial ≥ 3

```r
Sys.setenv(EXCL_MHC2 = "yes", MIN_IMMUNE = "2", EPI_MIN = "3", TAG = "_MHC2out_min2_epi3")
```

| CD4+ group | Removed | % |
|---|---|---|
| Niche metastatic | 4 / 196 | 2.0 |
| Niche non-metastatic | 43 / 97 | **44.3** |
| Nonniche metastatic | 7 / 137 | 5.1 |
| Nonniche non-metastatic | 32 / 122 | **26.2** |
| **Total** | **86 / 552** | **15.6** |

466 CD4+ cells remain (`CD4pos_Immune_cleaned_MHC2out_min2_epi3.rds`) + the 1,442 CD4− cells. By batch, X175 and X176 lose all CD4+ cells (14/14 each); X210 loses 18/67; X222 8/11; X209 and X168 ~7 each. Remaining non-metastatic CD4+ cells come mainly from X209–X211.

**Effect on CD4+ DEGs**

| Comparison | Before | Now | Up meta / Up nonmeta (now) |
|---|---|---|---|
| Niche | 54 | 4 | 1 / 3 |
| Nonniche | 36 | 17 | 7 / 10 |
| Global | 123 | 42 | 19 / 23 |

Previously skewed towards non-metastatic; now nearly balanced → much of the non-metastatic signal was contaminating keratins. `glm.fit` warnings (logistic regression, perfect separation with few cells) do not affect limma or Wilcoxon.

**Checking epithelial genes in the CD4+ Global DE tables**

```bash
cd DE_results
for f in TABLE_scores_combined_clean_CD4pos_Global_meta_vs_nonmeta.csv \
         TABLE_scores_combined_clean_MHC2out_min2_CD4pos_Global_meta_vs_nonmeta.csv; do
  echo "== $f"; grep -E '^"(KRT|SFN|EPCAM|S100A2)' "$f" | cut -d, -f1-4; done
```

| Table | Gene | log2FC | p | padj |
|---|---|---|---|---|
| clean (epi3) | KRT5 | −0.263 | 8.5e-04 | 0.055 |
| clean (epi3) | KRTCAP2 | −0.013 | 0.885 | 0.962 |
| MHC2out_min2 (no epi filter) | KRT14 | −1.110 | 2.5e-35 | 4.3e-32 |
| MHC2out_min2 | SFN | −0.696 | 6.8e-23 | 4.6e-20 |
| MHC2out_min2 | KRT17 | −0.784 | 2.0e-17 | 1.2e-14 |
| MHC2out_min2 | KRT5 | −0.762 | 1.4e-16 | 6.9e-14 |
| MHC2out_min2 | KRT6A | −0.512 | 2.4e-10 | 1.0e-07 |
| MHC2out_min2 | KRTCAP2 | −0.127 | 0.100 | 0.446 |

**Top 15 DEGs, CD4+ Global (epi3 cleaned), sorted by padj** (`LC_ALL=C sort -t, -k4,4g`)

| Gene | log2FC (meta − nonmeta) | p | padj |
|---|---|---|---|
| IGKC | −2.921 | 2.9e-41 | 8.7e-38 |
| IGHG4 | −1.614 | 7.6e-40 | 1.1e-36 |
| XIST | +1.162 | 4.8e-26 | 4.7e-23 |
| IGHA1 | −1.099 | 2.7e-11 | 2.0e-08 |
| CCL22 | +0.572 | 1.3e-07 | 7.8e-05 |
| IRF7 | −0.436 | 3.3e-07 | 1.6e-04 |
| SNHG5 | +0.478 | 5.1e-07 | 2.1e-04 |
| PI3 | +0.421 | 1.4e-06 | 5.1e-04 |
| MT-ND3 | +0.385 | 1.6e-06 | 5.3e-04 |
| TPSAB1 | −0.723 | 1.8e-06 | 5.3e-04 |
| ICAM1 | −0.481 | 2.4e-06 | 6.4e-04 |
| H19 | +0.420 | 4.5e-06 | 1.1e-03 |
| STXBP5 | +0.218 | 8.0e-06 | 1.8e-03 |
| TMEM176A | +0.347 | 1.4e-05 | 3.0e-03 |
| CD7 | +0.315 | 1.7e-05 | 3.5e-03 |

(Note: without `LC_ALL=C` in the second `sort`, the list came out alphabetically.)

### `98_UMAP_projection_cleaned_CD4.R`

Table: `TABLE_CD4_filter_per_cell.csv`, 2,293 cells (CD4− 1,442 kept / 299 removed; CD4+ 466 / 86), all with coordinates.

**Atlas region per group (% within CD4 × fate)**

| Region | CD4+ kept | CD4+ removed | CD4− kept | CD4− removed |
|---|---|---|---|---|
| B cells | 38 (8.2 %) | 7 (8.1 %) | 212 (14.7 %) | 51 (17.1 %) |
| Endothelial | 7 (1.5 %) | 0 | 48 (3.3 %) | 7 (2.3 %) |
| Epithelial | 40 (8.6 %) | 23 (**26.7 %**) | 661 (**45.8 %**) | 38 (12.7 %) |
| Fibroblasts | 18 (3.9 %) | 4 (4.7 %) | 126 (8.7 %) | 22 (7.4 %) |
| Immune/Myeloid | 249 (53.4 %) | 44 (51.2 %) | 232 (16.1 %) | 106 (35.5 %) |
| Mast | 23 (4.9 %) | 2 (2.3 %) | 34 (2.4 %) | 11 (3.7 %) |
| T cells | 91 (19.5 %) | 6 (7.0 %) | 129 (8.9 %) | 64 (**21.4 %**) |

**Joint views**

| View | Panel | CD4+ | CD4− Malignant | CD4− Normal |
|---|---|---|---|---|
| 6_conjunta_limpias | Niche metastasis | 192 | 182 | 119 |
| 6_conjunta_limpias | Niche non-metastasis | 54 | 251 | 169 |
| 6_conjunta_limpias | Nonniche metastasis | 130 | 177 | 152 |
| 6_conjunta_limpias | Nonniche non-metastasis | 90 | 249 | 143 |
| 7_conjunta_sin_filtrar | Niche metastasis | 196 | 230 | 158 |
| 7_conjunta_sin_filtrar | Niche non-metastasis | 97 | 282 | 213 |
| 7_conjunta_sin_filtrar | Nonniche metastasis | 137 | 212 | 200 |
| 7_conjunta_sin_filtrar | Nonniche non-metastasis | 122 | 281 | 165 |

### `97C_filter_CD4pos_CD4neg_DE.R` — refined fate + ambient-gene exclusion

```r
Sys.setenv(FATE_FILE = "TABLE_refined_fate_refined.csv", EXCL_AMBIENT = "yes", TAG = "_refined")
```

Kept: CD4+ 484, CD4− 1,438.

| CD4 | Niche | Status | Kept | Removed | % removed |
|---|---|---|---|---|---|
| CD4+ | Niche | metastasis | 177 | 19 | 9.7 |
| CD4+ | Niche | nonmetastasis | 73 | 24 | 24.7 |
| CD4+ | Nonniche | metastasis | 132 | 5 | 3.6 |
| CD4+ | Nonniche | nonmetastasis | 102 | 20 | 16.4 |
| CD4− | Niche | metastasis | 299 | 89 | 22.9 |
| CD4− | Niche | nonmetastasis | 423 | 72 | 14.5 |
| CD4− | Nonniche | metastasis | 324 | 88 | 21.4 |
| CD4− | Nonniche | nonmetastasis | 392 | 54 | 12.1 |
| **CD4+ total** | | | 484 | 68 | 12.3 |
| **CD4− total** | | | 1,438 | 303 | 17.4 |

Ambient genes excluded from DE: 19–26 per comparison.

| Comparison | n meta | n nonmeta | Genes tested | DEG | Up meta | Up nonmeta | limma ∩ Wilcoxon |
|---|---|---|---|---|---|---|---|
| CD4+ Niche | 177 | 73 | 3,483 | 23 | 1 | 22 | 4 |
| CD4+ Nonniche | 132 | 102 | 2,902 | 22 | 5 | 17 | 7 |
| CD4+ Global | 309 | 175 | 3,124 | 79 | 12 | 67 | 38 |
| CD4− Niche | 299 | 423 | 1,828 | 345 | 299 | 46 | 312 |
| CD4− Nonniche | 324 | 392 | 1,300 | 199 | 147 | 52 | 121 |
| CD4− Global | 623 | 815 | 1,563 | 265 | 216 | 49 | 242 |

**Top 25 DEGs, CD4+ Global (refined)**

| Gene | log2FC | p | padj |
|---|---|---|---|
| CCL22 | +0.596 | 2.7e-09 | 5.4e-06 |
| ICAM1 | −0.560 | 3.5e-09 | 5.4e-06 |
| IRF7 | −0.449 | 4.3e-08 | 3.4e-05 |
| MT-ND3 | +0.413 | 3.3e-08 | 3.4e-05 |
| CD7 | +0.340 | 8.1e-07 | 3.4e-04 |
| H19 | +0.415 | 8.6e-07 | 3.4e-04 |
| KPNA4 | −0.419 | 8.7e-07 | 3.4e-04 |
| SLC7A5 | −0.472 | 5.8e-07 | 3.4e-04 |
| CNN2 | −0.378 | 3.2e-06 | 1.0e-03 |
| PI3 | +0.370 | 3.1e-06 | 1.0e-03 |
| VMP1 | −0.456 | 3.7e-06 | 1.0e-03 |
| DDIT4 | −0.429 | 5.5e-06 | 1.3e-03 |
| IGF2R | −0.396 | 5.4e-06 | 1.3e-03 |
| ATP2A3 | −0.220 | 6.9e-06 | 1.6e-03 |
| CREM | −0.421 | 7.9e-06 | 1.6e-03 |
| SNHG5 | +0.390 | 8.8e-06 | 1.7e-03 |
| SEC16A | −0.245 | 1.0e-05 | 1.9e-03 |
| HES4 | −0.216 | 1.1e-05 | 2.0e-03 |
| STXBP5 | +0.199 | 1.3e-05 | 2.1e-03 |
| PLAUR | −0.524 | 2.0e-05 | 3.2e-03 |
| ALG2 | −0.228 | 2.5e-05 | 3.2e-03 |
| CYTH4 | −0.300 | 2.5e-05 | 3.2e-03 |
| VAV1 | −0.231 | 2.3e-05 | 3.2e-03 |
| WARS | −0.386 | 2.4e-05 | 3.2e-03 |
| BIRC3 | −0.541 | 2.8e-05 | 3.4e-03 |

Check for remaining epithelial genes (KRTDAP, LGALS7, SPRR*, CSTA, DMKN, CLDN1/4, TACSTD2, MUC1, CDH1) among significant genes: **none found**.

---
# Bulk RNA-seq analysis tissue data

**Data:** `/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing`
**Raw data:** `X204SC26092341-Z01-F001/01.RawData`
**Reference:** GRCh38 primary assembly + Ensembl 109 GTF
**Aligner:** STAR 2.7.10a

---

## Contents

1. [Tool installation](#1-tool-installation)
2. [Samples and MD5 check](#2-samples-and-md5-check)
3. [Reference genome](#3-reference-genome)
4. [STAR index](#4-star-index)
5. [Mapping](#5-mapping)
   - [5.1 Check index and sample layout](#51-check-index-and-sample-layout)
   - [5.2 First sample — failed (open-file limit)](#52-first-sample--failed-open-file-limit)
   - [5.3 Check file-descriptor limits](#53-check-file-descriptor-limits)
   - [5.4 First sample — rerun with raised limit](#54-first-sample--rerun-with-raised-limit)
   - [5.5 Mapping QC and strandedness](#55-mapping-qc-and-strandedness)
   - [5.6 Mapping remaining samples (loop)](#56-mapping-remaining-samples-loop)
6. [Pending issues](#6-pending-issues)

---

## 1. Tool installation

Script: `RNASEQBULK_00_install_tools.sh`

| Tool | Status | Path / version |
|---|---|---|
| STAR | OK | `/usr/bin/STAR` (2.7.10a) |
| samtools | OK | `/usr/bin/samtools` (1.13) |
| FastQC | OK | `/usr/bin/fastqc` |
| MultiQC | OK | 1.35 |
| deepTools (bamCoverage) | OK | 3.5.6 |
| R | OK | 4.3.3 |
| DESeq2 | OK | 1.42.1 |
| ashr | OK | 2.2.63 |
| limma | OK | 3.58.1 |
| pheatmap | OK | 1.0.13 |
| ggplot2 | OK | 4.0.3 |
| ggrepel | OK | 0.9.8 |

- **Required:** STAR, samtools, Rscript (+ DESeq2, ashr)
- **Optional:** fastqc, multiqc, bamCoverage (steps skipped if missing)

Load tools:

```bash
source /home/lopez_cascales/rnaseq_tools/env.sh
```

---

## 2. Samples and MD5 check

Script: `RNASEQBULK_01_preprocess_RNAseq.sh`
Parameters: `threads = 20` | `trim = 0` | `sparse = 1`

18 samples (3 patients × 3 conditions × 2 replicates):

| Patient | Samples |
|---|---|
| T31 | Acti_CSM_1A, Acti_CSM_1B, ActiCtrl_A, ActiCtrl_B, Acti_FSM_1A, Acti_FSM_1B |
| T34 | Acti_CSM_1A, Acti_CSM_1B, ActiCtrl_A, ActiCtrl_B, Acti_FSM_1A, Acti_FSM_1B |
| T96 | Acti_CSM_1A, Acti_CSM_1B, ActiCtrl_A, ActiCtrl_B, Acti_FSM_1A, Acti_FSM_1B |

MD5 output:

```
[MD5] T31_Acti_CSM_1A
[MD5] T31_Acti_CSM_1B
T31_Acti_CSM_1B_MKRO260003428-1A_23NVTWLT4_L8_2.fq.gz: FAILED
md5sum: WARNING: 1 computed checksum did NOT match
ERROR: MD5 mismatch in T31_Acti_CSM_1B — re-download before continuing
```

> **Status:** pipeline stopped — `T31_Acti_CSM_1B` read 2 FASTQ (`..._23NVTWLT4_L8_2.fq.gz`) must be re-downloaded.

---

## 3. Reference genome

```bash
BASE=/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData
ls -lh $BASE/Homo_sapiens.GRCh38.dna.primary_assembly.fa $BASE/Homo_sapiens.GRCh38.109.gtf
```

| File | Size | Date |
|---|---|---|
| `Homo_sapiens.GRCh38.109.gtf` | 1.4 G | 15 Dec 2022 |
| `Homo_sapiens.GRCh38.dna.primary_assembly.fa` | 3.0 G | 13 Dec 2022 |

---

## 4. STAR index

```bash
BASE=/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData
FA=$BASE/Homo_sapiens.GRCh38.dna.primary_assembly.fa
GTF=$BASE/Homo_sapiens.GRCh38.109.gtf
IDX=$BASE/STAR_index_GRCh38_109
OVERHANG=149

mkdir -p "$IDX"
[[ -f $FA.fai ]] || samtools faidx "$FA"

STAR --runMode genomeGenerate --runThreadN 64 --genomeDir "$IDX" \
     --genomeFastaFiles "$FA" --sjdbGTFfile "$GTF" --sjdbOverhang "$OVERHANG" \
     --genomeSAindexNbases 14 --outFileNamePrefix "$IDX/"
```

Log:

```
STAR version: 2.7.10a
Nov 02 11:36:15 ..... started STAR run
Nov 02 11:36:15 ... starting to generate Genome files
Nov 02 11:36:52 ..... processing annotations GTF
Nov 02 11:37:09 ... starting to sort Suffix Array. This may take a long time...
Nov 02 11:37:21 ... sorting Suffix Array chunks and saving them to disk...
Nov 02 14:22:07 ... loading chunks from disk, packing SA...
Nov 02 14:24:43 ... finished generating suffix array
Nov 02 14:24:43 ... generating Suffix Array index
Nov 02 14:27:35 ... completed Suffix Array index
Nov 02 14:27:35 ..... inserting junctions into the genome indices
Nov 02 14:37:32 ... writing Genome to disk ...
Nov 02 14:37:34 ... writing Suffix Array to disk ...
Nov 02 14:39:08 ... writing SAindex to disk
Nov 02 14:39:17 ..... finished successfully
```

Runtime: ~3 h.

> **Note — `--sjdbOverhang 149`:** recommended value is read length − 1. Reads are 150 bp, so 149. The default (100) would work about as well, but 149 is optimal for this data.

---

## 5. Mapping

### 5.1 Check index and sample layout

```bash
BASE=/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData
IDX=$BASE/STAR_index_GRCh38_109
OUT=$BASE/analysis

ls -lh $IDX/{Genome,SA,SAindex,sjdbList.out.tab,exonInfo.tab}
rm -rf $IDX/_STARtmp 2>/dev/null
ls -d $BASE/T[0-9]*/ | head -20
ls $BASE/$(ls $BASE | grep '^T[0-9]' | head -1)/
```

Index files:

| File | Size |
|---|---|
| `exonInfo.tab` | 24 M |
| `Genome` | 3.1 G |
| `SA` | 24 G |
| `SAindex` | 1.5 G |
| `sjdbList.out.tab` | 8.8 M |

Sample directories: `$BASE/T31_*`, `$BASE/T34_*`, `$BASE/T96_*` (18 total).

Each sample has two lanes (L8, L3) per read:

```
MD5.txt
T31_Acti_CSM_1A_MKRO260003427-1A_23NVTWLT4_L8_1.fq.gz
T31_Acti_CSM_1A_MKRO260003427-1A_23NVTWLT4_L8_2.fq.gz
T31_Acti_CSM_1A_MKRO260003427-1A_23NWJ3LT4_L3_1.fq.gz
T31_Acti_CSM_1A_MKRO260003427-1A_23NWJ3LT4_L3_2.fq.gz
```

Lanes are passed to STAR as comma-separated lists (R1 lanes, then R2 lanes).

### 5.2 First sample: failed (open-file limit)

```bash
STAR --runThreadN 64 --genomeDir $IDX \
     --readFilesIn "$R1" "$R2" --readFilesCommand zcat \
     --quantMode GeneCounts \
     --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 \
     --outSAMattributes NH HI AS nM \
     --outFileNamePrefix $OUT/02_star/$s/
```

Error:

```
Nov 02 15:29:45 ..... started STAR run
Nov 02 15:29:45 ..... loading genome

BAMoutput.cpp:27:BAMoutput: exiting because of *OUTPUT FILE* error: could not create output file
.../analysis/02_star/T31_Acti_CSM_1A/_STARtmp//BAMsort/20/16
SOLUTION: check that the path exists and you have write permission for this file.
Also check ulimit -n and increase it to allow more open files.

Nov 02 15:30:35 ...... FATAL ERROR, exiting
```

Cause: BAM sorting with 64 threads opens more temporary files than the default soft limit allows.

### 5.3 Check file-descriptor limits

```bash
ulimit -n     # soft limit
ulimit -Hn    # hard limit (max raisable without root)
```

| Limit | Value |
|---|---|
| Soft (`ulimit -n`) | 1024 |
| Hard (`ulimit -Hn`) | 1048576 |

### 5.4 First sample: rerun with raised limit

```bash
ulimit -n $(ulimit -Hn)       # raise soft limit to the hard maximum
ulimit -n
rm -rf $OUT/02_star/$s/_STARtmp

STAR --runThreadN 64 --genomeDir $IDX \
     --readFilesIn "$R1" "$R2" --readFilesCommand zcat \
     --quantMode GeneCounts \
     --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 \
     --outSAMattributes NH HI AS nM \
     --outFileNamePrefix $OUT/02_star/$s/
```

Log:

```
Nov 02 15:33:34 ..... started STAR run
Nov 02 15:33:34 ..... loading genome
Nov 02 15:34:17 ..... started mapping
Nov 02 15:38:32 ..... finished mapping
Nov 02 15:38:34 ..... started sorting BAM
Nov 02 15:43:22 ..... finished successfully
```

Runtime: ~10 min per sample.

> `ulimit -n` only applies to the current shell. It must be set again in every new terminal / script before running STAR.

### 5.5 Mapping QC and strandedness

```bash
grep -E "Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple|% of reads unmapped" \
     $OUT/02_star/$s/Log.final.out
head -5 $OUT/02_star/$s/ReadsPerGene.out.tab
awk 'NR>4{a+=$2;b+=$3;c+=$4} END{print "unstranded="a, "forward="b, "reverse="c}' \
     $OUT/02_star/$s/ReadsPerGene.out.tab
```

#### Mapping quality — `T31_Acti_CSM_1A`

| Metric | Value |
|---|---|
| Input read pairs | 36,687,894 |
| Uniquely mapped | 87.00% |
| Multi-mapped | 10.03% |
| Unmapped: too many mismatches | 0.00% |
| Unmapped: too short | 2.61% |
| Unmapped: other | 0.30% |

36.7 M input read pairs; 87.0% unique, 10.0% multi-mapped, 2.9% unmapped. Good result for human mRNA.

#### `ReadsPerGene.out.tab` (first rows)

| | Col 2 (unstranded) | Col 3 (forward) | Col 4 (reverse) |
|---|---|---|---|
| N_unmapped | 1,089,766 | 1,089,766 | 1,089,766 |
| N_multimapping | 3,678,856 | 3,678,856 | 3,678,856 |
| N_noFeature | 1,750,271 | 16,572,440 | 15,888,588 |
| N_ambiguous | 4,639,023 | 1,791,927 | 1,952,565 |
| ENSG00000160072 | 238 | 115 | 123 |

#### Strandedness

| Column | Assigned reads |
|---|---|
| Unstranded (col 2) | 25,529,978 |
| Forward (col 3) | 13,554,905 |
| Reverse (col 4) | 14,078,119 |

- Forward and reverse are nearly identical, and their sum ≈ unstranded.
- A dUTP (reverse-stranded) library would show ~10× more reads in reverse than forward — not the case here.
- **Library is unstranded → use column 2 of `ReadsPerGene.out.tab`.**

> **Action:** check which column `02_deseq2_analysis.R` reads. If it uses column 4, every gene loses ~half its counts. Adjust after alignment is complete.

### 5.6 Mapping remaining samples (loop)

Skips samples that already have a `Log.final.out`; stops on the first failure.

```bash
ulimit -n $(ulimit -Hn)

for d in $BASE/T[0-9]*/; do
  s=$(basename "$d")
  if [[ -s $OUT/02_star/$s/Log.final.out ]]; then echo ">>> $s already done, skipping"; continue; fi
  echo ">>> $(date +%H:%M) $s"
  R1=$(ls $BASE/$s/*_1.fq.gz | paste -sd,)
  R2=$(ls $BASE/$s/*_2.fq.gz | paste -sd,)
  mkdir -p $OUT/02_star/$s; rm -rf $OUT/02_star/$s/_STARtmp
  STAR --runThreadN 64 --genomeDir $IDX \
       --readFilesIn "$R1" "$R2" --readFilesCommand zcat \
       --quantMode GeneCounts \
       --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 \
       --outSAMattributes NH HI AS nM \
       --outFileNamePrefix $OUT/02_star/$s/ \
    || { echo "!!! FAILED on $s"; break; }
done
echo "=== finished $(date +%H:%M) ==="
```

Expected runtime: ~17 samples × ~10 min ≈ 3 h.

---

## 6. Pending issues

- [ ] Re-download `T31_Acti_CSM_1B_MKRO260003428-1A_23NVTWLT4_L8_2.fq.gz` (MD5 mismatch) and re-check MD5
- [ ] Re-map `T31_Acti_CSM_1B` once the file is replaced (delete `$OUT/02_star/T31_Acti_CSM_1B/` first so the loop does not skip it)
- [ ] Check which `ReadsPerGene.out.tab` column `02_deseq2_analysis.R` reads → must be column 2 (unstranded)
- [ ] Review mapping stats for all 18 samples (MultiQC on `02_star/`)
#####################################################################################################################
```bash
ulimit -n $(ulimit -Hn)
for d in $BASE/T[0-9]*/; do
  s=$(basename "$d")
  if [[ -s $OUT/02_star/$s/Log.final.out ]]; then echo ">>> $s ya hecha, salto"; continue; fi
  echo ">>> $(date +%H:%M) $s"
  R1=$(ls $BASE/$s/*_1.fq.gz | paste -sd,)
  R2=$(ls $BASE/$s/*_2.fq.gz | paste -sd,)
  mkdir -p $OUT/02_star/$s; rm -rf $OUT/02_star/$s/_STARtmp
  STAR --runThreadN 64 --genomeDir $IDX \
       --readFilesIn "$R1" "$R2" --readFilesCommand zcat \
       --quantMode GeneCounts \
       --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 \
       --outSAMattributes NH HI AS nM \
       --outFileNamePrefix $OUT/02_star/$s/ \
    || { echo "!!! FALLO en $s"; break; }
done
echo "=== terminado $(date +%H:%M) ==="
    || { echo "ulimit -n $(ulimit -Hn)! FALLO en $s"; break; }
>>> T31_Acti_CSM_1A ya hecha, salto
>>> 15:48 T31_Acti_CSM_1B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_CSM_1B/T31_Acti_CSM_1B_MKRO260003428-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_CSM_1B/T31_Acti_CSM_1B_MKRO260003428-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_CSM_1B/T31_Acti_CSM_1B_MKRO260003428-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_CSM_1B/T31_Acti_CSM_1B_MKRO260003428-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T31_Acti_CSM_1B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 15:48:37 ..... started STAR run
Nov 02 15:48:37 ..... loading genome
Nov 02 15:51:04 ..... started mapping
Nov 02 15:55:37 ..... finished mapping
Nov 02 15:55:39 ..... started sorting BAM
Nov 02 16:00:35 ..... finished successfully
>>> 16:00 T31_ActiCtrl_A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_A/T31_ActiCtrl_A_MKRO260003425-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_A/T31_ActiCtrl_A_MKRO260003425-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_A/T31_ActiCtrl_A_MKRO260003425-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_A/T31_ActiCtrl_A_MKRO260003425-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T31_ActiCtrl_A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:00:42 ..... started STAR run
Nov 02 16:00:42 ..... loading genome
Nov 02 16:02:12 ..... started mapping
Nov 02 16:06:02 ..... finished mapping
Nov 02 16:06:04 ..... started sorting BAM
Nov 02 16:08:32 ..... finished successfully
>>> 16:08 T31_ActiCtrl_B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_B/T31_ActiCtrl_B_MKRO260003426-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_B/T31_ActiCtrl_B_MKRO260003426-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_B/T31_ActiCtrl_B_MKRO260003426-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_ActiCtrl_B/T31_ActiCtrl_B_MKRO260003426-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T31_ActiCtrl_B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:08:38 ..... started STAR run
Nov 02 16:08:38 ..... loading genome
Nov 02 16:10:22 ..... started mapping
Nov 02 16:13:54 ..... finished mapping
Nov 02 16:13:57 ..... started sorting BAM
Nov 02 16:16:11 ..... finished successfully
>>> 16:16 T31_Acti_FSM_1A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1A/T31_Acti_FSM_1A_MKRO260003429-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1A/T31_Acti_FSM_1A_MKRO260003429-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1A/T31_Acti_FSM_1A_MKRO260003429-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1A/T31_Acti_FSM_1A_MKRO260003429-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T31_Acti_FSM_1A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:16:17 ..... started STAR run
Nov 02 16:16:17 ..... loading genome
Nov 02 16:17:41 ..... started mapping
Nov 02 16:21:46 ..... finished mapping
Nov 02 16:21:49 ..... started sorting BAM
Nov 02 16:24:33 ..... finished successfully
>>> 16:24 T31_Acti_FSM_1B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1B/T31_Acti_FSM_1B_MKRO260003430-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1B/T31_Acti_FSM_1B_MKRO260003430-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1B/T31_Acti_FSM_1B_MKRO260003430-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T31_Acti_FSM_1B/T31_Acti_FSM_1B_MKRO260003430-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T31_Acti_FSM_1B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:24:39 ..... started STAR run
Nov 02 16:24:39 ..... loading genome
Nov 02 16:26:21 ..... started mapping
Nov 02 16:30:41 ..... finished mapping
Nov 02 16:30:44 ..... started sorting BAM
Nov 02 16:36:06 ..... finished successfully
>>> 16:36 T34_Acti_CSM_1A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1A/T34_Acti_CSM_1A_MKRO260003433-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1A/T34_Acti_CSM_1A_MKRO260003433-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1A/T34_Acti_CSM_1A_MKRO260003433-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1A/T34_Acti_CSM_1A_MKRO260003433-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T34_Acti_CSM_1A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:36:12 ..... started STAR run
Nov 02 16:36:12 ..... loading genome
Nov 02 16:36:53 ..... started mapping
Nov 02 16:40:39 ..... finished mapping
Nov 02 16:40:42 ..... started sorting BAM
Nov 02 16:45:08 ..... finished successfully
>>> 16:45 T34_Acti_CSM_1B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1B/T34_Acti_CSM_1B_MKRO260003434-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1B/T34_Acti_CSM_1B_MKRO260003434-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1B/T34_Acti_CSM_1B_MKRO260003434-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_CSM_1B/T34_Acti_CSM_1B_MKRO260003434-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T34_Acti_CSM_1B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:45:13 ..... started STAR run
Nov 02 16:45:13 ..... loading genome
Nov 02 16:45:51 ..... started mapping
Nov 02 16:50:32 ..... finished mapping
Nov 02 16:50:35 ..... started sorting BAM
Nov 02 16:57:15 ..... finished successfully
>>> 16:57 T34_ActiCtrl_A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_A/T34_ActiCtrl_A_MKRO260003431-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_A/T34_ActiCtrl_A_MKRO260003431-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_A/T34_ActiCtrl_A_MKRO260003431-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_A/T34_ActiCtrl_A_MKRO260003431-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T34_ActiCtrl_A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 16:57:21 ..... started STAR run
Nov 02 16:57:21 ..... loading genome
Nov 02 16:57:59 ..... started mapping
Nov 02 17:02:04 ..... finished mapping
Nov 02 17:02:06 ..... started sorting BAM
Nov 02 17:06:51 ..... finished successfully
>>> 17:06 T34_ActiCtrl_B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_B/T34_ActiCtrl_B_MKRO260003432-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_B/T34_ActiCtrl_B_MKRO260003432-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_B/T34_ActiCtrl_B_MKRO260003432-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_ActiCtrl_B/T34_ActiCtrl_B_MKRO260003432-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T34_ActiCtrl_B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 17:06:56 ..... started STAR run
Nov 02 17:06:56 ..... loading genome
Nov 02 17:07:34 ..... started mapping
Nov 02 17:12:13 ..... finished mapping
Nov 02 17:12:15 ..... started sorting BAM
Nov 02 17:17:56 ..... finished successfully
>>> 17:18 T34_Acti_FSM_1A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1A/T34_Acti_FSM_1A_MKRO260003435-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1A/T34_Acti_FSM_1A_MKRO260003435-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1A/T34_Acti_FSM_1A_MKRO260003435-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1A/T34_Acti_FSM_1A_MKRO260003435-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T34_Acti_FSM_1A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 17:18:02 ..... started STAR run
Nov 02 17:18:02 ..... loading genome
Nov 02 17:18:40 ..... started mapping
Nov 02 17:23:19 ..... finished mapping
Nov 02 17:23:21 ..... started sorting BAM
Nov 02 17:28:40 ..... finished successfully
>>> 17:28 T34_Acti_FSM_1B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1B/T34_Acti_FSM_1B_MKRO260003436-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1B/T34_Acti_FSM_1B_MKRO260003436-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1B/T34_Acti_FSM_1B_MKRO260003436-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T34_Acti_FSM_1B/T34_Acti_FSM_1B_MKRO260003436-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T34_Acti_FSM_1B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 17:28:45 ..... started STAR run
Nov 02 17:28:45 ..... loading genome
Nov 02 17:29:23 ..... started mapping
Nov 02 17:34:50 ..... finished mapping
Nov 02 17:34:53 ..... started sorting BAM
Nov 02 17:42:48 ..... finished successfully
>>> 17:42 T96_Acti_CSM_1A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1A/T96_Acti_CSM_1A_MKRO260003439-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1A/T96_Acti_CSM_1A_MKRO260003439-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1A/T96_Acti_CSM_1A_MKRO260003439-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1A/T96_Acti_CSM_1A_MKRO260003439-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T96_Acti_CSM_1A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 17:42:54 ..... started STAR run
Nov 02 17:42:54 ..... loading genome
Nov 02 17:43:31 ..... started mapping
Nov 02 17:47:26 ..... finished mapping
Nov 02 17:47:28 ..... started sorting BAM
Nov 02 17:52:26 ..... finished successfully
>>> 17:52 T96_Acti_CSM_1B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1B/T96_Acti_CSM_1B_MKRO260003440-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1B/T96_Acti_CSM_1B_MKRO260003440-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1B/T96_Acti_CSM_1B_MKRO260003440-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_CSM_1B/T96_Acti_CSM_1B_MKRO260003440-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T96_Acti_CSM_1B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 17:52:30 ..... started STAR run
Nov 02 17:52:31 ..... loading genome
Nov 02 17:53:08 ..... started mapping
Nov 02 17:58:03 ..... finished mapping
Nov 02 17:58:05 ..... started sorting BAM
Nov 02 18:05:15 ..... finished successfully
>>> 18:05 T96_ActiCtrl_A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_A/T96_ActiCtrl_A_MKRO260003437-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_A/T96_ActiCtrl_A_MKRO260003437-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_A/T96_ActiCtrl_A_MKRO260003437-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_A/T96_ActiCtrl_A_MKRO260003437-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T96_ActiCtrl_A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 18:05:21 ..... started STAR run
Nov 02 18:05:21 ..... loading genome
Nov 02 18:05:59 ..... started mapping
Nov 02 18:10:57 ..... finished mapping
Nov 02 18:11:00 ..... started sorting BAM
Nov 02 18:17:48 ..... finished successfully
>>> 18:17 T96_ActiCtrl_B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_B/T96_ActiCtrl_B_MKRO260003438-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_B/T96_ActiCtrl_B_MKRO260003438-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_B/T96_ActiCtrl_B_MKRO260003438-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_ActiCtrl_B/T96_ActiCtrl_B_MKRO260003438-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T96_ActiCtrl_B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 18:17:54 ..... started STAR run
Nov 02 18:17:54 ..... loading genome
Nov 02 18:18:31 ..... started mapping
Nov 02 18:23:29 ..... finished mapping
Nov 02 18:23:31 ..... started sorting BAM
Nov 02 18:30:17 ..... finished successfully
>>> 18:30 T96_Acti_FSM_1A
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1A/T96_Acti_FSM_1A_MKRO260003441-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1A/T96_Acti_FSM_1A_MKRO260003441-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1A/T96_Acti_FSM_1A_MKRO260003441-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1A/T96_Acti_FSM_1A_MKRO260003441-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T96_Acti_FSM_1A/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 18:30:23 ..... started STAR run
Nov 02 18:30:23 ..... loading genome
Nov 02 18:31:00 ..... started mapping
Nov 02 18:36:16 ..... finished mapping
Nov 02 18:36:18 ..... started sorting BAM
Nov 02 18:43:59 ..... finished successfully
>>> 18:44 T96_Acti_FSM_1B
	/usr/lib/rna-star/bin/STAR-avx2 --runThreadN 64 --genomeDir /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/STAR_index_GRCh38_109 --readFilesIn /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1B/T96_Acti_FSM_1B_MKRO260003442-1A_23NVTWLT4_L8_1.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1B/T96_Acti_FSM_1B_MKRO260003442-1A_23NWJ3LT4_L3_1.fq.gz /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1B/T96_Acti_FSM_1B_MKRO260003442-1A_23NVTWLT4_L8_2.fq.gz,/media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/T96_Acti_FSM_1B/T96_Acti_FSM_1B_MKRO260003442-1A_23NWJ3LT4_L3_2.fq.gz --readFilesCommand zcat --quantMode GeneCounts --outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 16 --limitBAMsortRAM 30000000000 --outSAMattributes NH HI AS nM --outFileNamePrefix /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/02_star/T96_Acti_FSM_1B/
	STAR version: 2.7.10a   compiled: 2022-01-16T16:35:44+00:00 <place not set in Debian package>
Nov 02 18:44:05 ..... started STAR run
Nov 02 18:44:05 ..... loading genome
Nov 02 18:44:43 ..... started mapping
Nov 02 18:50:14 ..... finished mapping
Nov 02 18:50:16 ..... started sorting BAM
Nov 02 18:57:44 ..... finished successfully
=== terminado 18:57 ===

### Quality of the mapping

for f in $OUT/02_star/*/Log.final.out; do
  printf "%s\t%s\t%s\t%s\n" "$(basename $(dirname $f))" \
    "$(grep 'Number of input reads' $f | cut -f2)" \
    "$(grep 'Uniquely mapped reads %' $f | cut -f2)" \
    "$(grep '% of reads mapped to multiple loci' $f | cut -f2)"
done | column -t
T31_Acti_CSM_1A  36687894  87.00%  10.03%
T31_Acti_CSM_1B  38342172  84.22%  8.60%
T31_ActiCtrl_A   37151191  92.24%  4.16%
T31_ActiCtrl_B   34905533  92.86%  3.67%
T31_Acti_FSM_1A  36620240  90.50%  5.81%
T31_Acti_FSM_1B  38908306  90.43%  5.57%
T34_Acti_CSM_1A  35611548  88.92%  4.95%
T34_Acti_CSM_1B  37691095  84.10%  10.93%
T34_ActiCtrl_A   38661700  91.69%  3.57%
T34_ActiCtrl_B   38287588  87.69%  6.24%
T34_Acti_FSM_1A  39891454  89.98%  5.27%
T34_Acti_FSM_1B  37814816  77.50%  15.52%
T96_Acti_CSM_1A  35926939  89.48%  6.27%
T96_Acti_CSM_1B  34958041  80.70%  14.98%
T96_ActiCtrl_A   38316216  79.07%  10.94%
T96_ActiCtrl_B   36404742  80.83%  11.69%
T96_Acti_FSM_1A  38994691  84.45%  11.10%
T96_Acti_FSM_1B  38422698  85.40%  9.66%

### strandeness 
 for f in $OUT/02_star/*/ReadsPerGene.out.tab; do
  awk -v s="$(basename $(dirname $f))" 'NR>4{a+=$2;b+=$3;c+=$4} END{printf "%s\tunstranded=%d\tforward=%.2f\treverse=%.2f\n", s, a, b/a, c/a}' $f
done | column -t
T31_Acti_CSM_1A  unstranded=25529978  forward=0,53  reverse=0,55
T31_Acti_CSM_1B  unstranded=22863817  forward=0,55  reverse=0,57
T31_ActiCtrl_A   unstranded=28672803  forward=0,52  reverse=0,54
T31_ActiCtrl_B   unstranded=26547977  forward=0,52  reverse=0,54
T31_Acti_FSM_1A  unstranded=26157185  forward=0,54  reverse=0,57
T31_Acti_FSM_1B  unstranded=27640777  forward=0,54  reverse=0,56
T34_Acti_CSM_1A  unstranded=21277586  forward=0,53  reverse=0,55
T34_Acti_CSM_1B  unstranded=23752127  forward=0,52  reverse=0,55
T34_ActiCtrl_A   unstranded=26372417  forward=0,52  reverse=0,54
T34_ActiCtrl_B   unstranded=20189010  forward=0,53  reverse=0,55
T34_Acti_FSM_1A  unstranded=28385137  forward=0,52  reverse=0,55
T34_Acti_FSM_1B  unstranded=21499673  forward=0,54  reverse=0,55
T96_Acti_CSM_1A  unstranded=26753555  forward=0,52  reverse=0,53
T96_Acti_CSM_1B  unstranded=22670068  forward=0,52  reverse=0,54
T96_ActiCtrl_A   unstranded=21701770  forward=0,53  reverse=0,55
T96_ActiCtrl_B   unstranded=20774494  forward=0,53  reverse=0,55
T96_Acti_FSM_1A  unstranded=26619984  forward=0,52  reverse=0,54
T96_Acti_FSM_1B  unstranded=24995125  forward=0,52  reverse=0,54

# In this second table, the forward and reverse values ​​are shown as a fraction of the unstranded total.
# If the library is unstranded, both values ​​should be close to 0.5 for all samples.
# If any sample deviates from this, please let me know.

# Across the 18 samples, the forward and reverse values ​​are in the 0.52–0.57 range for unstranded data—never close to 0 or 1.
# In a dUTP-based library, the reverse value would be close to 1, and the forward value close to 0.
# It is normal for the two to sum to slightly more than 1, as genes that overlap on opposite strands are counted as
# ambiguous in the unstranded column. This is an unstranded library; therefore, you should use column 2
# of the `ReadsPerGene.out.tab` file, not column 4.


for s in T34_Acti_FSM_1B T96_ActiCtrl_A T96_Acti_CSM_1B; do
  echo "== $s"; grep -E "unmapped: too short|unmapped: other|Number of splices: Total" $OUT/02_star/$s/Log.final.out
done
== T34_Acti_FSM_1B
                       Number of splices: Total |	7491639
            Number of reads unmapped: too short |	2140319
                 % of reads unmapped: too short |	5.66%
                Number of reads unmapped: other |	446353
                     % of reads unmapped: other |	1.18%
== T96_ActiCtrl_A
                       Number of splices: Total |	7897058
            Number of reads unmapped: too short |	2540449
                 % of reads unmapped: too short |	6.63%
                Number of reads unmapped: other |	1252050
                     % of reads unmapped: other |	3.27%
== T96_Acti_CSM_1B
                       Number of splices: Total |	4733539
            Number of reads unmapped: too short |	1319220
                 % of reads unmapped: too short |	3.77%
                Number of reads unmapped: other |	156991
                     % of reads unmapped: other |	0.45%

# Las tres muestras tienen un patrón distinto, pero ninguna es un problema serio.

Sample					Sin mapear (too short + other)		Multi-loci		Unique
T34_Acti_FSM_1B			6.8 % (5.66 + 1.18)					15.5 %			77.5 %
T96_ActiCtrl_A			9.9 % (6.63 + 3.27)					10.9 %			79.1 %
T96_Acti_CSM_1B			4.2 % (3.77 + 0.45)					15.0 %			80.7 %

# T34_Acti_FSM_1B and T96_Acti_CSM_1B: these have almost no unmapped reads.
# What is lost are uniquely mapped reads, which instead become multi-locus mappings (15%).
# This typically occurs when there is an increased number of rRNA reads, repetitive sequences, or genes with high copy numbers.
# It is not due to contamination or poor sequencing quality.

# T96_ActiCtrl_A: this sample is the most notable. The 3.3% in the "unmapped: other" category is high compared to the 0.3% observed
#  in T31_Acti_CSM_1A. This usually indicates the presence of reads from another species, adapter sequences, or low-complexity sequences.
#  Even so, this accounts for 10% of the reads, with approximately 21.7 million reads still assigned to genes.



 for d in $OUT/02_star/*/; do
  s=$(basename "$d")
  cp "$d/ReadsPerGene.out.tab" "$d/${s}_ReadsPerGene.out.tab"
done
ls $OUT/02_star/*/*_ReadsPerGene.out.tab | wc -l   
18


LC_ALL=C awk -F'\t' '$3=="gene"{
  id="";nm="";bt=""
  if(match($9,/gene_id "[^"]+"/))      id=substr($9,RSTART+9,RLENGTH-10)
  if(match($9,/gene_name "[^"]+"/))    nm=substr($9,RSTART+11,RLENGTH-12)
  if(match($9,/gene_biotype "[^"]+"/)) bt=substr($9,RSTART+14,RLENGTH-15)
  if(nm=="") nm=id
  print id "\t" nm "\t" bt }' $BASE/Homo_sapiens.GRCh38.109.gtf > $OUT/gene_annotation.tsv
wc -l $OUT/gene_annotation.tsv      # unos 60 mil genes
head -3 $OUT/gene_annotation.tsv
62710 /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/gene_annotation.tsv
ENSG00000160072	ATAD3B	protein_coding
ENSG00000279928	DDX11L17	unprocessed_pseudogene
ENSG00000228037	ENSG00000228037	lncRNA


```

### 6. differential expression analysis (Deseq2)

Rscript 02_deseq2_analysis.R $OUT 2>&1 | tee $OUT/deseq2.log
padj < 0.05 and |log2FC| ≥ 1, where the log2FC is the one shrunk using ashr, not the raw value.
Shrinkage corrects this: ashr (adaptive shrinkage) pulls the log2FC values ​​of unreliable genes toward 0, 
while leaving those of genes with strong evidence largely unchanged. The result is a more realistic log2FC, 
which is then used for thresholding and for the volcano plot.

```bash
Strandedness: unstranded (rev/fwd ratio 1.04) -> ReadsPerGene column 2
Design check (patient x condition):
     
      Ctrl CSM FSM
  T31    2   2   2
  T34    2   2   2
  T96    2   2   2
  genes kept: 15206 / 62710
== patient_T31 | design: ~condition | samples: 6
  genes kept: 18988 / 62710
== patient_T34 | design: ~condition | samples: 6
  genes kept: 15067 / 62710
== patient_T96 | design: ~condition | samples: 6
  genes kept: 19719 / 62710
== integrated_collapsedAB | design: ~patient + condition | samples: 9
  genes kept: 19644 / 62710
== integrated_allReplicates | design: ~patient + condition | samples: 18
                   analysis    contrast  up down padj_lt_0.05_any_LFC
1               patient_T31  FSM_vs_CSM   6    1                  348
2               patient_T31 CSM_vs_Ctrl 232  121                 1123
3               patient_T31 FSM_vs_Ctrl 752  653                 2436
4               patient_T34  FSM_vs_CSM 216  270                  535
5               patient_T34 CSM_vs_Ctrl  88   35                  153
6               patient_T34 FSM_vs_Ctrl 428  614                 1245
7               patient_T96  FSM_vs_CSM   0    0                    0
8               patient_T96 CSM_vs_Ctrl  78   13                   99
9               patient_T96 FSM_vs_Ctrl  86   18                  106
10   integrated_collapsedAB  FSM_vs_CSM   0    3                    3
11   integrated_collapsedAB CSM_vs_Ctrl 119   42                  239
12   integrated_collapsedAB FSM_vs_Ctrl 198   88                  626
13 integrated_allReplicates  FSM_vs_CSM   0    3                    4
14 integrated_allReplicates CSM_vs_Ctrl 124   51                  462
15 integrated_allReplicates FSM_vs_Ctrl 204  110                 1109
Done. Results in /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/04_deseq2



Rscript 02_deseq2_analysis.R $OUT 2>&1 | tee $OUT/deseq2.log
Strandedness: unstranded (rev/fwd ratio 1.04) -> ReadsPerGene column 2
Design check (patient x condition):
     
      Ctrl CSM FSM
  T31    2   2   2
  T34    2   2   2
  T96    2   2   2
  genes kept: 15206 / 62710
== patient_T31 | design: ~condition | samples: 6
  genes kept: 18988 / 62710
== patient_T34 | design: ~condition | samples: 6
  genes kept: 15067 / 62710
== patient_T96 | design: ~condition | samples: 6
  genes kept: 19719 / 62710
== integrated_collapsedAB | design: ~patient + condition | samples: 9
  genes kept: 19644 / 62710
== integrated_allReplicates | design: ~patient + condition | samples: 18
                   analysis    contrast   up down padj_lt_cut_any_LFC
1               patient_T31  FSM_vs_CSM  347  194                 597
2               patient_T31 CSM_vs_Ctrl  897  745                1647
3               patient_T31 FSM_vs_Ctrl 1627 1497                3125
4               patient_T34  FSM_vs_CSM  401  481                 882
5               patient_T34 CSM_vs_Ctrl  130   78                 212
6               patient_T34 FSM_vs_Ctrl  832 1069                1901
7               patient_T96  FSM_vs_CSM    0    0                   0
8               patient_T96 CSM_vs_Ctrl  117   35                 152
9               patient_T96 FSM_vs_Ctrl  121   34                 155
10   integrated_collapsedAB  FSM_vs_CSM    0    3                   3
11   integrated_collapsedAB CSM_vs_Ctrl  228  104                 334
12   integrated_collapsedAB FSM_vs_Ctrl  629  377                1010
13 integrated_allReplicates  FSM_vs_CSM    0    3                   5
14 integrated_allReplicates CSM_vs_Ctrl  319  226                 680
15 integrated_allReplicates FSM_vs_Ctrl  820  663                1642
Done. Results in /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData/analysis/04_deseq2_padj0.1_lfc0.5

Contraste				padj<0.05, LFC≥1 (antes)		padj<0.1, LFC≥0.5 (ahora)
CSM vs Ctrl				119 up, 42 down					228 up, 104 down
FSM vs Ctrl				198 up, 88 down					629 up, 377 down
FSM vs CSM				0 up, 3 down					0 up, 3 down

D=$OUT/04_deseq2_padj0.1_lfc0.5/integrated_collapsedAB
cut -d, -f2,5,8,9,10 $D/integrated_collapsedAB_FSM_vs_CSM_all_genes.csv | head -6
"gene_name","log2FC","pvalue","padj","log2FC_shrunk"
"ENSG00000213669",-26.4358530208004,3.02682636749476e-25,5.96859891406291e-21,-25.9497414382479
"GCNT7",-17.6549376325806,8.24609791852014e-07,0.00813024024276493,-13.0349582571129
"ENSG00000259350",-16.2314957511972,2.48624684339584e-06,0.0163421005016408,-8.44245570175497
"ARMCX1",4.31043102531636,6.87134516891638e-05,0.319085715159315,0.100795167195303
"RNU4-16P",-6.4038741120735,8.09081888430739e-05,0.319085715159315,-0.174750019843731

EXCLUDE_PATIENT=T96 Rscript 02Bexcl96_deseq2_analysis.R $OUT 2>&1 | tee $OUT/deseq2_exclT96.log
Strandedness: unstranded (rev/fwd ratio 1.04) -> ReadsPerGene column 2
EXCLUDING patient(s): T96 (6 samples)
Design check (patient x condition):
     
      Ctrl CSM FSM
  T31    2   2   2
  T34    2   2   2
  genes kept: 15206 / 62710
== patient_T31 | design: ~condition | samples: 6
  genes kept: 18988 / 62710
== patient_T34 | design: ~condition | samples: 6
  genes kept: 17886 / 62710
== integrated_collapsedAB | design: ~patient + condition | samples: 6
  genes kept: 18289 / 62710
== integrated_allReplicates | design: ~patient + condition | samples: 12
                   analysis    contrast   up down padj_lt_cut_any_LFC
1               patient_T31  FSM_vs_CSM  347  194                 597
2               patient_T31 CSM_vs_Ctrl  897  745                1647
3               patient_T31 FSM_vs_Ctrl 1627 1497                3125
4               patient_T34  FSM_vs_CSM  401  481                 882
5               patient_T34 CSM_vs_Ctrl  130   78                 212
6               patient_T34 FSM_vs_Ctrl  832 1069                1901
7    integrated_collapsedAB  FSM_vs_CSM    1    0                   1
8    integrated_collapsedAB CSM_vs_Ctrl  244   96                 340
9    integrated_collapsedAB FSM_vs_Ctrl 1031  794                1825
10 integrated_allReplicates  FSM_vs_CSM   15   77                 109
11 integrated_allReplicates CSM_vs_Ctrl  470  311                 902
12 integrated_allReplicates FSM_vs_Ctrl 1664 1986                3699
Done. Results in /media/lopez_cascales/DATA2/BulkRNAseq_tissuedataTsaiYing/X204SC26092341-Z01-F001/01.RawData_withMappingandAnalysis/analysisBulkRNAseqdata/04_deseq2_padj0.1_lfc0.5_exclT96

```

