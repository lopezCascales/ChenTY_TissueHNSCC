# ChenTY_TissueHNSCC

# =============================================================================
# 00_MASTER_PIPELINE.R
# =============================================================================
# MASTER INDEX of the complete CellTyping pipeline (HNSCC scRNA-seq,
# tumour + immune, niche/non-niche, malignant/normal). This script does NOT reproduce
# the code from each individual script (that would amount to thousands of lines, and several
# steps require manual confirmation, e.g. PART 10) — instead,
# it EXPLAINS each stage and calls the actual scripts via `source()`, in the
# correct order, with dependencies and methodological decisions
# documented inline.
#
# HOW TO USE IT: it is not intended to be run in one go without supervision —
# several parts (marked [MANUAL]) require you to confirm something before
# continuing (column names, which comparison to use as a reference, etc.).
# Run it step by step, checking the console messages.

## Author script analysis Maria Teresa Lopez Cascales
## Chien lab 2026

setwd(‘/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/TISSUE_TSAIYING/CellTyping’)

# =============================================================================
# PART 1 -- MALIGNANT CELL CLASSIFICATION
# =============================================================================
# scMalignantFinder (Python, via pixi) classifies each cell in the
# TUMOUR compartment as Malignant or Normal. Result: scMalignantFinder_prediction +
# malignancy_probability in the metadata. 1,147 Malignant / 850 Normal out of
# 1,997 tumour cells.
#
#   01_export_tumor_counts_for_scMalignantFinder.R   -- exports counts to Python
#   (run separately, in terminal): pixi run python 02_run_scMalignantFinder.py
#
# DO NOT re-run here (it already generates Tumor_scMalignantFinder.h5ad / .csv on disk).

# =============================================================================
# PART 2 -- CELL TYPING: TUMOUR and IMMUNE
# =============================================================================
# TUMOUR: SingleR (HPCA + Blueprint) -- no HNSCC-specific panel exists
# in Azimuth/CellTypist; general reference panels are used.
# IMMUNE: 4 independent methods (Azimuth, CellTypist, SingleR x3, and the
# Masopust classifier with 23 T/NK signatures) -- final consensus in
# consensus_celltype (Monocyte14/16/Bcell from the original + Masopust for the
# rest). set.seed(1234) set in ALL AddModuleScore calls for reproducibility.
#
# source(‘06_tumor_celltyping_general_and_status_comparison.R’)
# source(‘03_immune_annotation_azimuth_celltypist_singleR.R’)
# source(‘14_immune_consensus_celltype_merge.R’)
#
# [MANUAL] 36 merges both objects with ALL clustering variables
# (group4, niche_group, niche_status_malig, group6) already calculated — run
# ONCE after the above, and from then on all subsequent scripts
# can start directly from Tumor_FINAL_annotated.rds / Immune_FINAL_annotated.rds
# rather than rebuilding these variables each time:
# source(‘36_consolidate_final_objects.R’)

# =============================================================================
# PART 3 -- NICHE x STATUS x MALIGNANCY FRAMEWORK
# =============================================================================
# Three orthogonal axes structure ALL subsequent comparisons:
#   niche (Niche/Non-niche) x status (metastasis/non-metastasis) x
#   malignancy (Malignant/Normal, tumour only)
# Grouping levels used according to the analysis:
#   niche_group          (4 levels: niche x status)
#   niche_status_malig    (up to 8 levels: niche x status x malignancy)
#   group6                (6 levels: full niche within Niche,
#                           collapsed to niche × status within Nonniche)
# There is no dedicated script for this — it is constructed inline in each script that


# =============================================================================
# PART 4 -- DIFFERENTIAL EXPRESSION (limma + Wilcoxon + LR + LSVC)
# =============================================================================
# Single method reused in ALL DEs in this pipeline: cell-by-cell limma
# (main method) + Wilcoxon (quick) + logistic regression +
# LSVC (LiblineaR) as cross-validation. BH, padj<0.05, |log2FC|>log2(1.1).
# Cached in DE_results/scores_combined_<comparison>.rds -- NEVER
# recalculated if the .rds file already exists (run_or_load() pattern used in scripts 28+).
#
# 5 original comparisons (metastasis, malignancy within tumour):
# source(‘10_differential_expression_5_comparisons.R’)
# 2 niche comparisons (tumour):
# source(‘21_DE_niche_comparisons.R’)
# 4 niche × malignancy comparisons (tumour):
# source(‘28_DE_niche_malignancy_comparisons.R’)
# 3 immune comparisons (niche × metastasis), generated within the


# =============================================================================
# PART 5 -- CELL COMPOSITION and CELL TYPING (comparison of methods)
# =============================================================================
# Agreement between cell typing methods, ‘true’ composition (100%
# normalised) by group, grouped heatmaps:
# source(‘07_compare_tumor_vs_immune_composition.R’)
# source(‘08_tumor_grouped_heatmap_4groups_by_method.R’)
# source(‘11_immune_grouped_heatmap_2groups_by_method.R’)
# source(‘12_celltyping_composition_real_by_method.R’)
# source(‘13_tumor_celltyping_composition_real_4groups.R’)

#
# Cell composition by cell type (Fisher’s exact test, more accurate than the proportion test
# with low counts — decision made after comparing both), excluding
# cell types with fewer than 5 cells in any compared group:
# source(‘31_dotplot_composition_niche_filtered.R’)         # Niche: meta vs non-meta
# source(‘51_dotplot_composition_nonniche_filtered.R’)      # Nonniche: meta vs nonmeta
# source(‘52_dotplot_composition_niche_vs_nonniche_metastasis.R’)
# source(‘53_dotplot_composition_niche_vs_nonniche_nonmetastasis.R’)
#
# Raw counts (no statistical test, just the actual size of each group):
# source(‘54_barplot_ncells_niche_nonniche.R’)
#
# Composition by cell type AT PATIENT LEVEL (Wilcoxon, unit = patient,
# not cell) — more appropriate than the cell-by-cell Fisher’s test above for
# this specific question:
# source(‘55_violin_celltype_pct_by_patient_wilcoxon.R’)
#
# Masopust modules (T/NK, 23 signatures) by niche, dot plots of score differences
# (NOT composition — continuous expression):
# source(‘32_pipeline_completo_masopust_dotplot.R’)   # includes 03+14+Niche dot plot
# source(‘50_dotplot_masopust_nonniche.R’)            # non-niche version, reuses the table from 32

# =============================================================================
# PART 6 -- CAF CLASSIFICATION
# =============================================================================
# [METHODOLOGICAL DECISION] We began with the 4-subtype scheme
# (myCAF/iCAF/apCAF/pan-fibroblast; Ohlund 2017 + Elyada 2019, both from
# pancreatic cancer) and updated it to the 8-subtype scheme proposed by Cords, from
# Souza & Bodenmiller 2024 (Cancer Cell), multi-cancer (including HNSCC) and
# spatially informed: mCAF, tCAF, vCAF, dCAF, iCAF, ifnCAF, rCAF, apCAF.
# The 2024 scheme is the one used in the most recent analyses (49+).
#
# CAF analysis by niche × status combination (composition + module scores +
# violins + heatmap), with significance reused from the previously calculated DE
# (PART 4) rather than recalculating it:
# source(‘33_CAF_niche_meta_malig_vs_normal.R’)
# source(‘34_CAF_niche_nonmeta_malig_vs_normal.R’)
# source(‘37_CAF_nonniche_meta_malig_vs_normal.R’)
# source(‘38_CAF_nonniche_nonmeta_malig_vs_normal.R’)
#
# Updated CAF classification (Cords 2024), 8 subtypes, all 8 groups
# at once, overall Kruskal-Wallis test + Wilcoxon pairwise test vs reference:


# =============================================================================
# PART 7 -- FIBROBLAST COMPOSITION: STATISTICAL EVOLUTION
# =============================================================================
# [METHODOLOGICAL DECISION, the most important in the entire pipeline] 3 methods
# tested IN ORDER, each correcting a limitation of the previous one:
#
#   1) Cell-by-cell exact Fisher’s test (script 42) — each CELL treated independently.
#      Problem: pseudo-replication (thousands of cells from the same patient
#      treated as independent observations).
#   2) ANOVA at PATIENT level (scripts 44/45) — corrects (1), but treats
#      the design as ‘completely randomised’. Problem: niche and malignancy
#      are INTRASUBJECT factors (the same patient contributes data across several
#      cells in the design) — (1) and (2) ignore this.
#   3) LINEAR MIXED MODEL (script 46) — fixed effects for niche*status*malignancy,
#      patient as a random effect. Equivalent to a split-plot ANOVA.
#      *** THIS IS THE FINAL RESULT, the one that is reported *** — (1) and (2)
#      are retained solely as points of comparison (how much the
#      conclusion changes when the repeated-measures structure is ignored).
#      Pairwise contrasts vs. reference: emmeans’ “trt.vs.ctrl” method,
#      DUNNETT’S CORRECTION (adjust=”mvt”) — NOT Benjamini-Hochberg.
#
# source(‘42_barplot_fibroblast_composition_8groups.R’)      # (1) reference
# source(‘43_fibroblast_logistic_regression.R’)               # regression variant
# source(‘44_fibroblast_ANOVA_sample_level.R’)                 # (2) reference
# source(‘45_barplot_fibroblast_by_patient.R’)                 # (2) bar chart


# =============================================================================
# PART 8 -- BUTTERFLY PLOTS (2 crossed logFC axes)
# =============================================================================
# Cross two independent DE comparisons (logFC on the X-axis vs logFC on the Y-axis)
# to separate genes that respond in the SAME way on both axes from those that are
# specific to just one. Pearson’s (and Spearman’s) correlation of the
# overall logFC as a numerical summary.
#
# source(‘35_butterfly_niche_malignancy.R’)        # malignancy, within Niche: meta vs non-meta
# source(‘40_butterfly_nonniche_malignancy.R’)      # the same, within Nonniche
# source(‘39_butterfly_4way_niche_malignancy.R’)    # the 6 possible combinations + correlation matrix
# source(‘47_butterfly_styled_niche_nonniche.R’)    # version with shaded regions + top 5 genes, top 200 genes (change if you are interested in)
#                                                     # SHARED AXES between Niche and Nonniche (direct comparability)
# source(‘41_group8_correlation_matrix.R’)          # correlation of EXPRESSION PROFILES (not logFC)


# =============================================================================
# PART 9 -- VOLCANO PLOTS (Tumour x Immune grids, with CAF/ECM labelling)
# =============================================================================
# Threshold identical to that used throughout PART 4 (padj<0.05, |log2FC|>log2(1.1)).
# Generates the missing immune comparisons (these did not exist previously).
#
# source(‘56_volcano_grid_tumor_immune.R’)        # 2x4 grid: Tumour/Immune × 4 niche/status comparisons
# source(‘57_volcano_grid_CAF_colored.R’)          # + CAF genes coloured by subtype (Cords 2024)
# source(‘58_volcano_grid_ECM_genes.R’)            # + labelled ECM genes (custom list, 583 genes)
# source(‘59_volcano_grid_tumor_niche_malignancy.R’)  # 4 specific TUMOUR, niche × malignancy comparisons

# =============================================================================
# PART 10 -- PROJECTION ONTO AN EXTERNAL REFERENCE ATLAS [MANUAL]
# =============================================================================
# Kroehling et al. 2026 (Commun Med), integrated HPV-negative HNSCC atlas,
# 230,000+ cells / 54 patients. Manually downloaded from Zenodo
# (202508_HPVnegHNSCCAtlas.rds, already in the root of this folder — the Zenodo
# API was giving intermittent errors; downloading via a web browser proved more reliable).
#
# Method: Seurat FindTransferAnchors + MapQuery (equivalent to that used by
# Azimuth, but without a pre-calculated Annoy index — this is constructed here). The
# ‘integrated’ assay in the atlas is of class SCTAssay (normalisation.method=
# ‘SCT’), NOT LogNormalize, although there is also a NormalizeData.RNA in
# the history (that was for the RNA assay, not for the integration). The original UMAP
# for the atlas did not save the model (return.model=TRUE was not used) —
# it is recalculated ONCE (cached in reference_atlas/atlas_with_umap_model.rds).
#
# [MANUAL] Before running the full script, check the output for:
#   - ATLAS_ANNOTATION_COL = ‘atlas_classification’ (confirmed: 8 harmonised categories
#     — Fibroblasts, B cells, Endothelial, Epithelial,
#     Immune/Myeloid, Mast, Muscle, T cells)
#   - NORM_METHOD = ‘SCT’ (confirmed)
#
# source(‘60_reference_mapping_HNSCC_atlas.R’)   # separate mapping of Niche and Nonniche (tumour+immune)
# source(‘61_reference_mapping_malignancy_views.R’)  # 5 additional views: niche × malignancy (reuses 60, does not recalculate)


# =============================================================================
# Cell-cell interaction -- LIANA (CellPhoneDB) across the 4 conditions
# niche × metastatic status
# =============================================================================
# FINAL NOTE -- OUTPUT FORMAT FOR ALL FIGURES
# =============================================================================
# All scripts export PDF + SVG + TIFF (300 dpi, LZW). The PDFs use
# device=cairo_pdf (ggsave) or useDingbats=FALSE (base pdf(), ComplexHeatmap)
# -- this avoids the problem of poorly rendered symbols in Illustrator that
# occurs with R’s standard “pdf” device.
#
# All statistical tables underlying each figure are exported as
# CSV files alongside the figure, for independent verification.


##############################################################################################################

> source("46_fibroblast_mixed_ANOVA_repeated_measures.R")
Loading required package: SeuratObject
Loading required package: sp

Attaching package: ‘SeuratObject’

The following objects are masked from ‘package:base’:

    intersect, t

Loading required package: Matrix

Attaching package: ‘lmerTest’

The following object is masked from ‘package:lme4’:

    lmer

The following object is masked from ‘package:stats’:

    step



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


=== Resumen del modelo mixto ===
Linear mixed model fit by REML. t-tests use Satterthwaite's method [
lmerModLmerTest]
Formula: asin_pct ~ niche * status * malignancy + (1 | sample_id)
   Data: sample_comp

REML criterion at convergence: -35.7

Scaled residuals: 
     Min       1Q   Median       3Q      Max 
-2.00543 -0.44450  0.00659  0.30666  2.76918 

Random effects:
 Groups    Name        Variance Std.Dev.
 sample_id (Intercept) 0.005626 0.07501 
 Residual              0.016771 0.12950 
Number of obs: 58, groups:  sample_id, 17

Fixed effects:
                                                 Estimate Std. Error        df
(Intercept)                                     -0.010736   0.060290 46.522120
nicheNiche                                       0.004357   0.072602 35.429198
statusmetastasis                                 0.023165   0.080095 45.294013
malignancyMalignant                              0.128357   0.072602 35.429198
nicheNiche:statusmetastasis                      0.019667   0.099114 35.356708
nicheNiche:malignancyMalignant                  -0.017162   0.098419 34.168260
statusmetastasis:malignancyMalignant            -0.054465   0.099065 35.202423
nicheNiche:statusmetastasis:malignancyMalignant  0.207540   0.137093 34.763968
                                                t value Pr(>|t|)  
(Intercept)                                      -0.178   0.8594  
nicheNiche                                        0.060   0.9525  
statusmetastasis                                  0.289   0.7737  
malignancyMalignant                               1.768   0.0857 .
nicheNiche:statusmetastasis                       0.198   0.8438  
nicheNiche:malignancyMalignant                   -0.174   0.8626  
statusmetastasis:malignancyMalignant             -0.550   0.5859  
nicheNiche:statusmetastasis:malignancyMalignant   1.514   0.1391  
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Correlation of Fixed Effects:
            (Intr) nchNch sttsmt mlgnnM nchNc: nchN:M stts:M
nicheNiche  -0.656                                          
statsmtstss -0.753  0.494                                   
mlgnncyMlgn -0.656  0.532  0.494                            
nchNch:stts  0.481 -0.733 -0.626 -0.390                     
nchNch:mlgM  0.474 -0.728 -0.357 -0.728  0.533              
sttsmtsts:M  0.481 -0.390 -0.626 -0.733  0.498  0.534       
nchNch:st:M -0.341  0.523  0.441  0.523 -0.713 -0.718 -0.717

=== Tabla ANOVA (tipo III, Satterthwaite) -- equivalente al split-plot ANOVA ===
Type III Analysis of Variance Table with Satterthwaite's method
                          Sum Sq  Mean Sq NumDF  DenDF F value    Pr(>F)    
niche                   0.045893 0.045893     1 37.182  2.7364 0.1065044    
status                  0.021708 0.021708     1 12.931  1.2943 0.2758932    
malignancy              0.293472 0.293472     1 36.001 17.4983 0.0001761 ***
niche:status            0.052885 0.052885     1 37.182  3.1533 0.0839594 .  
niche:malignancy        0.026774 0.026774     1 34.764  1.5964 0.2148226    
status:malignancy       0.008550 0.008550     1 36.001  0.5098 0.4798195    
niche:status:malignancy 0.038436 0.038436     1 34.764  2.2918 0.1391006    
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Componentes de varianza (cuanta variabilidad es 'entre pacientes' vs 'residual'):
        grp        var1 var2        vcov     sdcor
1 sample_id (Intercept) <NA> 0.005625825 0.0750055
2  Residual        <NA> <NA> 0.016771424 0.1295045
Welcome to emmeans.
Caution: You lose important information if you filter this package's results.
See '? untidy'

=== Comparaciones vs referencia (Nonniche - nonmetastasis - Normal), ajuste de Dunnett ===
 contrast                                                           estimate
 Niche nonmetastasis Normal - Nonniche nonmetastasis Normal       0.00435683
 Nonniche metastasis Normal - Nonniche nonmetastasis Normal       0.02316523
 Niche metastasis Normal - Nonniche nonmetastasis Normal          0.04718935
 Nonniche nonmetastasis Malignant - Nonniche nonmetastasis Normal 0.12835677
 Niche nonmetastasis Malignant - Nonniche nonmetastasis Normal    0.11555120
 Nonniche metastasis Malignant - Nonniche nonmetastasis Normal    0.09705731
 Niche metastasis Malignant - Nonniche nonmetastasis Normal       0.31145897
         SE    df t.ratio p.value      padj sig_stars
 0.07278420 36.75   0.060  1.0000 1.0000000 ns       
 0.08047347 45.83   0.288  0.9998 0.9998055 ns       
 0.08277934 46.56   0.570  0.9873 0.9873492 ns       
 0.07278420 36.75   1.764  0.3306 0.3306209 ns       
 0.07123068 37.66   1.622  0.4117 0.4117109 ns       
 0.08272766 46.62   1.173  0.7184 0.7184427 ns       
 0.08040524 46.03   3.874  0.0020 0.0019792 **       

Degrees-of-freedom method: kenward-roger 
P value adjustment: mvt method for 7 tests 

============================================================
LISTO:
  TABLE_fibroblast_mixed_ANOVA_results.csv
  TABLE_fibroblast_mixed_ANOVA_variance_components.csv
  TABLE_fibroblast_mixed_ANOVA_estimated_means.csv  (si emmeans esta instalado)
  figures_fibroblast_CAF/BARPLOT_fibroblast_mixed_ANOVA_estimates.*
============================================================

> source("47_butterfly_styled_niche_nonniche.R")
Limite de eje compartido (Niche y Non Niche): +/- 1.532

============================================================
LISTO:
  TABLE_butterfly_styled_Niche_all_genes.csv / top5_general.csv
  TABLE_butterfly_styled_NonNiche_all_genes.csv / top5_general.csv
  figures_fibroblast_CAF/BUTTERFLY_styled_niche_nonniche_panel.pdf/.svg/.tiff
============================================================



> source("60_reference_mapping_HNSCC_atlas.R")

Cargando el atlas (puede tardar varios minutos, es un objeto grande)...

=== Columnas de metadata disponibles en el atlas ===
 [1] "nCount_RNA"                    "nFeature_RNA"                 
 [3] "Phase"                         "sRident_Blueprint"            
 [5] "sRident_hpcad"                 "dataset"                      
 [7] "doublet"                       "primary_or_lymph"             
 [9] "age"                           "Tstage"                       
[11] "Nstage"                        "atlas_classification"         
[13] "integrated_snn_res.0.4"        "primary_or_lymph.1"           
[15] "originalpaper_classifications" "Immune_Classification"        
[17] "Immune_res08"                  "NonImmune_Classification"     
[19] "NonImmune_res07"               "Compartment"                  
[21] "CompartmentUMAP1_Coordinates"  "CompartmentUMAP2_Coordinates" 

=== Reducciones disponibles (deberia haber 'pca' y 'umap') ===
[1] "pca"  "umap"

=== Normalizacion usada originalmente (revisa si dice SCTransform) ===
[1] "FindIntegrationAnchors"       "withCallingHandlers"         
[3] "RunPCA.integrated"            "RunUMAP.integrated.pca"      
[5] "FindNeighbors.integrated.pca" "FindClusters"                
[7] "NormalizeData.RNA"            "FindVariableFeatures.RNA"    
[9] "ScaleData.RNA"               

Distribucion de 'atlas_classification' en el atlas de referencia:

   Fibroblasts        B cells    Endothelial     Epithelial Immune/Myeloid 
         21067          14070          13396          61959          40931 
          Mast         Muscle        T cells 
           481            230          79881 

=== Assays disponibles en el atlas ===
[1] "RNA"        "integrated"
La reduccion 'pca' del atlas fue calculada sobre el assay: 'integrated'
El UMAP del atlas no tiene un modelo guardado -- recalculando con return.model=TRUE. Esto puede tardar varios minutos (solo se hace una vez, luego queda cacheado).
Warning: The default method for RunUMAP has changed from calling Python UMAP via reticulate to the R-native UWOT using the cosine metric
To use Python UMAP via reticulate, set umap.method to 'umap-learn' and metric to 'correlation'
This message will be shown once per session
UMAP will return its model
15:40:00 UMAP embedding parameters a = 0.9922 b = 1.112
15:40:00 Read 232015 rows and found 30 numeric columns
15:40:00 Using Annoy for neighbor search, n_neighbors = 30
15:40:00 Building Annoy index with metric = cosine, n_trees = 50
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
15:40:27 Writing NN index file to temp file /tmp/RtmpDnHtL6/file5b6f355ca2bdd
15:40:27 Searching Annoy index using 1 thread, search_k = 3000
15:41:43 Annoy recall = 100%
15:41:44 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
15:41:48 Initializing from normalized Laplacian + noise (using RSpectra)
15:42:16 Commencing optimization for 200 epochs, with 10459650 positive edges
15:42:16 Using rng type: pcg
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
15:43:22 Optimization finished
Guardado en reference_atlas/atlas_with_umap_model.rds -- las proximas corridas lo cargan directamente, sin recalcular.

Celulas propias por niche:

   Niche Nonniche 
    2123     1945 
Niche: 2123 celulas (1029 tumor, 1094 immune)
Non Niche: 1945 celulas (968 tumor, 977 immune)

========== Mapeando Niche sobre el atlas ==========
Normalizing query using reference SCT model
Only one SCT model detected; no need to select.
Projecting cell embeddings
Finding neighborhoods
Finding anchors
	Found 3512 anchors
Finding integration vectors
Finding integration vector weights
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
Predicting cell labels
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
  |                                                  | 0 % ~calculating  
Integrating dataset 2 with reference dataset
Finding integration vectors
Integrating data
  |++++++++++++++++++++++++++++++++++++++++++++++++++| 100% elapsed=09s  
Computing nearest neighbors
Running UMAP projection
16:31:54 Read 2123 rows
16:31:54 Processing block 1 of 1
16:31:54 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
16:31:54 Initializing by weighted average of neighbor coordinates using 1 thread
16:31:54 Commencing optimization for 67 epochs, with 63690 positive edges
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
16:31:54 Finished
Niche: distribucion de subclusters predichos del atlas:

       B cells    Endothelial     Epithelial    Fibroblasts Immune/Myeloid 
           197             60            867            262            507 
          Mast        T cells 
            22            208 

========== Mapeando Non Niche sobre el atlas ==========
Normalizing query using reference SCT model
Only one SCT model detected; no need to select.
Projecting cell embeddings
Finding neighborhoods
Finding anchors
	Found 3004 anchors
Finding integration vectors
Finding integration vector weights
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
Predicting cell labels
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
  |                                                  | 0 % ~calculating  
Integrating dataset 2 with reference dataset
Finding integration vectors
Integrating data
  |++++++++++++++++++++++++++++++++++++++++++++++++++| 100% elapsed=09s  
Computing nearest neighbors
Running UMAP projection
16:35:04 Read 1945 rows
16:35:04 Processing block 1 of 1
16:35:04 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
16:35:04 Initializing by weighted average of neighbor coordinates using 1 thread
16:35:04 Commencing optimization for 67 epochs, with 58350 positive edges
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
16:35:04 Finished
Non Niche: distribucion de subclusters predichos del atlas:

       B cells    Endothelial     Epithelial    Fibroblasts Immune/Myeloid 
           198             27            854            119            495 
          Mast         Muscle        T cells 
            31              1            220 

============================================================
LISTO:
  reference_atlas/query_niche_mapped.rds, query_nonniche_mapped.rds
  TABLE_reference_mapping_niche_per_cell.csv / _summary.csv
  TABLE_reference_mapping_nonniche_per_cell.csv / _summary.csv
  figures_reference_mapping/PROJECTION_niche_on_atlas.*
  figures_reference_mapping/PROJECTION_nonniche_on_atlas.*
  figures_reference_mapping/PROJECTION_tumor_subclusters_niche_vs_nonniche.*
============================================================




> source("62_reference_mapping_colored_background.R")

============================================================
LISTO:
  figures_reference_mapping/PROJECTION_colored_background_all4.pdf/.svg/.tiff
  figures_reference_mapping/PROJECTION_colored_background_malignancy.pdf/.svg/.tiff
============================================================


> source("63_reference_mapping_niche_status_malignancy.R")
Niveles de 'status' en niche_mapped: metastasis, nonmetastasis
Niveles de 'status' en nonniche_mapped: metastasis, nonmetastasis

Celulas por niche x status x compartment:
                          
                           Immune Tumor
  Niche - metastasis          507   497
  Niche - nonmetastasis       587   532
  Nonniche - metastasis       459   474
  Nonniche - nonmetastasis    518   494

Celulas TUMOR por los 8 grupos (niche x status x malignancy):
                                group8   n pct_of_tumor_cells
1       Niche - metastasis - Malignant 302          15.122684
2          Niche - metastasis - Normal 195           9.764647
3    Niche - nonmetastasis - Malignant 304          15.222834
4       Niche - nonmetastasis - Normal 228          11.417126
5    Nonniche - metastasis - Malignant 241          12.068102
6       Nonniche - metastasis - Normal 233          11.667501
7 Nonniche - nonmetastasis - Malignant 300          15.022534
8    Nonniche - nonmetastasis - Normal 194           9.714572

============================================================
LISTO:
  TABLE_reference_mapping_niche_status_malignancy_combined.csv
  TABLE_reference_mapping_tumor_group8_niche_status_malignancy_counts.csv
  figures_reference_mapping/PROJECTION_tumor_niche_status_malignancy.pdf/.svg/.tiff
  figures_reference_mapping/PROJECTION_immune_niche_status.pdf/.svg/.tiff
============================================================

source("64_integration_projection_liana_masopust.R")
=== PARTE A lista ===
Interacciones Bcell<->Tumor significativas: metastasis=7, nonmetastasis=4

N celulas TUMOR por grupo de region del atlas:
                                  
                                   Niche Nonniche
  Epithelial (esperado)              412      444
  Non-epithelial (T/Myeloid/Fibro)   617      524

Wilcoxon (Non-epithelial vs Epithelial), genes CAF/ECM:
    gene mean_epithelial mean_non_epithelial      p_value         padj
1 COL1A1      0.21343877         0.340484999 7.452609e-02 8.517267e-02
2 COL1A2      0.08498148         0.226400135 1.344632e-07 2.381201e-07
3 COL3A1      0.07225191         0.187524127 1.099424e-08 4.397697e-08
4    FN1      0.03339572         0.137612084 3.981119e-08 1.061632e-07
5  ACTA2      0.01100044         0.089689210 1.488251e-07 2.381201e-07
6  ITGB1      0.10320616         0.121384917 8.885566e-02 8.885566e-02
7    VIM      0.19732788         0.816913936 9.817902e-89 7.854322e-88
8 PDGFRB      0.00000000         0.007748479 3.981679e-03 5.308905e-03

=== PARTE B lista ===

=== PARTE C lista ===

============================================================
LISTO -- TODO:
  TABLE_liana_Bcell_interactions_meta_vs_nonmeta.csv
  TABLE_liana_Bcell_Tumor_pairs.csv
  TABLE_tumor_CAF_ECM_epithelial_vs_nonepithelial_wilcoxon.csv
  figures_liana/BARPLOT_Bcell_interactions_summary.*
  figures_liana/DOTPLOT_Bcell_Tumor_pairs.*
  figures_reference_mapping/VIOLIN_tumor_CAF_ECM_by_atlas_region.*
  figures_reference_mapping/PROJECTION_immune_masopust_celltype.*
============================================================
################################################################################################
> pak::pak("saezlab/liana") 

> source("65_liana_recompute_atlas_region.R")
Distribucion de liana_group (todas las celulas de Niche):

              Bcell             CD4 TFH             CD4 TH1            CD4 TH17 
                115                  84                  55                  50 
           CD4 Treg            CD8 LLEC            CD8 MPEC            CD8 SLEC 
                 44                   6                  25                  22 
      gamma delta T                MAIT          Monocyte14          Monocyte16 
                 24                  55                 178                  51 
           NK cells                 NKT         T activated          T effector 
                 18                  31                  80                   9 
           T memory             T naive                 TCM                 TEM 
                 53                   8                  25                  29 
            TEX int            TEX term                TPEX                 TRM 
                  6                   3                  27                  92 
               TSCM    Tumor-Epithelial Tumor-Nonepithelial 
                  4                 412                 617 

========== LIANA (cellphonedb) -- meta_niche_atlasRegion (1004 celulas) ==========
Warning: Assay RNA changing from Assay5 to Assay
Running LIANA with `liana_group` as labels!
`Idents` were converted to factor
Cell identities with less than 5 cells: CD8 LLEC were removed!Cell identities with less than 5 cells: T effector were removed!Cell identities with less than 5 cells: T naive were removed!Cell identities with less than 5 cells: TEX int were removed!Cell identities with less than 5 cells: TEX term were removed!
LIANA: LR summary stats calculated!
Now Running: Cellphonedb
|===================================================== |100% ~0 s remaining     Columnas devueltas por liana para 'meta_niche_atlasRegion': source, target, ligand.complex, ligand, receptor.complex, receptor, receptor.prop, ligand.prop, ligand.expr, receptor.expr, lr.mean, pvalue, condition

========== LIANA (cellphonedb) -- nonmeta_niche_atlasRegion (1119 celulas) ==========
Warning: Assay RNA changing from Assay5 to Assay
Running LIANA with `liana_group` as labels!
`Idents` were converted to factor
Cell identities with less than 5 cells: CD8 LLEC were removed!Cell identities with less than 5 cells: TEX int were removed!Cell identities with less than 5 cells: TEX term were removed!Cell identities with less than 5 cells: TSCM were removed!
LIANA: LR summary stats calculated!
Now Running: Cellphonedb
|===================================================== |100% ~0 s remaining     Columnas devueltas por liana para 'nonmeta_niche_atlasRegion': source, target, ligand.complex, ligand, receptor.complex, receptor, receptor.prop, ligand.prop, ligand.expr, receptor.expr, lr.mean, pvalue, condition

Columnas devueltas por liana (revisar nombre exacto de p-valor):
 [1] "source"           "target"           "ligand.complex"   "ligand"          
 [5] "receptor.complex" "receptor"         "receptor.prop"    "ligand.prop"     
 [9] "ligand.expr"      "receptor.expr"    "lr.mean"          "pvalue"          
[13] "condition"       
Usando columna de p-valor: pvalue

N interacciones significativas, Tumor-Epithelial vs Tumor-Nonepithelial:
                     
                      meta_niche_atlasRegion nonmeta_niche_atlasRegion
  Tumor-Epithelial                      2127                       902
  Tumor-Nonepithelial                   2261                      2268

N interacciones Bcell significativas (grouping actualizado): 3223

============================================================
LISTO:
  liana_results/TABLE_liana_cellphonedb_atlasRegion_combined.csv
  liana_results/TABLE_liana_Tumor_epithelial_vs_nonepithelial_pairs.csv
  liana_results/TABLE_liana_Bcell_pairs_atlasRegion.csv
  liana_results/liana_raw_meta_niche_atlasRegion.rds / nonmeta_niche_atlasRegion.rds
============================================================
============================================================
Warning messages:
1: In exec(output, ...) :
  1768 genes and/or 0 cells were removed as they had no counts!
2: In exec(output, ...) :
  1385 genes and/or 0 cells were removed as they had no counts!


#############################################################################################
> unique(atlas_meta$Immune_Classification)
> table(atlas_meta$atlas_classification[atlas_meta$atlas_classification == "B cells"],
      atlas_meta$Immune_Classification[atlas_meta$atlas_classification == "B cells"])
 [1] NA              "cDC"           "B cells"       "Plasma"       
 [5] "Mast"          "Macrophages"   "CD8T"          "Tcm"          
 [9] "Treg"          "Tfh"           "Naive"         "Dysfunctional"
[13] "Proliferating" "pDC"           "Mac/Mono/Neut" "CytotoxicT/NK"
[17] "CD14+ Mono"    "CD16+ Mono"   
                
                 B cells CD16+ Mono CD8T  cDC CytotoxicT/NK Dysfunctional
  Fibroblasts          0          0    0    0             0             0
  B cells           9059          4  112   44            17            38
  Endothelial          0          0    0    0             0             0
  Epithelial           0          0    0    0             0             0
  Immune/Myeloid       0          0    0    0             0             0
  Mast                 0          0    0    0             0             0
  Muscle               0          0    0    0             0             0
  T cells              0          0    0    0             0             0
                
                 Mac/Mono/Neut Macrophages Mast Naive  pDC Plasma Proliferating
  Fibroblasts                0           0    0     0    0      0             0
  B cells                    3           6   15   393  674   3577             3
  Endothelial                0           0    0     0    0      0             0
  Epithelial                 0           0    0     0    0      0             0
  Immune/Myeloid             0           0    0     0    0      0             0
  Mast                       0           0    0     0    0      0             0
  Muscle                     0           0    0     0    0      0             0
  T cells                    0           0    0     0    0      0             0
                
                  Tcm  Tfh Treg
  Fibroblasts       0    0    0
  B cells          41   32   52
  Endothelial       0    0    0
  Epithelial        0    0    0
  Immune/Myeloid    0    0    0
  Mast              0    0    0
  Muscle            0    0    0
  T cells           0    0    0


source("67_Bcell_vs_Plasma_fine_atlas_label.R")
Etiquetas finas en el atlas (n celulas):
atlas_fine
 (sin etiqueta fina) Epithelial (sin etiqueta fina) Fibroblasts 
                          61959                           21067 
                          Naive                   CytotoxicT/NK 
                          19057                           14390 
                           CD8T (sin etiqueta fina) Endothelial 
                          13891                           13396 
                  Dysfunctional                         B cells 
                          11328                           10903 
                     CD14+ Mono                     Macrophages 
                          10300                            9323 
                           Treg                   Mac/Mono/Neut 
                           7749                            7299 
                            Tcm                          Plasma 
                           5926                            5074 
                            cDC                             Tfh 
                           4999                            4676 
                     CD16+ Mono                   Proliferating 
                           3670                            3165 
                            pDC                            Mast 
                           2359                            1254 
     (sin etiqueta fina) Muscle 
                            230 

Bcell propias -- etiqueta fina del atlas segun sus 15 vecinos mas cercanos:
      niche        status                       pred_fine  n  pct
1     Niche    metastasis                          Plasma 33 55.0
2     Niche    metastasis                             pDC  9 15.0
3     Niche    metastasis                             cDC  8 13.3
4     Niche    metastasis                         B cells  7 11.7
5     Niche    metastasis  (sin etiqueta fina) Epithelial  1  1.7
6     Niche    metastasis                   Mac/Mono/Neut  1  1.7
7     Niche    metastasis                           Naive  1  1.7
8     Niche nonmetastasis                          Plasma 30 54.5
9     Niche nonmetastasis  (sin etiqueta fina) Epithelial 12 21.8
10    Niche nonmetastasis                             pDC  7 12.7
11    Niche nonmetastasis (sin etiqueta fina) Fibroblasts  2  3.6
12    Niche nonmetastasis                         B cells  2  3.6
13    Niche nonmetastasis (sin etiqueta fina) Endothelial  1  1.8
14    Niche nonmetastasis                             cDC  1  1.8
15 Nonniche    metastasis                          Plasma 46 59.7
16 Nonniche    metastasis                             cDC 13 16.9
17 Nonniche    metastasis                             pDC 12 15.6
18 Nonniche    metastasis  (sin etiqueta fina) Epithelial  4  5.2
19 Nonniche    metastasis                         B cells  1  1.3
20 Nonniche    metastasis                            Mast  1  1.3
21 Nonniche nonmetastasis                             pDC 13 34.2
22 Nonniche nonmetastasis                          Plasma  9 23.7
23 Nonniche nonmetastasis                             cDC  6 15.8
24 Nonniche nonmetastasis  (sin etiqueta fina) Epithelial  5 13.2
25 Nonniche nonmetastasis                         B cells  4 10.5
26 Nonniche nonmetastasis                   Mac/Mono/Neut  1  2.6

============================================================
LISTO:
  TABLE_immune_cells_atlas_fine_label_knn.csv
  TABLE_Bcell_atlas_fine_label_by_niche_status.csv
  TABLE_Bcell_marker_expression_by_atlas_fine_label.csv
  figures_reference_mapping/DOTPLOT_Bcell_markers_by_atlas_fine_label.*
  figures_reference_mapping/PROJECTION_Bcell_zoom_B_vs_Plasma.*
============================================================

> source("68_reference_mapping_fine_background_umaps.R")
Background categories (n atlas cells):
atlas_display
       T/NK  Epithelial  Mono/Macro Fibroblasts Endothelial     B cells 
      80182       61959       30592       21067       13396       10903 
     Plasma         cDC         pDC        Mast      Muscle 
       5074        4999        2359        1254         230 

Own cells per niche x status x compartment:
                          
                           Immune Tumor
  Niche - metastasis          507   497
  Niche - nonmetastasis       587   532
  Nonniche - metastasis       459   474
  Nonniche - nonmetastasis    518   494

Tumor cells per niche x status x malignancy:
                          
                           Malignant Normal
  Niche - metastasis             302    195
  Niche - nonmetastasis          304    228
  Nonniche - metastasis          241    233
  Nonniche - nonmetastasis       300    194

============================================================
DONE (figures_reference_mapping/):
  PROJECTION_fineBG_tumor_4groups
  PROJECTION_fineBG_immune_4groups
  PROJECTION_fineBG_immune_consensus_celltype_4groups
  PROJECTION_fineBG_tumor_plus_immune_4groups
  (each as .pdf / .svg / .tiff)
============================================================



> source("69_marker_dotplots_tumor_immune.R")
Cells per group:

     Tumor - Malignant         Tumor - Normal    Immune - Monocyte14 
                  1147                    850                    346 
        Immune - Bcell   Immune - T activated       Immune - CD4 TFH 
                   230                    156                    151 
          Immune - TRM          Immune - MAIT      Immune - CD4 TH17 
                   150                    104                    103 
   Immune - Monocyte16       Immune - CD4 TH1      Immune - T memory 
                   102                    101                     82 
     Immune - CD4 Treg           Immune - TEM           Immune - NKT 
                    75                     69                     64 
     Immune - CD8 SLEC           Immune - TCM          Immune - TPEX 
                    54                     53                     50 
     Immune - CD8 MPEC      Immune - NK cells Immune - gamma delta T 
                    45                     39                     37 
         Immune - TSCM    Immune - T effector       Immune - T naive 
                    14                     12                     10 
     Immune - CD8 LLEC       Immune - TEX int      Immune - TEX term 
                     8                      8                      8 

============================================================
DONE:
  figures_reference_mapping/DOTPLOT_markers_tumor_immune.*
  figures_reference_mapping/DOTPLOT_markers_tumor_8groups_vs_Bcell.*
  TABLE_marker_dotplot_tumor_immune_all_groups.csv
  TABLE_marker_dotplot_tumor_8groups_vs_Bcell.csv
============================================================

> source("70_cell_cell_interaction_liana_niche_status.R")
[Niche_metastasis] grupos quitados por tener < 10 celulas: CD4 TH17 (8), CD8 LLEC (4), T effector (4), T naive (3), TCM (8), TEX int (3), TEX term (1), TPEX (9)
[Niche_metastasis] 964 celulas, 19 grupos
Running LIANA with `liana_group` as labels!
`Idents` were converted to factor
LIANA: LR summary stats calculated!
Now Running: Cellphonedb
|===================================================== |100% ~0 s remaining     [Niche_metastasis] mediana nCount_RNA = 1050, mediana nFeature_RNA = 622
[Niche_nonmetastasis] grupos quitados por tener < 10 celulas: CD8 LLEC (2), Fibroblast (7), NK cells (7), T effector (5), T naive (5), TEM (9), TEX int (3), TEX term (2), TSCM (4)
[Niche_nonmetastasis] 1075 celulas, 19 grupos
Running LIANA with `liana_group` as labels!
`Idents` were converted to factor
LIANA: LR summary stats calculated!
Now Running: Cellphonedb
|===================================================== |100% ~0 s remaining     [Niche_nonmetastasis] mediana nCount_RNA = 794, mediana nFeature_RNA = 447
[Nonniche_metastasis] grupos quitados por tener < 10 celulas: CD4 TH1 (7), CD8 LLEC (1), CD8 MPEC (3), Fibroblast (5), gamma delta T (5), T effector (3), TEX term (3), TPEX (9), TSCM (2)
[Nonniche_metastasis] 895 celulas, 17 grupos
Running LIANA with `liana_group` as labels!
`Idents` were converted to factor
LIANA: LR summary stats calculated!
Now Running: Cellphonedb
|===================================================== |100% ~0 s remaining     [Nonniche_metastasis] mediana nCount_RNA = 630, mediana nFeature_RNA = 363
[Nonniche_nonmetastasis] grupos quitados por tener < 10 celulas: CD8 LLEC (1), Fibroblast (6), gamma delta T (8), NK cells (8), T naive (2), TEX int (2), TEX term (2), TSCM (8)
[Nonniche_nonmetastasis] 975 celulas, 19 grupos
Running LIANA with `liana_group` as labels!
`Idents` were converted to factor
LIANA: LR summary stats calculated!
Now Running: Cellphonedb
|===================================================== |100% ~0 s remaining     [Nonniche_nonmetastasis] mediana nCount_RNA = 500, mediana nFeature_RNA = 271

Interacciones significativas (p < 0.05) por condicion:
# A tibble: 4 × 4
  condition              tested significant pct_significant
  <fct>                   <int>       <int>           <dbl>
1 Niche_metastasis        48785       16807            34.5
2 Niche_nonmetastasis     40941       13508            33  
3 Nonniche_metastasis     13037        3750            28.8
4 Nonniche_nonmetastasis  35370       13512            38.2

Comparaciones entre condiciones (pares significativos):
                                    comparison                      class
1          Metastasis: A = Niche, B = Nonniche         Immune-immune only
2          Metastasis: A = Niche, B = Nonniche         Immune-immune only
3          Metastasis: A = Niche, B = Nonniche         Immune-immune only
4          Metastasis: A = Niche, B = Nonniche Tumor compartment involved
5          Metastasis: A = Niche, B = Nonniche Tumor compartment involved
6          Metastasis: A = Niche, B = Nonniche Tumor compartment involved
7     Niche: A = metastasis, B = nonmetastasis         Immune-immune only
8     Niche: A = metastasis, B = nonmetastasis         Immune-immune only
9     Niche: A = metastasis, B = nonmetastasis         Immune-immune only
10    Niche: A = metastasis, B = nonmetastasis Tumor compartment involved
11    Niche: A = metastasis, B = nonmetastasis Tumor compartment involved
12    Niche: A = metastasis, B = nonmetastasis Tumor compartment involved
13      Nonmetastasis: A = Niche, B = Nonniche         Immune-immune only
14      Nonmetastasis: A = Niche, B = Nonniche         Immune-immune only
15      Nonmetastasis: A = Niche, B = Nonniche         Immune-immune only
16      Nonmetastasis: A = Niche, B = Nonniche Tumor compartment involved
17      Nonmetastasis: A = Niche, B = Nonniche Tumor compartment involved
18      Nonmetastasis: A = Niche, B = Nonniche Tumor compartment involved
19 Nonniche: A = metastasis, B = nonmetastasis         Immune-immune only
20 Nonniche: A = metastasis, B = nonmetastasis         Immune-immune only
21 Nonniche: A = metastasis, B = nonmetastasis         Immune-immune only
22 Nonniche: A = metastasis, B = nonmetastasis Tumor compartment involved
23 Nonniche: A = metastasis, B = nonmetastasis Tumor compartment involved
24 Nonniche: A = metastasis, B = nonmetastasis Tumor compartment involved
   category n_pairs
1      Both     783
2    Only A     355
3    Only B     583
4      Both     486
5    Only A     218
6    Only B     329
7      Both    1818
8    Only A     940
9    Only B    1827
10     Both     602
11   Only A     390
12   Only B     442
13     Both    3070
14   Only A    1513
15   Only B    1830
16     Both     923
17   Only A     334
18   Only B     610
19     Both     682
20   Only A     296
21   Only B     507
22     Both     396
23   Only A     188
24   Only B     247

============================================================
LISTO:
  liana_results_v2/  (5 tablas)
  figures_liana/LIANA_v2_heatmap_source_target_by_condition.*
  figures_liana/LIANA_v2_tumor_vs_immune_partners.*
  figures_liana/LIANA_v2_tumor_Bplasma_pairs.*
  figures_liana/LIANA_v2_condition_comparison.*
============================================================
Warning messages:
1: In exec(output, ...) :
  1839 genes and/or 0 cells were removed as they had no counts!
2: In exec(output, ...) :
  1449 genes and/or 0 cells were removed as they had no counts!
3: In exec(output, ...) :
  2542 genes and/or 0 cells were removed as they had no counts!
4: In exec(output, ...) :
  2413 genes and/or 0 cells were removed as they had no counts!


> source("71_liana_families_tumor_immune_pairings.R")
Grupos de cada conjunto:
  Tumor (2): Tumor-Malignant, Tumor-Normal
  Immune (all) (19): Bcell, CD4 TFH, CD4 TH1, CD4 TH17, CD4 Treg, CD8 MPEC, CD8 SLEC, gamma delta T, MAIT, Monocyte14, Monocyte16, NK cells, NKT, T activated, T memory, TCM, TEM, TPEX, TRM
  T cells (15): CD4 TFH, CD4 TH1, CD4 TH17, CD4 Treg, CD8 MPEC, CD8 SLEC, gamma delta T, MAIT, NKT, T activated, T memory, TCM, TEM, TPEX, TRM
  Plasma/B (1): Bcell
  Monocytes (2): Monocyte14, Monocyte16
  Fibroblast (1): Fibroblast

Condiciones en las que existe el grupo Fibroblast:
# A tibble: 4 × 2
  condition              fibroblast_present
  <fct>                  <lgl>             
1 Niche_metastasis       TRUE              
2 Niche_nonmetastasis    FALSE             
3 Nonniche_metastasis    FALSE             
4 Nonniche_nonmetastasis FALSE             

Prefijos de gen mas representados en pares significativos tumor <-> immune (pista para anadir familias en FAMILIES):
   prefix n_genes n_pairs
1      CD      42     164
2    ITGA       8     159
3     COL      33     126
4    ITGB       6      88
5     HLA      17      52
6     SDC       4      48
7    LAMA       5      34
8    EGFR       1      32
9     LRP       5      32
10   ADAM       5      30
11   CALM       3      30
12     IL      14      28
13  ITGAV       1      25
14   LAMB       3      24
15   THBS       3      20
16  NOTCH       4      19
17   TGFB       2      19
