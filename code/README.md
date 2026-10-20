# Code Directory Overview

This directory contains scripts for processing, quality control, clustering, differential expression analysis, gene set enrichment, and visualization of spatial transcriptomics data.

The analysis is organized into numbered folders that broadly follow the project workflow. Each folder contains scripts for a specific analysis step or downstream task.

**Note:** Not all scripts in this directory were used in the final analysis reported in the manuscript. Some scripts were developed during the initial exploratory phase or for evaluating alternative models. These are retained in `archive` folder and are not part of the main analysis.

## Directory Structure

### `01c_spaceranger_final_dataset/`

Contains scripts and/or files associated with the SpaceRanger processing step. This also contains scripts for `spaceranger_segmentation`.

### `02_build_spe/`

Contains scripts for building the spatial experiment (SPE) object and performing initial quality control.

-   `01_build_spe`: Build the SPE object.
-   `02_scran_explorartory_QC`: Perform processing and quality control using `scran`.
-   `03_SpotSweeper`: Perform spot-level quality control using SpotSweeper.
-   `04_QC_spe`: Perform additional quality control.

**Additional folders:**

-   `02a_marker_genes/`: Marker-related analyses from the initial phase of the project.
-   `02b_multi_gene/`: Multigene analyses from the initial phase of the project.

The `02b_markers/` and `02c_multigene/` folders contain scripts developed during the initial exploratory phase. They are retained for reference and may be useful for understanding earlier analytical approaches.

### `03_preQC_spatialLIBD_app/`

Contains scripts and supporting files for the pre-QC `spatilalLIBD` app, used to explore and review the data before downstream processing.

### `04_spe_correct_cluster/`

Contains scripts for preprocessing, dimensionality reduction, clustering, pseudobulk modeling, and spatial registration.

-   `01_preprocess`: Perform dimensionality reduction using HVG, PCA, UMAP, and t-SNE; apply Harmony correction; and generate corrected embeddings.
-   `02_plot_pca_harmony_reduced_dims`: Visualize reduced-dimensional representations of the data.
-   `05_BayesSpace_offset`: Perform spatial clustering using BayesSpace.
-   `06_add_cluster`: Add cluster assignments to the `spe` object.
-   `07_model_pseudbulk`: Run `spatialLIBD::registration_wrapper` to get layer modeling and pseudobulk data
-   `08_spatial_registration*`: Perform spatial registration analyses; scripts used in the final analysis:
    -   `08_spatial_registration_DLPFC`
    -   `08c_spatial_registration_by_dx`
    -   `08d_spatial_registration_offset_k09`

### `05_postQC_spatialLIBD_app/`

Contains scripts and supporting files for the post-QC `spatilalLIBD` app, used to review the data following quality control and layer-level data.

### `06_diffeerntial_expression/`

Contains the main differential expression (DE) analysis workflow, including pseudobulk object generation, covariate evaluation, differential expression modeling, gene set enrichment, and visualization.

#### Pseudobulk Generation

-   `01_create_pseudobulk_data`: Script to create pseudobulk objects for downstream differential expression analyses.
-   `01d_pseudobulk_vmf`: A quick-run script containing the final data used for pseudobulk analysis and domain-wise `voomLmFit` results for `LSIM` model. The `LSIM` design model used in the manuscript is also implemented in `03d_voomLmFit`.
-   `01_test_WM_domains`: script to check WM annotations

#### Covariate Analysis and Model Evaluation

-   `02_covariate analysis`: Script related to covariate analysis.
-   `02b_CCA_variancePartition_LAM`: Perform covariate contribution and variance partitioning analyses for LAM.
-   `02b_CCA_variancePartition_LSIM`: Perform covariate contribution and variance partitioning analyses for LSIM.
-   `02d_var_partition_analysis`: Summarize and visualize `mean` metric variance contibution of covariates per spatial domains (SpDs) using heatmap.
-   `02e_covariate_QC`: Generate covariate-related quality control figures for the manuscript.
-   `04_explore_expr_variability`: Explore gene expression variability using plots such as PCA and density plots to assess the variance explained by different covariates. These analyses informed model selection.
-   `04b_explore_SpD_plots`: Perform similar exploratory analyses of gene expression variability by SpD.

#### Differential Expression (DE) Modeling

-   `03d_voomLmFit`: Fit the LSIM DE model using `voomLmFit`.
-   `03i_layer_adjusted_vmf_covars`: Perform DE modeling using LAM.

#### Gene Set Enrichment and Visualization

-   `09b_GO_voomLmFit`: Perform Gene Ontology (GO) enrichment analysis for LSIM.
-   `09c_GO_LA_with_covars`: Perform GO enrichment analysis for LAM.
-   `10f_cleaningY_manuscript`: Clean and prepare LAM and LSIM plots for the manuscript.
-   `13c_degs_vs_literature_ASD_genes.R`: Assess the overlap between differentially expressed genes (DEGs) and genes
-   `14_volcano_plots`: Generate volcano plots for LAM and LSIM.
-   `15_custom_GO_heatmap_LSIM`: Generate custom GO enrichment heatmaps for LSIM.
-   `15b_custom_GO_heatmap_LAM`: Generate custom GO enrichment heatmaps for LAM.
-   `16_escheR_spotplots`: Generate spot plots using escheR.

### `07_iSEE_app/`

Contains scripts and supporting files for the pseudobulk application used to explore and visualize pseudobulk analysis results.

### `08_nuclei_counts/`

Contains scripts for counting nuclei and visualizing nuclei distributions within spots and neuropil regions.

### `10_neuropil_DE analysis/`

Contains the differential expression workflow for neuropil spots. The workflow applies LAM and LSIM to neuropil data and includes:

-   Pseudobulk object generation.
-   Differential expression analysis using LAM and LSIM.
-   Gene Ontology (GO) enrichment analysis.
-   Volcano plot generation.
