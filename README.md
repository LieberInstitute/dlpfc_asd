# DLPFC ASD

## Overview

Welcome to the `DLPFC_ASD` project! 🧠

## Study Design

<img src="img/DLPFC_ASD_GA.png" width="1000px" align="left"/>


## Interactive Websites

We provide the following interactive websites to explore the DLPFC ASD data:

-   DLPFC_ASD_Post_QC spatialLIBD app

-   DLPFC_ASD iSEE app

All of these interactive websites are powered by open source software, namely:

-   🔭 [`spatialLIBD`](https://doi.org/10.1186/s12864-022-08601-w) See [spatialLIBD website](https://research.libd.org/spatialLIBD/) for more information
-   👀 [`iSEE`](https://doi.org/10.12688%2Ff1000research.14966.1)

## Data & Code avalibility

Data and code for this project are available on [Github](https://github.com/LieberInstitute/dlpfc_asd).

Organization of code, data, and plots follows our team's [project template](https://github.com/LieberInstitute/template_project).

## Main Data

### Visium CytAssist

**SpatialExperiment**

-   Raw version: `processed-data/02_build_spe/04_QC_spe/final_dataset/QC_final_spe_raw_app.rds`

-   Post-QC version: `processed-data/04_spe_correct_cluster/final_dataset/sce_ASD`

```         
## Load HD5F sce
sce <- HDF5Array::loadHDF5SummarizedExperiment(here::here("processed-data", "04_spe_correct_cluster", "final_dataset", "sce_ASD"))
# class: SpatialExperiment 
# dim: 
```

**Input files**

-   `raw-data/sample_info`: metadata about samples.

-   `raw-data/images`: `tif` images used for running `SpaceRanger`.

-   `raw-data/FASTQ`: FASTQ files

**SpaceRanger files**

-   `processed-data/images`: `json` images used for running `SpaceRanger`.

-   `processed-data/01c_spaceranger`: `SpaceRanger` output files for final set of 16 samples.

**Modelling Pseudobulk data**

-   modeling_results: `processed-data/04_spe_correct_cluster/final_dataset/07_model_pseudobulk/BayesSpace_PCA_Harmony/`

-   pseudobulk_data: `processed-data/06_differential_expression/01_pseudobulk_data/final_dataset/QC_final_dataset_summed_k11.rds`

**DE analysis data**

-   LAM: `processed-data/06_differential_expression/03i_layer_adjusted_vmf_covars/post_drop/tt_diagnosis_only.rds`

-   LSIM: `processed-data/06_differential_expression/03d_voomLmFit/post_drop`

## Internal

-   JHPCE location: `/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd`.
