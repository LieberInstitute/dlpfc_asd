# DLPFC ASD

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25099406.svg)](https://doi.org/10.5281/zenodo.25099406)

## Overview

Welcome to the `DLPFC_ASD` project! 🧠

In this work, we investigated spatially resolved molecular alterations in the
dorsolateral prefrontal cortex (dLPFC) of individuals with autism spectrum
disorder (ASD) compared with neurotypical controls (NTC) using 10x Genomics
Visium CytAssist. We identified spatial domains (SpDs) to generate a
layer-resolved molecular map of the dLPFC. We then performed pseudobulk
differential expression analyses at both the cortex-wide and SpD
laminar-specific levels. This framework enabled the characterization of baseline
ASD-NTC differences across the cortex together with SpD-specific alterations in
gene expression associated with mitochondrial ratio (MitoRatio) in ASD.

This work is being was performed by members of [Stephanie C.
Page](https://www.libd.org/team/stephanie-cerceo-page-phd/), [Leonardo
Collado-Torres](http://lcolladotor.github.io/), [Kristen R.
Maynard](https://www.libd.org/team/kristen-maynard-phd/) and [Keri
Martinowich](https://www.libd.org/team/keri-martinowich-phd/), teams at the
[Lieber Institute for Brain Development](libd.org).

This project involves the GitHub repository
[LieberInstitute/dlpfc_asd](https://github.com/LieberInstitute/dlpfc_asd).

Thank you for your interest in our work!

## Study Design

<img src="img/DLPFC_ASD_GA.png" width="1000px" align="left"/>

**Overview of spatial transcriptomic study design and differential expression
(DE) workflow.** **(A)** Study design showing human dorsolateral prefrontal
cortex (dLPFC) tissue sampling from 8 neurotypical control (NTC) and 8 autism
spectrum disorder (ASD) donors, hematoxylin and eosin (H&E) staining, and
spatial transcriptomic profiling using 10x Genomics Visium CytAssist (scale bar
= 2 mm). **(B)** Representative granular cortex region showing annotated laminar
spatial domains (SpDs). **(C)** Spatial registration of the study dataset to a
manually annotated dLPFC spatial transcriptomic reference dataset from [Maynard,
Collado-Torres et al., 2021,
*NatNeuro*](https://doi.org/10.1038/s41593-020-00787-0), visualized as a
registration heatmap. **(D)** Mean mitochondrial ratio (MitoRatio) across SpDs,
stratified by diagnosis. Points represent the mean MitoRatio across donors
within each diagnosis group, and shaded ribbons indicate standard error of the
mean (SEM). **(E)** Schematic of the pseudobulk DE framework, where spatial
transcriptomic counts were aggregated by donor within each SpD. The layer
adjusted model (LAM) was used to identify baseline ASD–NTC differences across
the cortex. **(F)** Schematic of the layer specific interaction model (LSIM)
pseudobulk DE framework used to test whether the relationship between gene
expression and increasing MitoRatio differed between ASD and NTC samples.
Representative regression plots display covariate-adjusted gene expression
values against MitoRatio with separate fitted regression lines for ASD and NTC
samples.

## Interactive Websites

We provide the following interactive websites to explore the DLPFC ASD data:

-   🔭 [DLPFC_ASD](https://interactive.libd.org/DLPFC_ASD/): Visium v2 data for
    16 samples post-QC w/ clustering and modeling results.

-   🔭 [DLPFC_ASD_PreQC](https://interactive.libd.org/DLPFC_ASD_preQC/): Visium
    v2 data for 16 samples pre-QC drops (including out-tissue spots).

-   👀
    [DLPFC_ASD_pseudobulk](https://interactive.libd.org/DLPFC_ASD_pesudobulk/):
    Visium v2 pseudobulked data used for differential expression(DE) analysis.

All of these interactive websites are powered by open source software, namely:

-   🔭 [`spatialLIBD`](https://doi.org/10.1186/s12864-022-08601-w) See
    [spatialLIBD website](https://research.libd.org/spatialLIBD/) for more
    information
-   👀 [`iSEE`](https://doi.org/10.12688%2Ff1000research.14966.1)

### Local `spatialLIBD` apps

If you are interested in running the
[`spatialLIBD`](https://doi.org/10.1186/s12864-022-08601-w) applications
locally, you can do so thanks to the
[`spatialLIBD::run_app()`](http://research.libd.org/spatialLIBD/reference/run_app.html),
which you can also use with your own data as shown in our [vignette for publicly
available datasets provided by 10x
Genomics](http://bioconductor.org/packages/release/data/experiment/vignettes/spatialLIBD/inst/doc/TenX_data_download.html).

```         
## Run this web application locally with:
spatialLIBD::run_app()
## You could also use spatialLIBD::run_app() to visualize your
## own data given some requirements described
## in detail in the package vignette documentation
## at http://research.libd.org/spatialLIBD/.
```

## Contact

We value public questions, as they allow other users to learn from the answers.
If you have any questions, please ask them at
[LieberInstitute/dlpfc_asd/issues](https://github.com/LieberInstitute/dlpfc_asd/issues).
Thank you again for your interest in our work!

## Citing our work

Please cite our [pre-print]() if you use data from this project.

> Convergent metabolic and synaptic dysfunction across cortical layers in autism
> spectrum disorder Beau A. Oster, Manisha Barse, Sarah E. Maguire, Svitlana V.
> Bach, Ishbel Del Rosario Alvia, Alexis R. Papariello, Ruth Zhang, Seyun Oh,
> Nicholas J. Eagles, Madeline R. Valentine, Yufeng Du, Annie B. Nguyen, Ryan A.
> Miller, Joel E. Kleinman, Thomas M. Hyde, Keri Martinowich, Kristen R.
> Maynard, Leonardo Collado-Torres, Stephanie C. Page *BioRXiv* (2026)., doi:()

Below is the citation in [`BibTeX`](http://www.bibtex.org/) format.

``` bibtex
@article{OsterandBarse2026paper,
  author  = {Beau A. Oster and Manisha Barse and Sarah E. Maguire and Svitlana V. Bach and Ishbel Del Rosario Alvia and Alexis R. Papariello and Ruth Zhang and Seyun Oh and Nicholas J. Eagles and Madeline R. Valentine and Yufeng Du and Annie B. Nguyen and Ryan A. Miller and Joel E. Kleinman and Thomas M. Hyde and Keri Martinowich and Kristen R. Maynard and Leonardo Collado-Torres and Stephanie C. Page},
  title   = {Convergent metabolic and synaptic dysfunction across cortical layers in autism spectrum disorder},
  journal = {BioRXiv},
  year    = {2026},
  doi     = {doi},
  url     = {https://doi.org/doi}
}
```

### Cite `spatialLIBD`

Below is the citation output from using `citation('spatialLIBD')` in R. Please
run this yourself to check for any updates on how to cite **spatialLIBD**.

``` r
print(citation("spatialLIBD")[1], bibtex = TRUE)
#> Pardo B, Spangler A, Weber LM, Hicks SC, Jaffe AE, Martinowich K,
#> Maynard KR, Collado-Torres L (2022). "spatialLIBD: an R/Bioconductor
#> package to visualize spatially-resolved transcriptomics data." _BMC
#> Genomics_. doi:10.1186/s12864-022-08601-w
#> <https://doi.org/10.1186/s12864-022-08601-w>,
#> <https://doi.org/10.1186/s12864-022-08601-w>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Article{,
#>     title = {spatialLIBD: an R/Bioconductor package to visualize spatially-resolved transcriptomics data},
#>     author = {Brenda Pardo and Abby Spangler and Lukas M. Weber and Stephanie C. Hicks and Andrew E. Jaffe and Keri Martinowich and Kristen R. Maynard and Leonardo Collado-Torres},
#>     year = {2022},
#>     journal = {BMC Genomics},
#>     doi = {10.1186/s12864-022-08601-w},
#>     url = {https://doi.org/10.1186/s12864-022-08601-w},
#>   }
```

Please note that the `spatialLIBD` was only made possible thanks to many other R
and bioinformatics software authors, which are cited either in the vignettes
and/or the paper(s) describing the package.

## Data & Code availibility

Data and code for this project are available on
[Github](https://github.com/LieberInstitute/dlpfc_asd).

Organization of code, data, and plots follows our team's [project
template](https://github.com/LieberInstitute/template_project).

Processed data are available through Gene Expression Omnibus (GEO) under
accession X, and raw data are available through the National Institute for
Mental Health Data Archive (NDA) under study ID
[3347](https://dx.doi.org/10.15154/we0x-qc56).

Processed data files (R objects) used to make the interactive apps (logcounts
only)

R objects with both the counts and logcounts can be downloaded through the
[fetch_data()](https://research.libd.org/spatialLIBD/reference/fetch_data.html)
function from [spatialLIBD website](https://research.libd.org/spatialLIBD/)
v1.23.1 or newer.

## Data Access

We highly value open data sharing and believe that doing so accelerates science,
as was the case between our
[`HumanPilot`](https://doi.org/10.1038/s41593-020-00787-0) and the external
[`BayesSpace`](https://doi.org/10.1038/s41587-021-00935-2) projects, documented
[on this slide](https://speakerdeck.com/lcolladotor/hca-la-2022?slide=18).

### Processed Data

[`spatialLIBD`](https://doi.org/10.1186/s12864-022-08601-w) also allows you to
access the data from this project as ready to use R objects. That is, a:

-   [`SpatialExperiment`] object for the Visium v2 samples (n = 16).

You can use the
[`zellkonverter`](https://bioconductor.org/packages/zellkonverter/) Bioconductor
package to convert any of them into Python
[`AnnData`](https://anndata.readthedocs.io/en/latest/) objects. If you browse
our code, you can find examples of such conversions.

If you are unfamiliar with these tools, you might want to check the [LIBD rstats
club](http://research.libd.org/rstatsclub/#.Y4hWlOzMJUM) (check and search
keywords on the
[schedule](https://docs.google.com/spreadsheets/d/1is8dZSd0FZ9Qi1Zvq1uRhm-P1McnJRd_zxdAfCRoMfA/edit?usp=sharing))
videos and resources.

#### Installing spatialLIBD

Get the latest stable `R` release from [CRAN](http://cran.r-project.org/). Then
install `spatialLIBD` from [Bioconductor](http://bioconductor.org/) with the
following code:

``` r
## Install BiocManager in order to install Bioconductor packages properly
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}

## Check that you have a valid R/Bioconductor installation
BiocManager::valid()

## Now install spatialLIBD from Bioconductor
## (this version has been tested on macOS, winOS, linux)
BiocManager::install("spatialLIBD")

## If you need the development version from GitHub you can use the following:
# BiocManager::install("LieberInstitute/spatialLIBD")
## Note that this version might include changes that have not been tested
## properly on all operating systems.
```

**Access data with spatialLIBD**

```         
spe_dlpfc_asd_path <- spatialLIBD::fetch_data(type ="DLPFC_ASD_Visium_v2")
spe_dlpfc_asd_path <- unzip(spe_dlpfc_asd_path, exdir = tempdir())
spe_dlpfc_asd <- HDF5Array::loadHDF5SummarizedExperiment(
  file.path(tempdir(), "spe_ASD_offset")
)
# dim: 18019 66097 
# lobstr::obj_size(spe_dlpfc_asd) #194.09MB
# sum(file.info(spe_dlpfc_asd_path)$size) / 1024^3# 3.015207GB

## layer-adjusted model pseudobulk
spe_LAM_pb <- spatialLIBD::fetch_data(type ="DLPFC_ASD_Visium_v2_pseudobulk_LAM")
# dim: 14184 144 
# lobstr::obj_size(spe_LAM_pb) #20.90 MB

## layer-specific interaction model (LSIM) pseudobulk
spe_LSIM_pb <- spatialLIBD::fetch_data(type ="DLPFC_ASD_Visium_v2_pseudobulk_LSIM")
# dim: 14184 144 
# lobstr::obj_size(spe_LSIM_pb) #26.03 MB
```

### Installation and Requirements

All software versions are listed in log files. The R session information was
automatically generated with `sessioninfo::session_info()`.

The code repo can be downloaded via `git clone` to a normal desktop, this may
take up to an hour given it's size.

NOTE this code is specialized for this project's data, and will need to be
adapted to run on other datasets.

## Funding

This project was supported by R01MH126393 (KM) and the [Lieber Institute for
Brain Development](https://www.libd.org/).

## Main Data

### Visium CytAssist

**SpatialExperiment**

-   Raw version:
    `processed-data/02_build_spe/04_QC_spe/final_dataset/QC_final_spe_raw_app.rds`

-   Post-QC version: `processed-data/04_spe_correct_cluster/spe_ASD_offset`

```         
## Load HD5F sce
sce <- HDF5Array::loadHDF5SummarizedExperiment(here::here("processed-data", "04_spe_correct_cluster", "spe_ASD_offset"))
# class: SpatialExperiment 
# dim: 18019 66097 
```

### Files [DLPFC_ASD](https://github.com/LieberInstitute/dlpfc_asd)

-   `code`: R, python, and shell scripts for running various analyses.
-   `plots`: plots generated by analysis scripts in `.pdf` or `.png` format.
-   `processed-data`: processed data and intermediate outputs generated by the
    analysis scripts.
-   `raw-data`: FASTQ files, tissue images used for `SpaceRanger` processing,
    and sample metadata.

This GitHub repository is organized along the [*R/Bioconductor-powered Team Data
Science* group
guidelines](https://lcolladotor.github.io/bioc_team_ds/organizing-your-work.html#.Yaf9fPHMIdk).
It aims to follow the
[LieberInstitute/template_project](https://github.com/LieberInstitute/template_project)
structure.

**Input files**

-   `raw-data/sample_info`: metadata about samples.

-   `raw-data/images`: `tif` images used for running `SpaceRanger`.

-   `raw-data/FASTQ`: FASTQ files

**SpaceRanger files**

-   `processed-data/images`: `json` images used for running `SpaceRanger`.

-   `processed-data/01c_spaceranger`: `SpaceRanger` output files for final set
    of 16 samples.

**Modeling Pseudobulk data**

-   modeling_results:
    `processed-data/04_spe_correct_cluster/07_model_pseudobulk_offset/BayesSpace_PCA_Harmony/`

-   pseudobulk_data:
    `processed-data/06_differential_expression/01_pseudobulk_data/offset/offset_summed_k09.rds`

**DE analysis data**

-   LAM:
    `processed-data/06_differential_expression/03i_layer_adjusted_vmf_covars/offset/tt_diagnosis_only.rds`.
    Related to supplemental table S2.

-   LSIM: `processed-data/06_differential_expression/03d_voomLmFit/offset/`.
    Related to supplemental table S4.

### Other related files

-   Reference transcriptome from 10x Genomics:
    `/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2024-A/`

## Internal

-   JHPCE location: `/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd`.
