library("spatialLIBD")
library("markdown")
library("here")

# CODE TO WRAP THE SPE WITH IN-TISSUE AND OUT-TISSUE SPOTS NONE FILTERED

## To install new spatialLIBD 1.15.4 (development version):
## .    https://bioconductor.org/packages/devel/data/experiment/html/spatialLIBD.html

## spatialLIBD uses golem.
## Golem is a framework for building production-grade shiny applications
options("golem.app.prod" = TRUE)

## You need this to enable shinyapps to install Bioconductor packages
options(repos = BiocManager::repositories())

#### load data ####
## main spe object
spe <- readRDS("spe_ASD_app.rds")
message("Finished loading spe data")

## k09 pseudobulk +modeling data
spe_pb_k09 <- readRDS("spe_pseudobulk-BayesSpace_PCA_Harmony_k09.rds")
## define spatialLIBD column
spe_pb_k09$spatialLIBD <- spe_pb_k09$BayesSpace_SVGm_k09

modeling_results_k09 <- readRDS("modeling_results-BayesSpace_PCA_Harmony_k09.rds")
sig_genes_k09 <- readRDS("sig_genes_k09.rds")

## Quickly explore the data
vars <- colnames(colData(spe))
colnames(colData(spe)) <- vars <- gsub("X10x", "10x", vars)
#vars
#colnames(colData(spe))
#getwd()

spe_discrete_vars = c(
    "ManualAnnotation",
    "in_tissue",
    vars[grep("^10x_", vars)],
    vars[grep("^scran_", vars)],
    #"edge_spots",
    "scran_low_lib_size_edge",
    "qc_anno",
    "scran_qc_anno",
    "ss_qc_anno", #vars[grep("^ss_", vars)],
    "qc_anno_all",#vars[grep("^qc_", vars)],
    "local_outliers",
    sprintf("BayesSpace_PCA_Harmony_k%02d", 2:28) #,
    #sprintf("BayesSpace_Markers_k%02d", c(2,11))
)

spatialLIBD::run_app(
    spe = spe,
    sce_layer = spe_pb_k09,
    modeling_results = modeling_results_k09,
    sig_genes = sig_genes_k09,
    spe_discrete_vars = spe_discrete_vars,
    spe_continuous_vars = c(
        "sum_umi",
        "sum_gene",
        "expr_chrM",
        "expr_chrM_ratio",
        "edge_distance"
    ),
    default_cluster = "BayesSpace_PCA_Harmony_k09",
    docs_path = "www"
)



## Note. If fails to read the rds object, go to Session Menu -> Set Working Directory -> To source File location
