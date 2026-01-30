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
spe <- readRDS("spe_shiny.rds")
message("Finished loading spe data")
# assays(spe) <- assays(spe)["logcounts"]
## k11 pseudobulk +modeling data
spe_pb_k11 <- readRDS("spe_pseudobulk-BayesSpace_PCA_Harmony_k11.rds")
## define spatialLIBD column
spe_pb_k11$spatialLIBD <- spe_pb_k11$BayesSpace_PCA_Harmony_k11

modeling_results_k11 <- readRDS("modeling_results-BayesSpace_PCA_Harmony_k11.rds")
sig_genes_k11 <- readRDS("sig_genes_k11.rds")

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
    "scran_qc_anno",
    "ss_qc_anno", #vars[grep("^ss_", vars)],
    "qc_anno_all",#vars[grep("^qc_", vars)],
    "local_outliers",
    "sample_processing",
    sprintf("BayesSpace_PCA_Harmony_k%02d", 2:28) #,
    #sprintf("BayesSpace_Markers_k%02d", c(2,11))
)

spatialLIBD::run_app(
    spe = spe,
    sce_layer = spe_pb_k11,
    modeling_results = modeling_results_k11,
    sig_genes = sig_genes_k11,
    spe_discrete_vars = spe_discrete_vars,
    spe_continuous_vars = c(
        "sum_umi",
        "sum_gene",
        "expr_chrM",
        "expr_chrM_ratio",
        "edge_distance"
    ),
    default_cluster = "BayesSpace_PCA_Harmony_k11",
    docs_path = "www"
)



## Note. If fails to read the rds object, go to Session Menu -> Set Working Directory -> To source File location
