## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/devel/code/05_spe_correct_cluster/08_model_pseudobulk.R - Louise Huuki-Myers,September 2024
## Run spatialLIBD::registration_wrapper to get layer modeling and pseudobulk data


## Required libraries
library("here")
library("sessioninfo")
library("SpatialExperiment")
library("spatialLIBD")
library("HDF5Array")
library("getopt")

# Import command-line parameters
spec <- matrix(
    c("cluster", "i", "1", "character", "Name of cluster"),
    ncol = 5,
    byrow = TRUE
)
opt <- getopt(spec)
#opt = list(cluster= "BayesSpace_Markers")

# cluster_type <- "BayesSpace_SVGm"
cluster_type <- opt$cluster

data_dir <- here("processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "07_model_pseudobulk",
    cluster_type)
if (!dir.exists(data_dir))
    dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)


## Choose k
k <- as.numeric(# Only one of these environment variables will be defined, so grab the defined one (handle SGE or SLURM)
    paste0(
        Sys.getenv("SLURM_ARRAY_TASK_ID"),
        Sys.getenv("SGE_TASK_ID")
    ))
k_nice <- sprintf("%02d", k)

message("k:", k_nice)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "test_probeset", "spe_ASD"))

cluster_var <- sprintf("%s_k%02d", cluster_type, k)

#### Run Spatial Registration Function ####
message(Sys.time(), " - Running Spatial Registration on: ", cluster_var)
stopifnot(cluster_var %in% colnames(colData(spe)))

modeling_results <- registration_wrapper(
    sce = spe,
    var_registration = cluster_var,
    var_sample_id = "sample_id",
    covars = c("age", "diagnosis"),
    ## cannot apply covars to sex and race it has only 1 level run into contrast matrix error
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    # suffix = k_nice,
    min_ncells = 10,
    pseudobulk_rds_file = here(data_dir, sprintf("spe_pseudobulk-%s.rds", cluster_var))
)

message(Sys.time(), " - Saving Data")
saveRDS(modeling_results, file = here(data_dir, sprintf("modeling_results-%s.rds", cluster_var)))

# slurmjobs::job_single('07_model_pseudobulk', create_shell = TRUE, memory = '25G', command = "Rscript 07_model_pseudobulk.R")

# slurmjobs::array_submit(name = "07_model_pseudobulk", task_ids = c(2), submit = TRUE)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
