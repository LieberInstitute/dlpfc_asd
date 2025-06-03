library("spatialLIBD")
library("HDF5Array")
library("muscat")
library("scater")
library("compositions")
library("tidyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
#spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe))

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$Visium_Reagent <- ifelse(spe$sample_id %in% problematic_samples, "lot_2", "lot_1")
spe$Visium_Reagent <- as.factor(spe$Visium_Reagent)

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL

cluster_var <- 'BayesSpace_PCA_Harmony_k12'
colData(spe)$cluster_id <- colData(spe)[[cluster_var]]

rowData(spe)$is_mito <- seqnames(spe) == "chrM"

stopifnot("cluster_id" %in% colnames(colData(spe)))
stopifnot('sample_id' %in% colnames(colData(spe)))
spe <- as(spe, "SingleCellExperiment")

# table(spe[[cluster_var]])

# Br1204 Br2239 Br2371 Br2701 Br2708 Br5311 Br5558 Br5572 Br5586 Br6197 Br6279
#   4171   3954   4731   3840   3808   4219   4060   4627   4639   4363   4633
# Br8007 Br8218 Br8469 Br8545 Br8580
#   3845   3496   4371   4494   4570

# t(table(spe$BayesSpace_PCA_Harmony_k12, spe$sample_id))

#### pseudobulk ####
message(Sys.time(), " make pseudobulk object on ", cluster_var)
class(spe)

spe_pseudo_muscat <- aggregateData(
    spe,
    by = c("cluster_id", "sample_id")
)

##run
# slurmjobs::job_single('01_create_pseudobulk_data', create_shell = TRUE, memory = '25G', command = "Rscript 01_create_pseudobulk_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
