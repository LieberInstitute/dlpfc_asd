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

# Convert relevant variables
spe$diagnosis <- factor(spe$diagnosis, levels = c("Control", "Autism"))
spe$age <- as.numeric(spe$age)
spe$pmi <- as.numeric(spe$pmi)
cluster_var <- 'BayesSpace_PCA_Harmony_k12'
colData(spe)$cluster_id <- colData(spe)[[cluster_var]]
colData(spe)$sample_id <- as.factor(colData(spe)$sample_id)  # ensure it's factor
colData(spe)$group_id <- as.factor(colData(spe)$diagnosis)

#### Prep for mucat pseudobulk ####
# After aggregation with muscat::aggregateData(), spe_pseudo_muscat loses the seqnames() / genomic ranges information — it is no longer a SpatialExperiment or SummarizedExperiment with rowRanges
# Assuming spe is still a SpatialExperiment with GRanges
rowData(spe)$is_mito <- seqnames(spe) == "chrM"

stopifnot("cluster_id" %in% colnames(colData(spe)))
stopifnot('sample_id' %in% colnames(colData(spe)))
sce_muscat <- prepSCE(
  spe,
  kid = "cluster_id",   # cluster IDs
  gid = "group_id",     # group labels (diagnosis)
  sid = "sample_id"     # sample IDs
)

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
    sce_muscat,
    assay = "counts",fun="num.detected",
    by = c("cluster_id", "sample_id")
)
names(metadata(spe_pseudo_muscat))  # includes experiment_info and agg_pars. missing n_cells
int_colData(spe_pseudo_muscat)$n_cells ## stored here

message(sprintf("pseudobulk dims: %d row, %d col", nrow(spe_pseudo_muscat), ncol(spe_pseudo_muscat)))
colData(spe_pseudo_muscat)
colnames(colData(spe_pseudo_muscat))
# > metadata(spe_pseudo_muscat)
# $experiment_info
#    sample_id group_id n_cells
# 1     Br1204  Control    4171
# 2     Br2239   Autism    3954
# 3     Br2371  Control    4731
# 4     Br2701  Control    3840
# 5     Br2708   Autism    3808
# 6     Br5311   Autism    4219
# 7     Br5558  Control    4060
# 8     Br5572  Control    4627
# 9     Br5586   Autism    4639
# 10    Br6197  Control    4363
# 11    Br6279  Control    4633
# 12    Br8007   Autism    3845
# 13    Br8218  Control    3496
# 14    Br8469   Autism    4371
# 15    Br8545   Autism    4494
# 16    Br8580   Autism    4570
#
# $agg_pars
# $agg_pars$assay
# [1] "counts"
#
# $agg_pars$by
# [1] "cluster_id" "sample_id"
#
# $agg_pars$fun
# [1] "sum"
#
# $agg_pars$scale
# [1] FALSE
colData(spe_pseudo_muscat)$n_cells <- metadata(spe_pseudo_muscat)$experiment_info$n_cells
assays(spe_pseudo_muscat)
# List of length 12
# names(12): Sp12D01 Sp12D02 Sp12D03 Sp12D04 ... Sp12D09 Sp12D10 Sp12D11 Sp12D12

t(head(assay(spe_pseudo_muscat)))

# Compute mitochondrial expression ratio
is_mito <- as.logical(rowData(spe_pseudo_muscat)$is_mito)
assay_data <- assay(spe_pseudo_muscat)  # merged matrix

spe_pseudo_muscat$expr_chrM <- colSums(assay_data[is_mito, , drop = FALSE])
spe_pseudo_muscat$sum_umi <- colSums(assay_data)
spe_pseudo_muscat$expr_chrM_ratio <- spe_pseudo_muscat$expr_chrM / spe_pseudo_muscat$sum_umi


message(Sys.time(), " - save data")
saveRDS(spe_pseudo_muscat, file = here(data_dir, sprintf("spe_muscat_det.rds"))) #k=12


##run
# slurmjobs::job_single('01_create_pseudobulk_data', create_shell = TRUE, memory = '25G', command = "Rscript 01_create_pseudobulk_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
