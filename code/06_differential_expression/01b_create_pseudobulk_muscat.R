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
colData(spe)$cluster_id <- as.factor(colData(spe)[[cluster_var]])
colData(spe)$sample_id <- as.factor(colData(spe)$sample_id)  # ensure it's factor
colData(spe)$group_id <- as.factor(colData(spe)$diagnosis)

#### Prep for mucat pseudobulk ####
# After aggregation with muscat::aggregateData(), pb_det loses the seqnames() / genomic ranges information — it is no longer a SpatialExperiment or SummarizedExperiment with rowRanges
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

# t(table(spe$BayesSpace_PCA_Harmony_k12, spe$sample_id))

#### pseudobulk ####
message(Sys.time(), " make pseudobulk object on ", cluster_var)
class(spe)

pb_det <- aggregateData(
    sce_muscat,
    assay = "counts",fun="num.detected",
    by = c("cluster_id", "sample_id")
)
names(metadata(pb_det))  # includes experiment_info and agg_pars. missing n_cells
int_colData(pb_det)$n_cells ## stored here

message(sprintf("pseudobulk dims: %d row, %d col", nrow(pb_det), ncol(pb_det)))
colData(pb_det)
colnames(colData(pb_det))
# > metadata(pb_det)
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
# [1] "num.detected"
#
# $agg_pars$scale
# [1] FALSE
colData(pb_det)$n_cells <- metadata(pb_det)$experiment_info$n_cells
assays(pb_det)
# List of length 12
# names(12): Sp12D01 Sp12D02 Sp12D03 Sp12D04 ... Sp12D09 Sp12D10 Sp12D11 Sp12D12

t(head(assay(pb_det)))

# Compute mitochondrial expression ratio
is_mito <- as.logical(rowData(pb_det)$is_mito)
assay_data <- assay(pb_det)  # merged matrix
# reference: summed_k$expr_chrM <- colSums(counts(summed_k)[is_mito, , drop = FALSE])
pb_det$expr_chrM <- colSums(assay_data[is_mito, , drop = FALSE])
pb_det$sum_umi <- colSums(assay_data)
pb_det$expr_chrM_ratio <- pb_det$expr_chrM / pb_det$sum_umi

## add pb_sum for DS analysis
colData(sce_muscat)$cluster_sample <- paste0(
  colData(sce_muscat)$cluster_id, "_", colData(sce_muscat)$sample_id
)

pb_sum <- aggregateData(
    sce_muscat,
    assay = "counts",fun="sum",
    by = c("cluster_id", "sample_id")#cluster_sample
)
dim(pb_sum)          # should be genes x 192 (or close)
head(colnames(pb_sum))


names(metadata(pb_sum))  # includes experiment_info and agg_pars. missing n_cells
int_colData(pb_sum_old)$n_cells ## stored here

message(sprintf("pseudobulk dims: %d row, %d col", nrow(pb_sum), ncol(pb_sum)))
colData(pb_sum)
colnames(colData(pb_sum))

is_mito_sum <- as.logical(rowData(pb_sum)$is_mito)
assay_data_sum <- assay(pb_sum)  # merged matrix

pb_sum$expr_chrM <- colSums(assay_data_sum[is_mito_sum, , drop = FALSE])
pb_sum$sum_umi <- colSums(assay_data_sum)
pb_sum$expr_chrM_ratio <- pb_sum$expr_chrM / pb_sum$sum_umi
colData(pb_sum)$n_cells <- metadata(pb_sum)$experiment_info$n_cells

#Flatten pseudobulk SCE for sample-cluster level analysis
pb_flat <- pbFlatten(pb_sum) #default normalize=TRUE - adds "logcpm" to assays
is_mito_flat <- as.logical(rowData(pb_flat)$is_mito)
assay_data_flat <- assay(pb_flat)  # merged matrix

pb_flat$expr_chrM <- colSums(assay_data_flat[is_mito_flat, , drop = FALSE])
pb_flat$sum_umi <- colSums(assay_data_flat)
pb_flat$expr_chrM_ratio <- pb_flat$expr_chrM / pb_flat$sum_umi

#explore pb_flat: add n_cells to colData of pb_flat
# int_colData(pb_flat)$n_cells
# NULL
# > pb_flat
# class: SingleCellExperiment
# dim: 16782 192
# metadata(2): experiment_info agg_pars
# assays(2): counts logcpm
# rownames(16782): ENSG00000187634 ENSG00000188976 ... ENSG00000198695
#   ENSG00000198727
# rowData names(8): source type ... gene_search is_mito
# colnames(192): Br1204.Sp12D01 Br2239.Sp12D01 ... Br8545.Sp12D12
#   Br8580.Sp12D12
# colData names(21): group_id in_tissue ... cluster_id n_cells
# reducedDimNames(0):
# mainExpName: NULL
# altExpNames(0):

######### save Data ###########
message(Sys.time(), " - save data")
saveRDS(pb_det, file = here(data_dir, sprintf("spe_muscat_det.rds"))) #k=12
saveRDS(pb_sum, file = here(data_dir, sprintf("spe_muscat_sum.rds"))) #k=12
saveRDS(pb_flat, file = here(data_dir, sprintf("spe_muscat_flat.rds"))) #k=12
##run
# slurmjobs::job_single('01_create_pseudobulk_data', create_shell = TRUE, memory = '25G', command = "Rscript 01_create_pseudobulk_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
pb_sum_old <- aggregateData(
  sce_muscat,
  assay = "counts",
  fun = "sum",
  by = c("cluster_id", "sample_id")
)
