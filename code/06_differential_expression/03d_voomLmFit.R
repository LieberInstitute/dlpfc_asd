# Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ae1cee8d2419ea09221bd8921c0356f1958f499a/code/12_voomLmFit/01_Clusterwise_voomLmFit.R#L56

library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")
library("data.table")
library("tidyverse")
library("here")
library("sessioninfo")


#### Set up directories ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
data_dir <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### Load the data ####
sce_pb <- readRDS(here(file.path(input_dir, "test_probeset_summed_k12.rds"))) #already dropped spatial coords and images
dim(sce_pb)
table(sce_pb$BayesSpace)

clusters <- levels(sce_pb$BayesSpace)
names(clusters) <- clusters

message(Sys.time(), " - Loop voomlmFit by cluster")




#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
