library(here)
library(tidyverse)
library(SpatialExperiment)
library(HDF5Array)
library(sessioninfo)

v1_spe_dir = '/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/04_feature_selection'
v2_spe_dir = here("processed-data", "99_round_effect_test", "spe_ASD")
lot1_donors = c("Br1204", "Br2701", "Br5572", "Br6279", "Br8218")
lot2_donors = c("Br2371", "Br6197", "Br5558")

################################################################################
#   Load and preprocess v1 SPE
################################################################################

#   Subset to NTC samples from both lots
v1_spe = loadHDF5SummarizedExperiment(v1_spe_dir, prefix = 'spe_n120_postQC_norm_')
stopifnot(all(lot1_donors %in% v1_spe$brnum))
stopifnot(all(lot2_donors %in% v1_spe$brnum))
v1_spe = v1_spe[, v1_spe$brnum %in% c(lot1_donors, lot2_donors)]

v1_spe$donor = v1_spe$brnum
v1_spe$sample_id = paste0('v1_', v1_spe$donor)
v1_spe$lot = ifelse(v1_spe$donor %in% lot1_donors, 1, 2)

#   Trim object to reduce memory and allow cbind later
colData(v1_spe) = colData(v1_spe)[, c("key", "sample_id", "donor", "lot")]
reducedDims(v1_spe) = list()
assays(v1_spe)$counts = NULL
assays(v1_spe)$logcounts = as(assays(v1_spe)$logcounts, "dgCMatrix")

################################################################################
#   Load and preprocess v2 SPE
################################################################################

v2_spe = loadHDF5SummarizedExperiment(v2_spe_dir)

#   Subset to NTC samples from both lots
stopifnot(all(lot1_donors %in% v2_spe$sample_id))
stopifnot(all(lot2_donors %in% v2_spe$sample_id))
v2_spe = v2_spe[, v2_spe$sample_id %in% c(lot1_donors, lot2_donors)]

v2_spe$donor = v2_spe$sample_id
v2_spe$sample_id = paste0('v2_', v2_spe$donor)
v2_spe$lot = ifelse(v2_spe$sample_id %in% lot1_donors, 1, 2)

#   Trim object to reduce memory and allow cbind later
colData(v2_spe) = colData(v2_spe)[, c("key", "sample_id", "donor", "lot")]
reducedDims(v2_spe) = list()
assays(v2_spe)$counts = NULL
assays(v2_spe)$logcounts = as(assays(v2_spe)$logcounts, "dgCMatrix")

################################################################################
#   Merge v1 and v2 objects
################################################################################

#   Subset to shared genes
shared_genes = intersect(rownames(v1_spe), rownames(v2_spe))
v1_spe = v1_spe[shared_genes, ]
v2_spe = v2_spe[shared_genes, ]

spe = cbind(v1_spe, v2_spe)
rm(v1_spe, v2_spe)
gc()
