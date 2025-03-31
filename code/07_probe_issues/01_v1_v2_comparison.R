library(here)
library(tidyverse)
library(SpatialExperiment)
library(HDF5Array)
library(sessioninfo)

v2_spe_dir = here("processed-data", "99_round_effect_test", "spe_ASD")
lot1_donors = c("Br1204", "Br2701", "Br5572", "Br6279", "Br8218")
lot2_donors = c("Br2371", "Br6197", "Br5558")

v2_spe = loadHDF5SummarizedExperiment(v2_spe_dir)

#   Subset to NTC samples from both lots
stopifnot(all(lot1_donors %in% v2_spe$sample_id))
stopifnot(all(lot2_donors %in% v2_spe$sample_id))
v2_spe = v2_spe[, v2_spe$sample_id %in% c(lot1_donors, lot2_donors)]

v2_spe$lot = ifelse(v2_spe$sample_id %in% lot1_donors, 1, 2)

#   Trim object to reduce memory and allow cbind later
colData(v2_spe) = colData(v2_spe)[, c("sample_id", "lot")]
assays(v2_spe)$counts = NULL
reducedDims(v2_spe) = list()
