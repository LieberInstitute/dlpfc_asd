#### load libraries ####
library("ggplot2")
library("SpatialExperiment")
library("SummarizedExperiment")
library("spacexr")
library("HDF5Array")
library("here")
library("sessioninfo")

#### set up directories ####
plot_dir <- here("plots", "09_spot_deconvolution", "01_runRCTD")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "09_spot_deconvolution", "01_runRCTD")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# Load the saved RCTD object
rctd_data <- readRDS("rctd_data.rds")

#### Run RTCD  ####
message(Sys.time(), " - Run RCDT")
## max_multi_types = median(spe$CNmask_dark_blue)
results_spe <- runRctd(rctd_data, rctd_mode = "multi", max_multi_types = 5)
# rctd_mode = "multi": Uses a greedy algorithm to fit up to max_multi_types cell types per pixel

message(Sys.time(), " - Done save")
saveRDS(results_spe, file = here(data_dir, "RCDT_est_prop.rds"))



## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
