## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/devel/code/15_spot_deconvolution/03_results_RCTD.R

#### load libraries ####
library("ggplot2")
library("SpatialExperiment")
library("SummarizedExperiment")
library("spacexr")
library("HDF5Array")
library("here")
library("sessioninfo")

library("getopt")

# Import command-line parameters
scec <- matrix(
    c("cell_type_col", "c", "1", "character", "cell type column",
    "sample", "s", "1", "character", "sample to subset"),
    ncol = 5, byrow = TRUE
)
opt <- getopt(scec)

print(opt)
#### set up directories ####
# plot_dir <- here("plots", "09_spot_deconvolution", "02_runRCTD")
# if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
in_data_dir <- here("processed-data", "09_spot_deconvolution", "01_prep_reference_RCTD")
data_dir <- here("processed-data", "09_spot_deconvolution", "02_run_RCTD", opt$cell_type_col)
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# Load the saved RCTD object
rctd_data <- readRDS(here(in_data_dir, sprintf("rctd_data_%s.rds", opt$cell_type_col)))

## subset to one sample
message(Sys.time(), " - Load Data")
rctd_data$spatial_experiment <- rctd_data$spatial_experiment[,rctd_data$spatial_experiment$sample_id == opt$sample]
message(sprintf("Subset to sample_id = %s, ncol = %i", opt$sample, ncol(rctd_data$spatial_experiment)))

message("n cell types: ", length(rctd_data$cell_type_info$info[[2]]))


#### Run RTCD  ####
message(Sys.time(), " - Run RCDT")
## max_multi_types = median(spe$CNmask_dark_blue)
results_spe <- runRctd(rctd_data, rctd_mode = "multi", max_multi_types = 5)
# rctd_mode = "multi": Uses a greedy algorithm to fit up to max_multi_types cell types per pixel

results_spe$sample_id

message(Sys.time(), " - Done.. saving results")
saveRDS(results_spe, file = here(data_dir, sprintf("RCTD_broad_%s_%s.rds", opt$cell_type_col, opt$sample)))


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
