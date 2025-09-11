library("spatialLIBD")
library("HDF5Array")
library("scran")
library("edgeR")
library("tidyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
cell_type_col <- "cellType_broad_hc"
data_dir <- here("processed-data", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

k_values <- c(12)
types <- c("neuropil", "non_neuropil")  # define the two types

## Function to perform pseudoBulkDGE and return results
run_pseudoBulkDGE <- function(data, design, coef, method) {
    de_results <- pseudoBulkDGE(
        data,
        label = data$BayesSpace,
        design = design,
        coef = coef,
        condition = data$diagnosis,
        row.data = rowData(data),
        method = method
    )
}

# Iterate over each k value and process the pseudoBulkDGE analysis: method = edgeR
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k

    for (type in types) {
        message("Processing ", type, " k=", k_nice)
        
        # Load data for the current k and type
        data_file <- file.path(data_dir, paste0(type, "_summed_k", k_nice, ".rds"))
        data <- readRDS(data_file)

        ######### 6: Interaction model Dx * expr_chrM_ratio with other covars: Jacqui's suggestion #############
        message("Model 6")
        de_results_6 <- run_pseudoBulkDGE(
            data,
            ~ diagnosis * expr_chrM_ratio + Visium_Reagent + nspots + age,
            "diagnosisAutism:expr_chrM_ratio",
            "edgeR"
        )
        message("Saving ", type, " k=", k_nice)
        saveRDS(de_results_6, file = here(data_dir, paste0("de_", type, "_6_k", k_nice, ".rds")))
    }
}


        
message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
