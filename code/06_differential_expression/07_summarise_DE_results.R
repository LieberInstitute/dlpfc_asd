library("spatialLIBD")
library("HDF5Array")
library("scater")
library("scran")
library("here")

input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE")
data_dir <- here("processed-data", "06_differential_expression", "07_summarise_DE_results")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

## Choose k values
k_values <- c(7,12,28)
fdr_thresholds <- c(0.05, 0.1, 0.2)
models <- 1:5

de_gene_counts <- list()

for (k in k_values) {
    k_nice <- sprintf("%02d", k)
    message("Processing k=", k_nice)
    
    for (model in models) {
        message("Running model: ", model)
        
        # Load the DE results for this k and model
        de_results_file <- file.path(input_dir, paste0("de_results_", model, "_k", k_nice, ".rds"))
        de_results <- readRDS(de_results_file)
        
        for (threshold in fdr_thresholds) {
            message("Processing FDR threshold: ", threshold)
            
            is.de <- decideTestsPerLabel(de_results, threshold = threshold)
            summary_counts <- summarizeTestsPerLabel(is.de)
            
            # Store results in the list with key format "k_model_FDR"
            de_gene_counts[[paste0("k", k_nice, "_model", model, "_FDR", threshold)]] <- summary_counts
        }
    }
    message("--------------------------------------------------------------")
}
print(de_gene_counts)
# # Convert the list into a dataframe for better readability
# de_gene_summary <- do.call(rbind, de_gene_counts)
# 
# # Print and save results
# print(de_gene_summary)
# write.csv(de_gene_summary, file = file.path(data_dir, "DE_gene_summary.csv"))

## part2: visualize results
