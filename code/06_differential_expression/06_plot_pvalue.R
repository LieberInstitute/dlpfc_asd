library("scran")
library("edgeR")
library("dplyr")
library("qvalue")
library("tibble")
library("tidyr")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

data_dir <- here("processed-data", "06_differential_expression", "05_qvalue","test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "06_plot_pvalue","test_probeset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k = 7#12
k_nice <- sprintf("%02d", k)


# Create a mapping from numeric domain names to Sp07D0X format
# numeric_to_spatial <- c(
#   "1" = "Sp07D01",
#   "2" = "Sp07D02",
#   "3" = "Sp07D03",
#   "4" = "Sp07D04",
#   "5" = "Sp07D05",
#   "6" = "Sp07D06",
#   "7" = "Sp07D07"
# )
#
# # Mapping spatial domains to layer names
domain_layer_info <- c(
  "Sp07D01" = "L6",
  "Sp07D02" = "L5",
  "Sp07D03" = "L1",
  "Sp07D04" = "L4",
  "Sp07D05" = "L2",
  "Sp07D06" = "L3",
  "Sp07D07" = "WM"
)
# domain_layer_info <- c(
#   "Sp12D01" = "L6",
#   "Sp12D02" = "L5",
#   "Sp12D03" = "L1",
#   "Sp12D04" = "L4/5",
#   "Sp12D05" = "L2",
#   "Sp12D06" = "L3",
#   "Sp12D07" = "L4",
#   "Sp12D08" = "L2",
#   "Sp12D09" = "WM",
#   "Sp12D10" = "WM",
#   "Sp12D11" = "L1",
#   "Sp12D12" = "L1"
# )

# Define the models
models <- 1:7

# Loop through all models 1 to 5 for pi-discovery
for (model in models) {
    # Read the model-specific DE results file dynamically
    message("Running model: ", model)
    de_results_file <- file.path(input_dir, paste0("de_results_", model, "_k", k_nice, ".rds"))
    de_results <- readRDS(de_results_file)

    # Rename de_results (add domain_layer_info)
    names(de_results) <- paste(names(de_results), domain_layer_info[names(de_results)], sep="~")
    # names(de_results) <- paste(numeric_to_spatial[names(de_results)],
    #                             domain_layer_info[numeric_to_spatial[names(de_results)]],
    #                             sep = "~")
    spatial_domains <- names(de_results)
    print(names(de_results))
    # print(head(de_results$Sp07D07_WM))

# Loop through each spatial domain
for (domain in spatial_domains) {
    print(domain)

    # Extract p-values from de_results for this domain (edgeR)
     asd_pvalues <- as.data.frame(de_results[[domain]]) |>
         filter(!is.na(PValue) & is.finite(PValue))

    print(summary(asd_pvalues$PValue))
    print(class(asd_pvalues$PValue)) #numeric
    qobj <- qvalue(asd_pvalues$PValue)
    summary(qobj)
    # Create a directory for each model inside the main plot directory
    model_dir <- file.path(plot_dir, paste0("model_", model))
    if (!dir.exists(model_dir)) {
        dir.create(model_dir)
    }

    # Create a directory for each k_nice value inside the model directory
    k_dir <- file.path(model_dir, paste0("k_", k_nice))
    if (!dir.exists(k_dir)) {
        dir.create(k_dir)
    }

    # hist_plot_file <- file.path(k_dir, paste0("hist_pvalue_", domain, "_model_", model, "_edgeR.pdf"))
    # pdf(hist_plot_file, width = 10, height = 8)
    # hist(qobj$pvalues)
    # dev.off()
    # message("Saved p-value histogram for domain: ", domain)
    #
    # hist_plot_file <- file.path(k_dir, paste0("hist_qvalue_", domain, "_model_", model, "_edgeR.pdf"))
    # pdf(hist_plot_file, width = 10, height = 8)
    # hist(qobj$qvalues)
    # dev.off()
    # message("Saved q-value histogram for domain: ", domain)

    # check hist(qobj)
    hist_plot_file <- file.path(k_dir, paste0("hist_qobj_", domain, "_model_", model, "_edgeR.pdf"))
    pdf(hist_plot_file, width = 10, height = 8)
    # # Try hist(qobj) and handle errors
    # tryCatch({
    #     hist(qobj)
    # }, error = function(e) {
    #  message("Error in hist(qobj): ", e$message)
    # })
    print(hist(qobj))
    dev.off()
    message("Saved qobj histogram for domain: ", domain)

}
message("----------------------------------------------------")
}
