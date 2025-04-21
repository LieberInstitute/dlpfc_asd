# Load required libraries
library("spatialLIBD")
library("SingleCellExperiment")
library("scran")
library("edgeR")
library("limma")
library("BayesSpace")
library("ggplot2")
library("ggpubr")
library("ggrepel")
library("EnhancedVolcano")
library("dplyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
#if (!dir.exists(input_dir)) dir.create(input_dir, recursive = TRUE)

data_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE", "test_probeset", "include_reagent_var")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# plot_dir <- here("plots", "06_differential_expression", "03_pseudoBulkDGE")
# if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k_values <- c(7, 9, 12, 16, 28)

##########functions for pseudobulk, saving results and volcano plots##########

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

# ## Function to filter and save results based on p-value < 0.05
# save_filtered_results <- function(results, model_name, output_dir) {
#   filtered_list <- list()
#
#   for (domain in names(results)) {
#     filtered_genes <- as.data.frame(results[[domain]]) |>
#       filter(!is.na(P.Value) & !is.na(logFC) & P.Value < 0.05) |>
#       select(gene_name, P.Value, logFC, gene_id, AveExpr)
#
#     filtered_list[[domain]] <- filtered_genes
#   }
#
#   combined_results <- bind_rows(filtered_list, .id = "BayesSpace_Domain")
#   write.csv(combined_results, file = file.path(output_dir, paste0("combined_", model_name, ".csv")), row.names = FALSE)
#
#   return(combined_results)
# }

## Function to create and save Enhanced Volcano plots
create_volcano_plots <- function(results, model_name, output_dir) {
  for (domain in names(results)) {
    domain_results <- results[[domain]]
    pdf_file_path <- file.path(output_dir, paste0("volcano_", domain, "_", model_name, ".pdf"))

    pdf(file = pdf_file_path, width = 8, height = 8)
    plot(EnhancedVolcano(domain_results,
      lab = domain_results$gene_name,
      x = 'logFC',
      y = 'adj.P.Val',
      title = paste("BayesSpace cluster", domain),
      subtitle = paste("Diagnosis Autism -", model_name)
    ))
    dev.off()
  }
}

# Iterate over each k value and process the pseudoBulkDGE analysis
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k

    message("Processing BayesSpace k=", k_nice)

    # Load data for the current k
    data_file <- file.path(input_dir, paste0("test_probeset_summed_k", k_nice, ".rds"))
    data <- readRDS(data_file)

    ######### 1: Dx Naive Model #############
    message("Model 1")
    de_results_1 <- run_pseudoBulkDGE(data, ~ diagnosis + Visium_Reagent, "diagnosisAutism", "edgeR")
    saveRDS(de_results_1, file = here(data_dir, paste0("de_results_1_k", k_nice, ".rds")))
    # results_1 <- save_filtered_results(de_results_1, "model1", here(data_dir, "model1"))
    #create_volcano_plots(de_results_1, paste0("model1_k", k_nice), here(plot_dir, paste0("model1_k", k_nice)))

    ######### 2: Model with age, nspots, PMI, sum_umi #############
    message("Model 2")
    de_results_2 <- run_pseudoBulkDGE(data, ~ diagnosis + Visium_Reagent + age + nspots + pmi + sum_umi, "diagnosisAutism", "edgeR")
    saveRDS(de_results_2, file = here(data_dir, paste0("de_results_2_k", k_nice, ".rds")))
    #create_volcano_plots(de_results_2, paste0("model2_k", k_nice), here(plot_dir, paste0("model2_k", k_nice)))

    ######### 3: Model with all covars: age, nspots, PMI, sum_umi, expr_chrM_ratio #############
    message("Model 3")
    de_results_3 <- run_pseudoBulkDGE(data, ~ diagnosis + Visium_Reagent + age + nspots + pmi + sum_umi + expr_chrM_ratio, "diagnosisAutism", "edgeR")
    saveRDS(de_results_3, file = here(data_dir, paste0("de_results_3_k", k_nice, ".rds")))
    #create_volcano_plots(de_results_3, paste0("model3_k", k_nice), here(plot_dir, paste0("model3_k", k_nice)))

    ######### 4: Interaction model Dx * expr_chrM_ratio: Jacqui's suggestion #############
    message("Model 4")
    de_results_4 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + Visium_Reagent, "diagnosisAutism:expr_chrM_ratio", "edgeR")
    saveRDS(de_results_4, file = here(data_dir, paste0("de_results_4_k", k_nice, ".rds")))
    #create_volcano_plots(de_results_4, paste0("model4_k", k_nice), here(plot_dir, paste0("model4_k", k_nice)))

    ######### 5: Interaction model Dx * expr_chrM_ratio with other covariates #############
    message("Model 5")
    de_results_5 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + nspots + pmi + sum_umi, "diagnosisAutism:expr_chrM_ratio", "edgeR")
    saveRDS(de_results_5, file = here(data_dir, paste0("de_results_5_k", k_nice, ".rds")))
    #create_volcano_plots(de_results_5, paste0("model5_k", k_nice), here(plot_dir, paste0("model5_k", k_nice)))

    ######### 4: Interaction model Dx * expr_chrM_ratio for diagnosisAutism #############
    message("Model 6")
    de_results_6 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + Visium_Reagent, "diagnosisAutism", "edgeR")
    saveRDS(de_results_6, file = here(data_dir, paste0("de_results_6_k", k_nice, ".rds")))
    #create_volcano_plots(de_results_4, paste0("model4_k", k_nice), here(plot_dir, paste0("model4_k", k_nice)))

    ######### 5: Interaction model Dx * expr_chrM_ratio with other covariates, for diagnosisAutism #############
    message("Model 7")
    de_results_7 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + nspots + pmi + sum_umi, "diagnosisAutism", "edgeR")
    saveRDS(de_results_7, file = here(data_dir, paste0("de_results_7_k", k_nice, ".rds")))
    #create_volcano_plots(de_results_5, paste0("model5_k", k_nice), here(plot_dir, paste0("model5_k", k_nice)))
}



#######psuedoBulkDGE at donor level
# # Load data
# data_file <- file.path(input_dir, "donor_summed_DE.rds")
# data <- readRDS(data_file)
# run_pseudoBulkDGE <- function(data, design, coef, method) {
#     de_results <- pseudoBulkDGE(
#         data,
#         label = data$fake_cluster,
#         design = design,
#         coef = coef,
#         condition = data$diagnosis,
#         row.data = rowData(data),
#         method = method
#     )
# }
#
# donor_de_results_1 <- run_pseudoBulkDGE(data, ~ diagnosis + Visium_Reagent, "diagnosisAutism", "edgeR")
# donor_de_results_2 <- run_pseudoBulkDGE(data, ~ diagnosis + Visium_Reagent + L5_fraction_k07 + L23_fraction_k07 + WM_fraction_k07, "diagnosisAutism", "edgeR")
# donor_de_results_3 <- run_pseudoBulkDGE(data, ~ diagnosis + Visium_Reagent + ILR_SpD07_1 + ILR_SpD07_2 + ILR_SpD07_3 + ILR_SpD07_4 + ILR_SpD07_5 + ILR_SpD07_6, "diagnosisAutism", "edgeR")



###################################
# k_nice <- "12"
# data_file <- file.path(input_dir, paste0("summed_k", k_nice, ".rds"))
# data <- readRDS(data_file)
#
# ######### 1: Dx Naive Model #############
# de_results_1 <- run_pseudoBulkDGE(data, ~ diagnosis, "diagnosisAutism", "edgeR")
# saveRDS(de_results_1, file = here(data_dir, paste0("de_results_1", ".rds")))
# # results_1 <- save_filtered_results(de_results_1, "model1", here(data_dir, "model1"))
# # create_volcano_plots(de_results_1, "model1", here(plot_dir, "diagnosis"))
#
# ######### 2: Model with age, nspots, PMI, sum_umi #############
# de_results_2 <- run_pseudoBulkDGE(data, ~ diagnosis + age + nspots + pmi + sum_umi, "diagnosisAutism", "edgeR")
# saveRDS(de_results_2, file = here(data_dir, paste0("de_results_2", ".rds")))
# # create_volcano_plots(de_results_2, "model2", here(plot_dir, "model2"))
#
# ######### 3: Model with all covars: age, nspots, PMI, sum_umi, expr_chrM_ratio #############
# de_results_3 <- run_pseudoBulkDGE(data, ~ diagnosis + age + nspots + pmi + sum_umi + expr_chrM_ratio, "diagnosisAutism", "edgeR")
# saveRDS(de_results_3, file = here(data_dir, paste0("de_results_3", ".rds")))
# # create_volcano_plots(de_results_3, "model3", here(plot_dir, "model3"))
#
# ######### 4: expr_chrM_ratio Naive Model Jacqui's suggestion #############
# de_results_4 <- run_pseudoBulkDGE(data, ~ diagnosis*expr_chrM_ratio, "diagnosisAutism", "edgeR")
# saveRDS(de_results_4, file = here(data_dir, paste0("de_results_4", ".rds")))
# # create_volcano_plots(de_results_4, "model4", here(plot_dir, "diagnosis"))

message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
