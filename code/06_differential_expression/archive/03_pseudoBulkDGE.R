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
#library("EnhancedVolcano")
library("dplyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
#if (!dir.exists(input_dir)) dir.create(input_dir, recursive = TRUE)

data_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# plot_dir <- here("plots", "06_differential_expression", "03_pseudoBulkDGE")
# if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k_values <- c(11)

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


# Iterate over each k value and process the pseudoBulkDGE analysis
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k

    message("Processing BayesSpace k=", k_nice)

    # Load data for the current k
    data_file <- file.path(input_dir, paste0("final_dataset_summed_k", k_nice, ".rds"))
    data <- readRDS(data_file)

    ######## Interaction model Dx * expr_chrM_ratio with other covars: Finalised from test_probeset #############
    message("voom: no sample procesing")
    de_results_1 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age, "diagnosisAutism:expr_chrM_ratio", "voom")
    saveRDS(de_results_1, file = here(data_dir, paste0("de_results_1_k", k_nice, ".rds")))

    ######### Model 2 #############
    message("edgeR: no sample procesing")
    de_results_2 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age, "diagnosisAutism:expr_chrM_ratio", "edgeR")
    saveRDS(de_results_2, file = here(data_dir, paste0("de_results_2_k", k_nice, ".rds")))

    ######### Model 3 #############
    message("voom: Model with pmi and sample processing")
    de_results_3 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age +pmi+sample_processing, "diagnosisAutism:expr_chrM_ratio", "voom")
    saveRDS(de_results_3, file = here(data_dir, paste0("de_results_3_k", k_nice, ".rds")))

    ######### Model 4 #############
    message("edgeR: Model with pmi and sample_processing")
    de_results_4 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age +pmi+sample_processing, "diagnosisAutism:expr_chrM_ratio", "edgeR")
    saveRDS(de_results_4, file = here(data_dir, paste0("de_results_4_k", k_nice, ".rds")))

    ######### Model 5 #############
    message("edgeR: Model with sample_processing")
    de_results_5 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age +pmi+sample_processing, "diagnosisAutism:expr_chrM_ratio", "voom")
    saveRDS(de_results_5, file = here(data_dir, paste0("de_results_5_k", k_nice, ".rds")))

    ######### Model 6 #############
    message("edgeR: Model with sample_processing")
    de_results_6 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age +pmi+sample_processing, "diagnosisAutism:expr_chrM_ratio", "edgeR")
    saveRDS(de_results_6, file = here(data_dir, paste0("de_results_6_k", k_nice, ".rds")))

    ######### Model 7 #############
    message("voom: no interaction, no sample_processing, no pmi")
    de_results_7 <- run_pseudoBulkDGE(data, ~ diagnosis + expr_chrM_ratio + nspots + age, "diagnosisAutism", "voom")
    saveRDS(de_results_7, file = here(data_dir, paste0("de_results_7_k", k_nice, ".rds")))

    ######### Model 8 #############
    message("edgeR: no interaction, no sample_processing, no pmi")
    de_results_8 <- run_pseudoBulkDGE(data, ~ diagnosis + expr_chrM_ratio + nspots + age, "diagnosisAutism", "edgeR")
    saveRDS(de_results_8, file = here(data_dir, paste0("de_results_8_k", k_nice, ".rds")))
    # results_1 <- save_filtered_results(de_results_1, "model1", here(data_dir, "model1"))

}

save_filtered_results <- function(results, model_name, output_dir, adj_p_cutoff = 0.1) {
    filtered_list <- list()

    for (domain in names(results)) {
        filtered_genes <- as.data.frame(results[[domain]]) |>
            filter(!is.na(adj.P.Val), !is.na(logFC), adj.P.Val < adj_p_cutoff) |>
            mutate(Regulation = ifelse(
                logFC > 0,
                "Upregulated",
                ifelse(logFC < 0, "Downregulated", "NoChange")
            )) |>
            mutate(Regulation = as.character(Regulation)) |>  #enforce character
            select(gene_name, adj.P.Val, logFC, Regulation, gene_id, AveExpr)

        # ensure it's still a data frame even if empty
        filtered_list[[domain]] <- as.data.frame(filtered_genes)
    }

    combined_results <- bind_rows(filtered_list, .id = "BayesSpace_Domain")

    write.csv(combined_results,
        file = file.path(output_dir, paste0(
            "voom_combined_", model_name, "_fdr1.csv")), row.names = FALSE)

  #return(combined_results)
}

save_filtered_results(de_results_1, "model1",data_dir)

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
