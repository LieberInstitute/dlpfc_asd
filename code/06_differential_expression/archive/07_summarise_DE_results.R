library("spatialLIBD")
library("HDF5Array")
library("scater")
library("scran")
library("ggplot2")
library("dplyr")
library("tidyr")
library("EnhancedVolcano")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "07_summarise_DE_results","final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Define values for k, FDR thresholds, and models
k_values <- c(9, 16)
fdr_thresholds <- c(0.05, 0.1, 0.2)
models <- 1:7 #7

# Store DE gene counts
de_gene_counts <- list()

# Iterate over k, models, and FDR thresholds
for (k in k_values) {
    k_nice <- sprintf("%02d", k)
    message("Processing k=", k_nice)

    for (model in models) {
        message("Running model: ", model)

        # Load DE results for the given k and model
        de_results_file <- file.path(input_dir, paste0("de_results_", model, "_k", k_nice, ".rds"))
        de_results <- readRDS(de_results_file)

        for (threshold in fdr_thresholds) {
            message("Processing FDR threshold: ", threshold)

            # Determine which genes are differentially expressed
            is.de <- decideTestsPerLabel(de_results, threshold = threshold)
            summary_counts <- summarizeTestsPerLabel(is.de)

            # Store the summary counts in the list
            key <- paste0("k", k_nice, "_model", model, "_FDR", threshold)
            de_gene_counts[[key]] <- as.data.frame(summary_counts)

            # Filter data for non-zero and non-NA values
            non_zero_na <- is.de != 0 & !is.na(is.de)
            filtered_data <- is.de[rowSums(non_zero_na) > 0, colSums(non_zero_na) > 0]

            # Save filtered data
            # write.csv(filtered_data, file.path(data_dir, paste0(key, "_filtered_DEGs.csv")), row.names = TRUE)
        }
    }
    message("--------------------------------------------------------------")
}


## step2: visualize results
# Define a consistent color palette for models
model_colors <- c("1" = "#B79F00", "2" = "#00BA38", "3" = "#C77CFF",  "4" = "#FF7F00",  "5" = "#619CFF", "6" = "#FF0033", "7" = "#3300CC")
# model_colors <- c("1" = "#B79F00", "2" = "#00BA38", "3" = "#C77CFF", "4" = "#FF7F00", "5" = "#619CFF", "6" = "#FF0033", "7" = "#3300CC", "8"= "#00EEEE", "9"= "#EE1289")
# Create plots for each k value
for (k in k_values) {
    k_nice <- sprintf("%02d", k)
    plot_data <- list()

    # Collect data across models and FDR thresholds
    for (model in models) {
        for (threshold in fdr_thresholds) {
            key <- paste0("k", k_nice, "_model", model, "_FDR", threshold)

            if (!is.null(de_gene_counts[[key]])) {
                df <- de_gene_counts[[key]] |>
                    mutate(Domain = rownames(de_gene_counts[[key]])) |>  # Retain domain names
                    pivot_longer(
                        cols = -Domain,
                        names_to = "Regulation",
                        values_to = "Count"
                    ) |>
                    mutate(Model = factor(model),
                        FDR = factor(threshold))

                plot_data[[key]] <- df
            }
        }
    }

    # Combine all data for this k value
    if (length(plot_data) > 0) {
        combined_data <- bind_rows(plot_data)

        # Filter only up/down-regulated genes (-1 and 1)
        filtered_data <- combined_data |>
            filter(Regulation %in% c("-1", "1") & Count > 0)

        # Convert Count to numeric (since some columns may be character)
        filtered_data$Count <- as.numeric(filtered_data$Count)

        print(filtered_data)

        if (nrow(filtered_data) > 0) {
            p <- ggplot(filtered_data,
                aes(
                    x = Domain,
                    y = Count,
                    color = Model,
                    shape = Regulation
                )) +
                geom_point(size = 2) +
                facet_wrap( ~ FDR,
                    ncol = 1,
                    nrow = 3,
                    scales = "free_y") +
                scale_color_manual(values = model_colors) +
                theme_bw() +
                labs(
                    title = paste("Differentially Expressed Genes in k =", k),
                    x = "Spatial Domains",
                    y = "DE Gene Count"
                ) +
                theme(axis.text.x = element_text(angle = 90, hjust = 1))

            ggsave(
                filename = file.path(plot_dir, paste0("DEG_plot_k", k_nice, ".png")),
                plot = p,
                width = 6,
                height = 9
            )
        } else {
            message("No data to plot for k = ", k_nice, ". Skipping plot.")
        }
    }
}

##model 4
de_results_file_4_k12 <- file.path(input_dir, paste0("de_results_4_k12.rds"))
de_results_4_k12 <- readRDS(de_results_file_4_k12)
de_results_file_4_k16 <- file.path(input_dir, paste0("de_results_4_k16.rds"))
de_results_4_k16 <- readRDS(de_results_file_4_k16)

##model 6
de_results_file_6_k12 <- file.path(input_dir, paste0("de_results_6_k12.rds"))
de_results_6_k12 <- readRDS(de_results_file_6_k12)
de_results_file_6_k16 <- file.path(input_dir, paste0("de_results_6_k16.rds"))
de_results_6_k16 <- readRDS(de_results_file_6_k16)

threshold = c(0.1)#0.2

# Function to extract gene names based on the threshold
extract_gene_names <- function(de_results, threshold, domain) {
    is_de <- decideTestsPerLabel(de_results, threshold = threshold)

    # Get DE gene rownames
    genes_up <- na.omit(rownames(is_de)[is_de[, domain] == 1])
    genes_down <- na.omit(rownames(is_de)[is_de[, domain] == -1])

    # Extract full statistics for selected genes
    stats_df <- de_results[[domain]]

    # Create dataframes for upregulated and downregulated genes
    gene_stats_up <- stats_df[genes_up, c("gene_name", "F", "logFC", "PValue", "FDR")]
    gene_stats_down <- stats_df[genes_down, c("gene_name", "F", "logFC", "PValue", "FDR")]

    # Add EnsemblID as a column
    gene_stats_up$EnsemblID <- rownames(gene_stats_up)
    gene_stats_down$EnsemblID <- rownames(gene_stats_down)

    # Reorder columns
    gene_stats_up <- gene_stats_up[, c("EnsemblID", "gene_name", "F", "logFC", "PValue", "FDR")]
    gene_stats_down <- gene_stats_down[, c("EnsemblID", "gene_name", "F", "logFC", "PValue", "FDR")]

    return(list(up = gene_stats_up, down = gene_stats_down))
}

# Extract gene names
genes_4_k12 <- extract_gene_names(de_results_4_k12, threshold = threshold, domain = "Sp12D08")
genes_6_k12 <- extract_gene_names(de_results_6_k12, threshold = threshold, domain = "Sp12D08")
genes_4_k16 <- extract_gene_names(de_results_4_k16, threshold = threshold, domain = "Sp16D08")
genes_6_k16 <- extract_gene_names(de_results_6_k16, threshold = threshold, domain = "Sp16D08")


# Combine results into a data frame
combine_results <- function(genes_up_df, genes_down_df, model, k_value) {
    genes_up_df$Regulation <- "Upregulated"
    genes_down_df$Regulation <- "Downregulated"

    combined <- rbind(genes_up_df, genes_down_df)
    combined$Model <- model
    combined$KValue <- k_value

    # Reorder columns
    combined <- combined[, c("Model", "KValue", "Regulation", "EnsemblID", "gene_name", "F", "logFC", "PValue", "FDR")]
    return(combined)
}

# Combine results
gene_names_model4_k12 <- combine_results(genes_4_k12$up, genes_4_k12$down, "4", 12)
gene_names_model6_k12 <- combine_results(genes_6_k12$up, genes_6_k12$down, "6", 12)
gene_names_model4_k16 <- combine_results(genes_4_k16$up, genes_4_k16$down, "4", 16)
gene_names_model6_k16 <- combine_results(genes_6_k16$up, genes_6_k16$down, "6", 16)

# Function to save gene names to CSV
save_gene_names_to_csv <- function(data, filename) {
    file_path <- file.path(data_dir, filename)
    write.csv(data, file = file_path, row.names = FALSE)
}
#
# Save results for k=12 Sp12D04 and k=16 Sp16D07, models 5 and 7
save_gene_names_to_csv(gene_names_model4_k12, "DEG_names_model4_k12_fdr1.csv")
save_gene_names_to_csv(gene_names_model6_k12, "DEG_names_model6_k12_fdr1.csv")
save_gene_names_to_csv(gene_names_model4_k16, "DEG_names_model4_k16_fdr1.csv")
save_gene_names_to_csv(gene_names_model6_k16, "DEG_names_model6_k16_fdr1.csv")

# # Separate the k12 data into upregulated and downregulated genes
# upregulated_k12 <- subset(gene_names_k12, Regulation == "Upregulated")
# downregulated_k12 <- subset(gene_names_k12, Regulation == "Downregulated")
# # Separate the k16 data into upregulated and downregulated genes
# upregulated_k16 <- subset(gene_names_k16, Regulation == "Upregulated")
# downregulated_k16 <- subset(gene_names_k16, Regulation == "Downregulated")

# # Enhanced Volcano Plot Function
# create_volcano_plot <- function(de_results, model_name, plot_dir, domain) {
#   pdf_file_path <- file.path(plot_dir, paste0("volcano_", model_name, ".pdf"))
#   de_results <- de_results[[domain]]
#   de_results <- de_results[!is.na(de_results$FDR) & !is.na(de_results$logFC), ]
#   pdf(file = pdf_file_path, width = 8, height = 8)
#   plot(EnhancedVolcano(de_results,
#     lab = de_results$gene_name,
#     x = 'logFC',
#     y = 'FDR',
#     pCutoff = 0.2,
#     ylim = c(0,2),
#     title = paste("BayesSpace cluster", domain),
#     subtitle = paste("Diagnosis Autism -", model_name)
#   ))
#   dev.off()
# }
# #subset_results <- subset(de_results_5_k12$Sp12D04, FDR <= 0.2)
# create_volcano_plot(de_results_5_k12, "5_k12", plot_dir, "Sp12D04")
# create_volcano_plot(de_results_7_k12, "7_k12", plot_dir, "Sp12D04")
# create_volcano_plot(de_results_5_k16, "5_k16", plot_dir, "Sp16D07")
# create_volcano_plot(de_results_7_k16, "7_k16", plot_dir, "Sp16D07")
message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

