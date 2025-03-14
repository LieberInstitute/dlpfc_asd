library("spatialLIBD")
library("HDF5Array")
library("scater")
library("scran")
library("ggplot2")
library("dplyr")
library("tidyr")
library("here")

input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE")
data_dir <- here("processed-data", "06_differential_expression", "07_summarise_DE_results")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "07_summarise_DE_results")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Define values for k, FDR thresholds, and models
k_values <- c(7, 12, 28)
fdr_thresholds <- c(0.05, 0.1, 0.2)
models <- 1:5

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
            write.csv(filtered_data, file.path(data_dir, paste0(key, "_filtered_DEGs.csv")), row.names = TRUE)            
        }
    }
    message("--------------------------------------------------------------")
}


## step2: visualize results
# Define a consistent color palette for models
model_colors <- c("1" = "#B79F00", "2" = "#00BA38", 
                  "3" = "#C77CFF", "4" = "#F8766D", "5" = "#619CFF")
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
                    pivot_longer(cols = -Domain, names_to = "Regulation", values_to = "Count") |> 
                    mutate(Model = factor(model), FDR = factor(threshold))
                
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
        
        # Create plot
        p <- ggplot(filtered_data, aes(x = Domain, y = Count, color = Model, shape = Regulation)) +
            geom_point(size = 2) +  # Smaller point size
            facet_wrap(~ FDR, ncol = 1, nrow = 3, scales = "free_y") +  # 1 column, 3 rows
            scale_color_manual(values = model_colors) +
            theme_bw() +  # Black-and-white theme
            labs(title = paste("Differentially Expressed Genes in k =", k),
                 x = "Spatial Domains", y = "DE Gene Count") +
            theme(axis.text.x = element_text(angle = 90, hjust = 1))
        
        # Save plot
        ggsave(filename = file.path(plot_dir,paste0("DEG_plot_k", k_nice, ".png")), plot = p, width = 6, height = 9)
    }
}





# # Step 2: Visualizing DE gene counts
# # Function to compute Jaccard Similarity
# jaccard_similarity <- function(set1, set2) {
#     intersection <- length(intersect(set1, set2))
#     union <- length(union(set1, set2))
#     # if (union == 0)
#     #     return(0) # Avoid division by zero
#     return(intersection / union)
# }
# 
# # Prepare Jaccard similarity matrix
# keys <- names(de_gene_counts)
# jaccard_matrix <- matrix(0, nrow = length(keys), ncol = length(keys), dimnames = list(keys, keys))
# 
# 
# for (i in 1:length(keys)) {
#     for (j in 1:length(keys)) {
#         if (!is.null(de_gene_counts[[keys[i]]]) & !is.null(de_gene_counts[[keys[j]]])) {
#             # Get valid column name dynamically
#             col_i <- colnames(de_gene_counts[[keys[i]]])[1]
#             col_j <- colnames(de_gene_counts[[keys[j]]])[1]
#             
#             genes_i <- rownames(de_gene_counts[[keys[i]]])[de_gene_counts[[keys[i]]][, col_i] > 0]
#             genes_j <- rownames(de_gene_counts[[keys[j]]])[de_gene_counts[[keys[j]]][, col_j] > 0]
#             
#             jaccard_matrix[i, j] <- jaccard_similarity(genes_i, genes_j)
#         }
#     }
# }
# 
# library("pheatmap")
# # Plot Jaccard heatmap
# pdf(file.path(plot_dir, "Jaccard_Heatmap.pdf"), width = 10, height = 8)
# pheatmap(jaccard_matrix, main = "Jaccard Similarity Heatmap", color = colorRampPalette(c("lightblue", "darkblue"))(50))
# dev.off()

