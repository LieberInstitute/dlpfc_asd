library("scran")
library("edgeR")
library("limma")  
library("readxl")
library("dplyr")
library("qvalue")
library("ComplexHeatmap")
library("circlize")
library("tibble")
library("tidyr")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

data_dir <- here("processed-data", "06_differential_expression", "05_qvalue")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "05_qvalue")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k = 7
k_nice <- sprintf("%02d", k)
## Choose k
# k <- as.numeric(
#     #   Only one of these environment variables will be defined, so grab the
#     #   defined one (handle SGE or SLURM)
#     paste0(Sys.getenv("SLURM_ARRAY_TASK_ID"), Sys.getenv("SGE_TASK_ID"))
# )
# 
# k_nice <- sprintf("%02d", k)
# message("k:", k_nice)

## Load Molecular cascades supplementary data table 1
# df_cluster_marker <- read_excel(here(data_dir,"science.adh2602_table_s1.xlsx"), sheet =3, skip =1)
# df_cluster_marker <- df_cluster_marker |> rename(gene_name = gene2)
# df_cluster_marker <- df_cluster_marker |> rename(cell_type = "cluster") 
df_cluster_marker <- read_excel(here(data_dir,"science.adh2602_table_s4.xlsx"), sheet =1, skip =1)
df_cluster_marker <- df_cluster_marker |> rename(gene_name = "Genes (by rows for category)")
df_cluster_marker <- df_cluster_marker |> rename(cell_type = "CELLTYPE")
colnames(df_cluster_marker)

df_cluster_marker <- df_cluster_marker |>
  mutate(cluster = case_when(
    grepl("^BBB", cell_type) ~ "BBB",    # (Blood-Brain Barrier)
    grepl("^ASTRO", cell_type) ~ "ASTRO",    # (Astrocytes)
    grepl("^MG", cell_type) ~ "MG",    # (Microglia)
    grepl("^ODC", cell_type) ~ "ODC",    # (Oligodendrocytes)
    grepl("^OPCS", cell_type) ~ "OPCS",     # (Oligodendrocyte Progenitor Cells)
    grepl("^INT", cell_type) ~ "INT",     # (Inhibitory Neurons)
    grepl("^EXT", cell_type) ~ "EXT"    # (Excitatory Neurons)
  ))

###################***q-value with SM cluster_marker data***##################

cell_types <- unique(df_cluster_marker$cell_type) #36 #34

genes_per_celltype <- df_cluster_marker |>
    group_by(cell_type) |>
    summarise(num_genes = length(gene_name))

message("Genes per celltype:")
print(genes_per_celltype, n=36)
total_genes <- sum(genes_per_celltype$num_genes)

genes_per_direction <- df_cluster_marker |>
    group_by(cell_type, RegulatedDirection) |>
    summarise(num_genes = n(), .groups = "drop")

# Compute total sum of genes by regulation direction
total_genes_by_direction <- df_cluster_marker |>
    group_by(RegulatedDirection) |>
    summarise(total_genes = n(), .groups = "drop")

# Print the results
message("Genes per cell type and regulation direction:")
print(genes_per_direction, n=66)

message("Total number of genes by regulation direction:")
print(total_genes_by_direction)


# Find duplicated genes
gene_counts <- df_cluster_marker |>
    group_by(gene_name) |>
    summarise(n_cell_types = n_distinct(cell_type))

duplicated_genes <- gene_counts |> filter(n_cell_types > 1)
num_duplicated_genes <- nrow(duplicated_genes)

message("Number of duplicated genes: ",num_duplicated_genes)

# Create a mapping from numeric domain names to Sp07D0X format
numeric_to_spatial <- c(
  "1" = "Sp07D01",
  "2" = "Sp07D02",
  "3" = "Sp07D03",
  "4" = "Sp07D04",
  "5" = "Sp07D05",
  "6" = "Sp07D06",
  "7" = "Sp07D07"
)

# Mapping spatial domains to layer names
domain_layer_info <- c(
  "Sp07D01" = "L6", 
  "Sp07D02" = "L5", 
  "Sp07D03" = "L1", 
  "Sp07D04" = "L4", 
  "Sp07D05" = "L2", 
  "Sp07D06" = "L3", 
  "Sp07D07" = "WM"
)

# Define the models
models <- 1:5

## Histograms p-value, q-value
for (model in models) {
    # Read the model-specific DE results file dynamically
    message("Running model: ", model)
    de_results_file <- file.path(input_dir, paste0("de_results_", model, "_k", k_nice, ".rds"))
    de_results <- readRDS(de_results_file)
    
    # Rename de_results (add domain_layer_info)
    names(de_results) <- paste(numeric_to_spatial[names(de_results)], 
                                domain_layer_info[numeric_to_spatial[names(de_results)]], 
                                sep = "~")
    # Extract all p-values from DE results
    all_pvalues <- unlist(lapply(de_results, function(df) df$PValue))
    
    # Remove NA and infinite values
    all_pvalues <- all_pvalues[!is.na(all_pvalues) & is.finite(all_pvalues)]
    
    # Compute q-values
    qobj <- qvalue(all_pvalues)
    all_qvalues <- qobj$qvalues  # Extract q-values
    
    summary(qobj)

    save_path <- file.path(plot_dir, paste0("p_histogram_k", k_nice, "_model_", model, "_edgeR.pdf"))
    pdf(save_path, width = 10, height = 6)
    # Plot histogram of p-values
    hist(all_pvalues, breaks = 20, col = "gray70", main = "Histogram of P-values", xlab = "P-values", ylab = "Frequency")
    abline(v = 0.05, col = "red", lwd = 2, lty = 2)# Add vertical line at 0.05 significance threshold
    dev.off()
    message("Saved p-histogram for model: ", model)
    
    # Plot histogram of q-values
    save_q_path <- file.path(plot_dir, paste0("q_histogram_k", k_nice, "_model_", model, "_edgeR.pdf"))
    pdf(save_q_path, width = 10, height = 6)
    hist(all_qvalues, col = "gray70", main = "Histogram of Q-values", xlab = "Q-values", ylab = "Frequency")
    abline(v = 0.05, col = "red", lwd = 2, lty = 2)# Add vertical line at 0.05 significance threshold
    dev.off()
    message("Saved q-histogram for model: ", model)
    
    plot_file <- file.path(plot_dir, paste0("qobj_plot_k", k_nice, "_model_", model, "_edgeR.png"))
    png(plot_file, width = 1000, height = 800)
    plot(qobj)
    dev.off()
    message("Saved qobj plots for model: ", model)
    
    # hist_plot_file <- file.path(plot_dir, paste0("hist_qobj_k", k_nice, "_model_", model, "_edgeR.pdf"))
    # pdf(hist_plot_file, width = 10, height = 8)
    # hist(qobj)
    # dev.off()
    # message("Saved qobj histogram for model: ", model)

}

# Loop through all models 1 to 5 for pi-discovery
for (model in models) {
    # Read the model-specific DE results file dynamically
    message("Running model: ", model)
    de_results_file <- file.path(input_dir, paste0("de_results_", model, "_k", k_nice, ".rds"))
    de_results <- readRDS(de_results_file)
    
    # Rename de_results (add domain_layer_info)
    names(de_results) <- paste(numeric_to_spatial[names(de_results)], 
                                domain_layer_info[numeric_to_spatial[names(de_results)]], 
                                sep = "~")
    spatial_domains <- names(de_results)

    pi_discovery_matrix <- matrix(1, nrow = length(spatial_domains), ncol = length(cell_types), 
                                  dimnames = list(spatial_domains, cell_types))

    # Initialize matrix for number of DE genes per domain and cell type
    asd_de_genes_matrix <- matrix(0, nrow = length(spatial_domains), ncol = length(cell_types), 
                                  dimnames = list(spatial_domains, cell_types))

    # Loop through each spatial domain
    for (domain in spatial_domains) {
        print(domain)

        # Extract p-values from de_results for this domain (edgeR)
        asd_pvalues <- as.data.frame(de_results[[domain]]) |>
            select(gene_name, P.Value.y = PValue) |>
            filter(!is.na(P.Value.y) & is.finite(P.Value.y))

        # Loop through each cell type
        for (cell_type in cell_types) {
            # Filter the marker genes for the specific cell type
            df_celltype_marker <- df_cluster_marker |> filter(cell_type == !!cell_type)
            
            # Merge ASD p-values with the external dataset while considering cell type
            df_merged <- df_celltype_marker |>
                left_join(asd_pvalues, by = "gene_name")
            
            # Compute π-discovery values for ASD dataset
            p <- with(df_merged, P.Value.y[p_val_adj < 0.05])
            n.de.y <- length(p)  # Count of DE genes

            if (n.de.y > 0) {
                pi_discovery_y <- tryCatch(
                    1 - qvalue(p)$pi0,
                    error = function(e) {
                        1 - qvalue(c(1, p))$pi0
                    }
                )
            } else {
                pi_discovery_y <- 0
            }
            
            # Store π-discovery in the matrix
            pi_discovery_matrix[domain, cell_type] <- pi_discovery_y
            
            de_genes <- df_merged |>
                filter(pi_discovery_y > 0) |>
                distinct(gene_name) |> 
                nrow()
            # Count DE genes where pi_discovery_y > 0
            asd_de_genes_matrix[domain, cell_type] <- de_genes
        }
    }

    # Print the π-discovery matrix for the current model
    print(paste("π-discovery matrix (significant discovery proportion) for model", model))
    print(pi_discovery_matrix)

    # Additional statistics and heatmap generation 
    message("Summary of pi_discovery_matrix:")
    print(summary(pi_discovery_matrix))
    message("Max values per row:")
    max_values_per_row <- apply(pi_discovery_matrix, 1, max)
    print(max_values_per_row)
    message("Which max values per row:")
    which_max_per_row <- apply(pi_discovery_matrix, 1, function(x) which.max(x))
    print(which_max_per_row)
    message("Find max for column names:")
    max_column_names <- colnames(pi_discovery_matrix)[apply(pi_discovery_matrix, 1, which.max)]
    print(max_column_names)
    message("Find max for rows:")
    max_values_per_column <- apply(pi_discovery_matrix, 2, which.max)
    print(max_values_per_column)
    message("Which max values per column:")
    max_row_names <- rownames(pi_discovery_matrix)[apply(pi_discovery_matrix, 2, which.max)]
    print(max_row_names)

    sorted_cell_types <- sort(cell_types)

    # Reorder the columns of the matrices based on the sorted cell types
    pi_discovery_matrix <- pi_discovery_matrix[, sorted_cell_types]
    asd_de_genes_matrix <- asd_de_genes_matrix[, sorted_cell_types]

    # Compute DE genes per cell type
    de_genes_per_celltype <- df_cluster_marker |>
        group_by(cell_type) |>
        summarise(num_genes = length(gene_name)) |>
        column_to_rownames("cell_type")

    num_genes_vector <- de_genes_per_celltype[colnames(pi_discovery_matrix), "num_genes"]

    # Define top annotation for pi_discovery_matrix
    top_annotation <- HeatmapAnnotation(
        "DE Genes" = anno_barplot(num_genes_vector, 
                                  gp = gpar(fill = "gray30"),
                                  border = FALSE, 
                                  height = unit(2, "cm")),
        annotation_name_side = "left"
    )

    # Define heatmap colors
    heatmap_colors <- colorRamp2(c(0, 0.3, 0.71), c("lightblue", "deepskyblue", "darkblue"))

    # Generate and save the heatmap plot
    heatmap_plot <- Heatmap(
        pi_discovery_matrix, 
        name = "pi-discovery",
        col = heatmap_colors,
        top_annotation = top_annotation,
        row_names_side = "left",
        column_names_rot = 45,
        cluster_rows = FALSE,
        cluster_columns = FALSE
    )

    # Define save path
    save_path <- file.path(plot_dir, paste0("heatmap_with_barplot_k", k_nice, "_model_", model, "_edgeR.pdf"))

    # Save the plot
    pdf(save_path, width = 10, height = 6)
    draw(heatmap_plot)
    dev.off()
    
    message("*****************************************************************")
}