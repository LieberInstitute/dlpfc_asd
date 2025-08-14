library("spatialLIBD")
library("scran")
library("edgeR")
library("tidyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
cell_type_col <- "cellType_broad_hc"
data_dir <- here("processed-data", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

de_neu_6 <- readRDS(file.path(data_dir,"de_neuropil_6_k12.rds"))
# de_neu_6
# List of length 1
# names(1): Sp12D08
de_non_neu_6 <- readRDS(file.path(data_dir,"de_non_neuropil_6_k12.rds"))


threshold = c(0.2)#0.1 gives 0 DEGs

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
neu_genes_6_k12 <- extract_gene_names(de_neu_6, threshold = threshold, domain = "Sp12D08")
non_neu_genes_6_k12 <- extract_gene_names(de_non_neu_6, threshold = threshold, domain = "Sp12D08")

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
neu_gene_names_model6_k12 <- combine_results(neu_genes_6_k12$up, neu_genes_6_k12$down, "6", 12)
non_neu_gene_names_model6_k12 <- combine_results(non_neu_genes_6_k12$up, non_neu_genes_6_k12$down, "6", 12)


# Function to save gene names to CSV
save_gene_names_to_csv <- function(data, filename) {
    file_path <- file.path(data_dir, filename)
    write.csv(data, file = file_path, row.names = FALSE)
}

# Save results for k=12 models 6
#save_gene_names_to_csv(neu_gene_names_model6_k12, "neu_DEG_names_model6_k12_fdr2.csv") #0
save_gene_names_to_csv(non_neu_gene_names_model6_k12, "non_neu_DEG_names_model6_k12_fdr2.csv")

# class(non_neu_gene_names_model6_k12)
# [1] "DFrame"
# attr(,"package")
# [1] "S4Vectors"


##Compare to DEGs
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr2.csv"), stringsAsFactors = FALSE)

non_neu_degs_model6 <- as.data.frame(non_neu_gene_names_model6_k12)
