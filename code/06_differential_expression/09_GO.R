library("SpatialExperiment")
library("SingleCellExperiment")
library("dplyr")
library("clusterProfiler")
library("enrichplot")
library("org.Hs.eg.db")
library("ggplot2")
library("rrvgo")
library("here")
library("sessioninfo")

# set up directories
input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset", "redefine_models")
data_dir <- here("processed-data", "06_differential_expression", "09_GO","test_probeset","redefine_models")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "09_GO_plots","test_probeset","redefine_models")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Load .csv files with the list of DE genes
k12_model6_results <- read.csv(file = here("processed-data/06_differential_expression/07_summarise_DE_results/test_probeset/redefine_models","DEG_names_model6_k12_fdr1.csv")) #fdr1

# Make dataframes of ENTREZIDs
#### k=12 #####
k12_model6_entrez <- bitr(k12_model6_results$EnsemblID, fromType = "ENSEMBL",
    toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

# Join instead of filtering/indexing
k12_model6_merged <- left_join(k12_model6_results,
    k12_model6_entrez,
    by = c("EnsemblID" = "ENSEMBL"))

# Remove unmapped rows
k12_model6_merged <- k12_model6_merged |> filter(!is.na(ENTREZID))

# Rename group column based on 'Regulation'
k12_model6_merged$group <- ifelse(k12_model6_merged$Regulation == "Downregulated", "down", "up")
k12_model6_all <- k12_model6_merged
k12_model6_all$group <- "all"

# Combine all three groups: up, down, and all
k12_model6_combined <- bind_rows(k12_model6_merged, k12_model6_all)

# define universe
de_results_6_k12 <- readRDS(file.path(input_dir, paste0("de_results_6_k12.rds")))
de_results_6_k12_D08 <- de_results_6_k12$Sp12D08

universe_12 <- de_results_6_k12_D08[!is.na(de_results_6_k12_D08$PValue), ]$gene_id
universe_12_entrez <- bitr(universe_12,
                           fromType = "ENSEMBL",
                           toType = "ENTREZID",
                           OrgDb = org.Hs.eg.db) |>
                      pull(ENTREZID) |>
                      unique()


GO_ALL <- compareCluster(ENTREZID ~ group,
                         data = k12_model6_combined,  #k12_model6_merged,
                         OrgDb = org.Hs.eg.db,
                         fun = enrichGO,
                         universe = universe_12_entrez,
                         ont = "ALL", ##ALL,CC,BP,MF
                         pAdjustMethod = "BH",
                         pvalueCutoff = 1,#0.5,
                         qvalueCutoff = 1,#0.5,
                         readable = TRUE)

class(GO_ALL)
# [1] "compareClusterResult"
# attr(,"package")
# [1] "DOSE"

## function to filter GO results with criteria < 0.05 and save GO dotplot
save_go_dotplot <- function(go_result, ontology_type, plot_dir,
    filename_prefix = "filtered_fdr1_model6_k12_GO", showCategory = 10) {

    # Extract underlying result data
    go_df <- go_result@compareClusterResult

    # Filter data frame for ontology and qvalue < 0.05
    go_subset <- subset(go_df, ONTOLOGY == ontology_type & qvalue < 0.05)

    # Skip if no significant terms
    if (nrow(go_subset) == 0) {
        message(paste("No significant terms for", ontology_type))
        return(NULL)
    }

    # Create a temporary compareClusterResult object with filtered data
    filtered_result <- go_result
    filtered_result@compareClusterResult <- go_subset

    # File path
    pdf_file <- here::here(plot_dir, paste0(filename_prefix, "_", ontology_type, ".pdf"))

    # Save to PDF
    pdf(file = pdf_file, width = 7, height = 7)
    print(
        dotplot(filtered_result, x = "group", showCategory = showCategory,
            label_format = 60) +
            ggtitle(paste("GO Enrichment:", ontology_type)) +
            theme(
                plot.title = element_text(size = 12),
                axis.text.x = element_text(angle = 70, size = 12, vjust = 0.5,
                    hjust = 0.5),
                axis.text.y = element_text(size = 12),
                legend.text = element_text(size = 12),
                legend.title = element_text(size = 12)
            )
    )
    dev.off()
    message(paste("Saved:", pdf_file))
}

# Assuming you already have: GO_ALL and plot_dir defined
save_go_dotplot(GO_ALL, ontology_type = "BP", plot_dir) ## NULL for model6 fdr 0.01
save_go_dotplot(GO_ALL, ontology_type = "CC", plot_dir)
save_go_dotplot(GO_ALL, ontology_type = "MF", plot_dir) ## NULL for model6 fdr 0.01

# Extract result data frame
go_df <- GO_ALL@compareClusterResult

# Filter for significant terms
go_filtered <- subset(go_df, qvalue < 0.05)

# Save to CSV
output_file <- here::here(data_dir, "filtered_model6_k12_GO_fdr1_q0.05.csv")
write.csv(go_filtered, output_file, row.names = FALSE)

message(paste("Saved filtered GO terms to:", output_file))

data_dir

## Save GO_ALL
saveRDS(GO_ALL, file = here::here(data_dir, "model6_k12_GO_ALL fdr1.rds"))
message("Saved GO_ALL as .rds")


##### treemaps #####
message("Make Treemaps")
message("Read GO results")
go_model4 <- read.csv(
    file = here(data_dir, "filtered_model4_k12_GO_fdr2_q0.05.csv"),
    stringsAsFactors = FALSE
)
go_model6 <- read.csv(
    file = here(data_dir, "filtered_model6_k12_GO_fdr2_q0.05.csv"),
    stringsAsFactors = FALSE
)

## Adapted from https://github.com/LieberInstitute/Habenula_Pilot/blob/b7b670eafbd10093f94dafc62c787199d1fbd719/code/19_wgcna/02_plots.R#L160-L179

message("Loop through the 3 GO Ontology types")
for (ont_type in c("BP", "MF", "CC")) {
    # Subset the GO data by ontology
    go_df <- subset(go_model6, ONTOLOGY == ont_type)

    # Skip if not enough terms
    if (nrow(go_df) < 2)
        message(sprintf("Skipping %s: only %d GO terms", ont_type, nrow(go_df)))
        next

    # Calculate similarity matrix
    sim_matrix <- calculateSimMatrix(
        go_df$ID,
        orgdb = "org.Hs.eg.db",
        ont = ont_type,
        method = "Rel")

    # Set scores as -log10(qvalue)
    scores <- -log10(go_df$qvalue)
    names(scores) <- go_df$ID

    # Reduce redundant terms
    reduced_terms <- reduceSimMatrix(sim_matrix,
        scores,
        threshold = 0.7, #default Medium (0.7)
        orgdb = "org.Hs.eg.db")

    # Save treemap plot to PDF
    pdf(file.path(plot_dir, sprintf('GO_treemap_%s_model6.pdf', ont_type)))
    print(treemapPlot(reduced_terms))
    dev.off()
}

message("Loop through each group- up, down, all in the 3 GO Ontology types")
for (grp in unique(go_model4$group)) {
    for (ont_type in c("BP", "MF", "CC")) {
        go_df <- subset(go_model4, group == grp & ONTOLOGY == ont_type)

        # Skip if not enough terms
        if (nrow(go_df) < 2) {
            message(sprintf("Skipping %s - %s: only %d GO terms", grp, ont_type, nrow(go_df)))
            next
        }

        # Ensure unique GO terms
        go_df <- go_df[!duplicated(go_df$ID), ]

        # Calculate similarity matrix
        sim_matrix <- calculateSimMatrix(
            go_df$ID,
            orgdb = "org.Hs.eg.db",
            ont = ont_type,
            method = "Rel")

        # Prepare scores
        scores <- -log10(go_df$qvalue)
        names(scores) <- go_df$ID

        # Reduce redundancy
        reduced_terms <- reduceSimMatrix(
            sim_matrix,
            scores,
            threshold = 0.7,
            orgdb = "org.Hs.eg.db")

        # Skip if completely empty
        if (nrow(reduced_terms) == 0) {
            message(sprintf("Skipping %s - %s: no GO terms after redundancy reduction", grp, ont_type))
            next
        }

        # Try plotting
        pdf(file.path(plot_dir, sprintf('GO_treemap_%s_%s_model4.pdf', grp, ont_type)))
        plot_success <- try({
            treemapPlot(reduced_terms)
            title(sprintf("GO Treemap: %s (%s)", toupper(grp), ont_type))
        }, silent = TRUE)
        dev.off()

        if (inherits(plot_success, "try-error")) {
            message(sprintf("Plot failed for %s - %s", grp, ont_type))
        }
    }
}



###############################################################################
# ##### k=16 ######
# k16_model6_results <- read.csv(file = here(data_dir, "DEG_names_model6_k16_fdr2.csv"))

# # Make dataframes of ENTREZIDs
# k16_model6_entrez <- bitr(k16_model6_results$EnsemblID, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
#
# # Join instead of filtering/indexing
# k16_model6_merged <- left_join(k16_model6_results,
#                                k16_model6_entrez,
#                                by = c("EnsemblID" = "ENSEMBL"))
#
# # Remove unmapped rows
# k16_model6_merged <- k16_model6_merged |> filter(!is.na(ENTREZID))
#
# # Rename group column based on 'Regulation'
# k16_model6_merged$group <- ifelse(k16_model6_merged$Regulation == "Downregulated", "down", "up")
# k16_model6_all <- k16_model6_merged
# k16_model6_all$group <- "all"
#
# # Combine all three groups: up, down, and all
# k16_model6_combined <- bind_rows(k16_model6_merged, k16_model6_all)
#
# #define universe
# de_results_6_k16 <- readRDS(file.path(input_dir, paste0("de_results_6_k16.rds")))
# de_results_6_k16_D08 <- de_results_6_k16$Sp16D08
# universe_16 <- de_results_6_k16_D08[!is.na(de_results_6_k16_D08$PValue), ]$gene_id
# universe_16_entrez <- bitr(universe_16,
#                            fromType = "ENSEMBL",
#                            toType = "ENTREZID",
#                            OrgDb = org.Hs.eg.db) |>
#                       pull(ENTREZID) |>
#                       unique()


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

