## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/053be7b757462bdaca995c113c6dafd042f64465/code/05_spe_correct_cluster/23_SpD_heatmaps.R#L1

library("spatialLIBD")
library("tidyverse")
library("ComplexHeatmap")
library("dplyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
plot_dir <- here("plots", "06_differential_expression", "11_SpD_heatmaps", "test_probeset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### load data ####
## load psuedobulked sce data
spe_pb <- readRDS(here(input_dir,"spe_pseudobulk_only_Sp16D.rds"))
dim(spe_pb)

rownames(spe_pb) <- rowData(spe_pb)$gene_name

colors_bayesSpace <- Polychrome::palette36.colors(16)
names(colors_bayesSpace) <- levels(spe_pb$BayesSpace_PCA_Harmony_k16)

#### create annotations ####
spd_row_ha_simple <- rowAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k16,
    col = list(BayesSpace = colors_bayesSpace),
    show_annotation_name = FALSE ## to avoid intersection of annotation names
)

spd_col_ha_simple <- HeatmapAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k16,
    col = list(BayesSpace = colors_bayesSpace)
)


#### MeanRatio heatmap ####
## load marker gene data
load(here("processed-data", "04_spe_correct_cluster", "12_SpD_MeanRatio","marker_stats_MeanRatio_BayesSpace_PCA_Harmony_k16.Rdata"), verbose = TRUE)

marker_stats_top <- marker_stats |>
    filter(MeanRatio.rank <= 5, gene %in% rownames(spe_pb)) |>
    select(gene, MeanRatio.rank, BayesSpace = cellType.target) |>
    arrange(BayesSpace) |>
    column_to_rownames("gene")

marker_stats_top |> count(BayesSpace)

# write.csv(marker_stats |> filter(MeanRatio.rank <= 15, gene %in% rownames(spe_pb)) |>
#             select(MeanRatio.rank, gene, BayesSpace = cellType.target, gene_ensembl) |>
#             arrange(BayesSpace),
#           file = here("processed-data", "04_spe_correct_cluster", "12_SpD_MeanRatio", "top15_mean_ratio_genes_k16.csv"),
#           row.names = FALSE)

marker_stats_top$BayesSpace <- factor(marker_stats_top$BayesSpace)
# Create a named vector to match gene names to domains
gene_domains <- marker_stats_top$BayesSpace
names(gene_domains) <- rownames(marker_stats_top)

# Create column annotation for genes (x-axis)
MR_gene_col_ha <- HeatmapAnnotation(
  BayesSpace = gene_domains,#gene_domains[colnames(MR_markers_zscore)],
  col = list(BayesSpace = colors_bayesSpace)
)

MR_gene_row_ha <- rowAnnotation(df = marker_stats_top |> select(" " = BayesSpace))

#MR_gene_col_ha <- HeatmapAnnotation(df = marker_stats_top |> select(" " = BayesSpace),
#    col = list(df = colors_bayesSpace))

## extract z-scores
MR_markers_zscore <- scale(t(logcounts(spe_pb)[rownames(marker_stats_top),]))
dim(MR_markers_zscore)
MR_markers_zscore[1:5,1:5]
#stopifnot(all(colnames(MR_markers_zscore) == rownames(marker_stats_top)))

pdf(here(plot_dir, "ASD_mean_ratio_gene_heatmap_k16.pdf"), height = 10, width = 15)
Heatmap(MR_markers_zscore,
        name = "Z Score",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = grid::gpar(fontsize = 10),
        # row_split_gp = grid::gpar(fontsize = 10),
        # column_split = marker_stats_top$SpD,
        # row_split = gsub("\\.","\n",marker_stats_top$SpD),
        right_annotation = spd_row_ha_simple,
        bottom_annotation = MR_gene_col_ha
)
dev.off()


#### enrichment significant genes ####
## load data
sig_genes_k12 <- readRDS(here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "sig_genes_k12.rds"))
sig_genes_k12_enrichment <- sig_genes_k12[sig_genes_k12$model_type == "enrichment", ]

top5 <- as.data.frame(sig_genes_k12_enrichment) |>
  mutate(BayesSpace = factor(test)) |>
  group_by(BayesSpace) |>
  slice_head(n = 5) |>
  ungroup()

# # Rename 'stat' column to 't-stat'
# top15 <- top15 |>
#   rename(`t-stat` = stat)
#
# # Save as CSV to an existing folder `processed_data`
# write.csv(top15 |>
#             select(top, model_type, BayesSpace, gene, `t-stat`, pval, fdr, gene_index, logFC, ensembl),
#           file = here("processed-data", "04_spe_correct_cluster", "12_SpD_MeanRatio", "top15_enrichment_genes_k12.csv"),
#           row.names = FALSE)

enrichment_stats_top <- top5 |>
  mutate(BayesSpace = factor(test)) |>
  group_by(BayesSpace) |>
  slice_head(n = 5) |>
  ungroup() |>
  select(gene, top, BayesSpace)

enrichment_stats_top |> count(BayesSpace) |> arrange(n)

## extract z-scores
spe_pb_k12 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "test_probeset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "spe_pseudobulk-BayesSpace_PCA_Harmony_k16.rds"
    )
)
# rownames(spe_pb_k12) <- rowData(spe_pb_k12)$gene_name
# rownames(enrichment_stats_top) <- make.unique(as.character(enrichment_stats_top$gene))
# enrich_markers_zscore <- scale(t(logcounts(spe_pb)[rownames(enrichment_stats_top),]))

## fix error for repeated gene name; 1 gene is common between top5 sig genes in 2 SpDs
enrichment_stats_top_unique <- enrichment_stats_top |>
  group_by(gene) |>
  summarize(BayesSpace = paste(unique(BayesSpace), collapse = " & "), .groups = "drop")

enrichment_stats_top_unique |> count(BayesSpace) |>arrange(n)

# Set rownames to gene
rownames(enrichment_stats_top_unique) <- enrichment_stats_top_unique$gene

# Now you can subset logcounts safely
enrich_markers_zscore <- scale(t(logcounts(spe_pb)[rownames(enrichment_stats_top_unique),]))

dim(enrich_markers_zscore)
enrich_markers_zscore[1:5,1:5]

# ## gene annotations
# enrich_gene_row_ha <- rowAnnotation(df = enrichment_stats_top |> select(" " = BayesSpace),
#                                      col = list(BayesSpace = colors_bayesSpace))
# Add custom color for "Multiple" labels
library(scales)  # for rgb to hex conversio

# Get all unique BayesSpace labels (including combinations)
unique_domains <- unique(enrichment_stats_top_unique$BayesSpace)

# Create extended color mapping
colors_bayesSpace_ext <- setNames(character(length(unique_domains)), unique_domains)

for (domain in unique_domains) {
  if (domain %in% names(colors_bayesSpace)) {
    # Simple case: single domain
    colors_bayesSpace_ext[domain] <- colors_bayesSpace[domain]
  } else {
    # Combination case: split and blend
    domains_split <- strsplit(domain, " & ")[[1]]
    if (all(domains_split %in% names(colors_bayesSpace))) {
      # Get RGB values, average them
      rgb_vals <- sapply(colors_bayesSpace[domains_split], col2rgb)
      rgb_avg <- rowMeans(rgb_vals)
      colors_bayesSpace_ext[domain] <- rgb(rgb_avg[1], rgb_avg[2], rgb_avg[3], maxColorValue = 255)
    } else {
      # Fallback color if some label not found
      colors_bayesSpace_ext[domain] <- "#999999"
    }
  }
}
# Clean and reorder gene domain labels
gene_domains_cleaned <- enrichment_stats_top_unique$BayesSpace
names(gene_domains_cleaned) <- rownames(enrichment_stats_top_unique)

gene_order <- order(gene_domains_cleaned)
zscore_ordered <- enrich_markers_zscore[, gene_order, drop = FALSE]
gene_domains_cleaned_ordered <- gene_domains_cleaned[gene_order]

# colors_bayesSpace_ext <- c(colors_bayesSpace, "Multiple" = "#999")
# # Replace multiple domain labels with "Multiple"
# gene_domains_cleaned <- ifelse(
#     grepl("&", enrichment_stats_top_unique$BayesSpace),
#     "Multiple",
#     enrichment_stats_top_unique$BayesSpace
# )
# names(gene_domains_cleaned) <- rownames(enrichment_stats_top_unique)
#
# # Order genes by domain
# gene_order <- order(gene_domains_cleaned)
# # Reorder the gene columns of the heatmap matrix
# zscore_ordered <- enrich_markers_zscore[, gene_order, drop = FALSE]
#
# # Reorder domain labels
# gene_domains_cleaned_ordered <- gene_domains_cleaned[gene_order]

# Update heatmap annotation
enrich_gene_col_ha <- HeatmapAnnotation(
  BayesSpace = gene_domains_cleaned_ordered,
  col = list(BayesSpace = colors_bayesSpace_ext),
  show_annotation_name = TRUE
)

## plot heatmaps
pdf(here(plot_dir, "ASD_SpD_enrich_gene_heatmap_k16.pdf"), height = 10, width = 15)
Heatmap(enrich_markers_zscore,
        name = "Z Score",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        show_column_names = TRUE,
        row_names_gp = grid::gpar(fontsize = 10),
        # row_split_gp = grid::gpar(fontsize = 10),
        # column_split = marker_stats_top$SpD,
        right_annotation = spd_row_ha_simple,
        bottom_annotation = enrich_gene_col_ha
)
dev.off()
