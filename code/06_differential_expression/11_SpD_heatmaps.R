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
spe_pb <- readRDS(here(input_dir,"spe_pseudobulk_only_SpD.rds"))
dim(spe_pb)

rownames(spe_pb) <- rowData(spe_pb)$gene_name

colors_bayesSpace <- Polychrome::palette36.colors(12)
names(colors_bayesSpace) <- levels(spe_pb$BayesSpace_PCA_Harmony_k12)

#### create annotations ####
spd_row_ha_simple <- rowAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k12,
    col = list(BayesSpace = colors_bayesSpace),
    show_annotation_name = FALSE ## to avoid intersection of annotation names
)

spd_col_ha_simple <- HeatmapAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k12,
    col = list(BayesSpace = colors_bayesSpace)
)


#### MeanRatio heatmap ####
## load marker gene data
load(here("processed-data", "04_spe_correct_cluster", "12_SpD_MeanRatio","marker_stats_MeanRatio_BayesSpace_PCA_Harmony_k12.Rdata"), verbose = TRUE)

marker_stats_top <- marker_stats |>
    filter(MeanRatio.rank <= 5, gene %in% rownames(spe_pb)) |>
    select(gene, MeanRatio.rank, BayesSpace = cellType.target) |>
    arrange(BayesSpace) |>
    column_to_rownames("gene")

marker_stats_top |> count(BayesSpace)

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

pdf(here(plot_dir, "ASD_mean_ratio_gene_heatmap.pdf"), height = 10, width = 15)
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

