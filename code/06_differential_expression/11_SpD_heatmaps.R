## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/053be7b757462bdaca995c113c6dafd042f64465/code/05_spe_correct_cluster/23_SpD_heatmaps.R#L1

library("spatialLIBD")
library("tidyverse")
library("ComplexHeatmap")
library("dplyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
plot_dir <- here("plots", "06_differential_expression", "11_SpD_heatmaps", "final_dataset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### load data ####
## load psuedobulked sce data
spe_pb <- readRDS(here(input_dir,"spe_pseudobulk_only_SpD.rds"))
dim(spe_pb)

rownames(spe_pb) <- rowData(spe_pb)$gene_name

colors_bayesSpace <- Polychrome::palette36.colors(11)
names(colors_bayesSpace) <- levels(spe_pb$SpD_11)[order(spe_pb$BayesSpace_PCA_Harmony_k11)]
colors_bayesSpace <- colors_bayesSpace[levels(spe_pb$SpD_11)] #re-order

#### create annotations ####
spd_row_ha_simple <- rowAnnotation(
    BayesSpace = colData(spe_pb)$SpD_11,#BayesSpace_PCA_Harmony_k16,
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
sig_genes_k11 <- readRDS(here("processed-data", "04_spe_correct_cluster", "final_dataset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "sig_genes_k11.rds"))
sig_genes_k11_enrichment <- sig_genes_k11[sig_genes_k11$model_type == "enrichment", ]

bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |> select(cluster, layer_combo)

#add HP annotation to colData()
sig_genes_k11_enrichment$SpD_11 <- factor(lookup$layer_combo[
    match(sig_genes_k11_enrichment$test, lookup$cluster)
    ])

top5 <- as.data.frame(sig_genes_k11_enrichment) |>
    mutate(BayesSpace = factor(SpD_11)) |>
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
    mutate(BayesSpace = factor(SpD_11)) |>
    group_by(BayesSpace) |>
    slice_head(n = 5) |>
    ungroup() |>
    select(gene, top, BayesSpace)

enrichment_stats_top |> count(BayesSpace) |> arrange(n)

### save top 100 significant enrichment genes
enrichment_stats_top100 <- top5 |>
    mutate(BayesSpace = factor(SpD_11)) |>
    group_by(BayesSpace) |>
    slice_head(n = 100) |>
    ungroup() |>
    select
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "final_dataset")
write.csv(enrichment_stats_top100,
    here(data_dir_DEGs, "corrected_sig_genes_asd_k11.csv"),
    row.names = FALSE)

## extract z-scores
spe_pb_k11 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "spe_pseudobulk-BayesSpace_PCA_Harmony_k11.rds"
    )
)
# rownames(spe_pb_k12) <- rowData(spe_pb_k12)$gene_name
# rownames(enrichment_stats_top) <- make.unique(as.character(enrichment_stats_top$gene))
# enrich_markers_zscore <- scale(t(logcounts(spe_pb)[rownames(enrichment_stats_top),]))

## fix error for repeated gene name; 1 gene is common between top5 sig genes in 2 SpDs
enrichment_stats_top_unique <- enrichment_stats_top #|>
  # group_by(gene) |>
  # summarize(BayesSpace = paste(unique(BayesSpace), collapse = " & "), .groups = "drop")

enrichment_stats_top_unique |> count(BayesSpace) |>arrange(n)

# Set rownames to gene
rownames(enrichment_stats_top_unique) <- enrichment_stats_top_unique$gene

# Now you can subset logcounts safely
enrich_markers_zscore <- scale(t(logcounts(spe_pb)[rownames(enrichment_stats_top_unique),]))

dim(enrich_markers_zscore)
enrich_markers_zscore[1:5,1:5]

## prep data to handle genes in multiple domains
gene_domain_counts <- top5 |>
  group_by(gene) |>
  summarize(n_domains = n_distinct(BayesSpace),
            domain_combined = paste(sort(unique(BayesSpace)), collapse = " & "),
            .groups = "drop")
gene_domain_counts
# # A tibble: 75 × 3
#    gene      n_domains domain_combined
#    <chr>         <int> <chr>
#  1 ABCA2             1 Sp16D10
#  2 ADCYAP1R1         1 Sp16D13
#  3 AHCYL1            1 Sp16D13
#  4 AKT3              1 Sp16D02
#  5 ARHGAP36          1 Sp16D11
#  6 ATRNL1            1 Sp16D02
#  7 BAIAP3            2 Sp16D03 & Sp16D12
#  8 CA10              1 Sp16D03
#  9 CACNA2D1          2 Sp16D12 & Sp16D14
# 10 CARTPT            1 Sp16D12
# # ℹ 65 more rows
# # ℹ Use `print(n = ...)` to see more rows

gene_domain_counts <- gene_domain_counts |>
  mutate(BayesSpace_clean = ifelse(n_domains > 1, "Multiple", domain_combined))
gene_domains_cleaned <- gene_domain_counts$BayesSpace_clean
names(gene_domains_cleaned) <- gene_domain_counts$gene

# Maintain domain order, excluding "Multiple"
domain_order <- sort(unique(top5$BayesSpace))

ordered_gene_list <- c()

for (dom in domain_order) {
  these_genes <- gene_domain_counts$gene[
    gene_domains_cleaned == dom
  ]
  ordered_gene_list <- c(ordered_gene_list, these_genes)
}

# # Now add the "Multiple" category genes
# multiple_genes <- gene_domain_counts$gene[
#   gene_domains_cleaned == "Multiple"
# ]
# ordered_gene_list <- c(ordered_gene_list, multiple_genes)
length(ordered_gene_list)  ## check the length
#[1] 75

# Reorder domain labels
zscore_ordered <- enrich_markers_zscore[, ordered_gene_list]
gene_domains_cleaned_ordered <- gene_domains_cleaned[ordered_gene_list]

#olors_bayesSpace_ext <- c(colors_bayesSpace, "Multiple" = "#999")

# Update heatmap annotation
enrich_gene_col_ha <- HeatmapAnnotation(
  BayesSpace = gene_domains_cleaned_ordered,
  col = list(BayesSpace = colors_bayesSpace),
  show_annotation_name = TRUE
)

## plot heatmaps
pdf(here(plot_dir, "ASD_SpD_enrich_gene_heatmap_final.pdf"), height = 10, width = 15)
Heatmap(
  zscore_ordered,
  name = "Z Score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 10),
  right_annotation = spd_row_ha_simple,
  bottom_annotation = enrich_gene_col_ha
)
dev.off()




################################################################################
# Read the mouse data
################################################################################
ref_dir <- here("/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses")

mouse_layer_df <- read.csv(here(ref_dir, "marker_genes_summary.csv"))

# Filter layer columns and reshape
layer_cols <- c("Layer1", "Layer2", "Layer3", "Layer4", "Layer5", "Layer6", "WM")

#filter for rank <= 1000
df_top200 <- mouse_layer_df |> filter(rank <= 200) |> filter(!duplicated(symbol)) |> arrange(rank)

# keep full set
df_all <- mouse_layer_df
#df_all |> filter(duplicated(symbol))

# Function to create matrix (genes on columns, layers on rows)
make_heatmap_matrix <- function(df) {
  mat <- df %>%
    select(all_of(layer_cols)) %>%
    t()  # transpose: genes become columns
  colnames(mat) <- df$symbol
  rownames(mat) <- layer_cols
  mat
}

# row z-score scaling (center each layer)
zscore_matrix <- function(mat) {
  t(apply(mat, 1, function(x) scale(x)))
}

# Create matrices
mat_top200 <- make_heatmap_matrix(df_top200)
mat_all <- make_heatmap_matrix(df_all)

mat_top200_z <- zscore_matrix(mat_top200)
mat_all_z <- zscore_matrix(mat_all)

# Bottom annotation from best_gene_name
bottom_anno_200 <- HeatmapAnnotation(
  Symbol = anno_text(df_top200$symbol),
  BestGene = anno_text(df_top200$best_gene_name),
  annotation_name_side = "right"
)

# plot heatmaps
pdf(here(plot_dir, "top200_mouse_gene_heatmap.pdf"), height = 10, width = 15)
Heatmap(
  mat_top200_z,
  name = "Z-score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  column_title = "Top 200 Ranked Genes",
  row_title = "Cortical Layers",
  bottom_annotation = bottom_anno_200,
  col = colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
)
dev.off()

