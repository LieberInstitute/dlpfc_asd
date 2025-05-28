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

domain_layer_map <- c(
  Sp16D01 = "L2", Sp16D02 = "L3", Sp16D03 = "L3/4", Sp16D04 = "L6",
  Sp16D05 = "L4", Sp16D06 = "L1", Sp16D07 = "L5", Sp16D08 = "L5",
  Sp16D09 = "WM", Sp16D10 = "WM", Sp16D11 = "L1", Sp16D12 = "L3",
  Sp16D13 = "L1", Sp16D14 = "L2", Sp16D15 = "WM", Sp16D16 = "Vas"
)

# Function to translate domain to mouse layer columns
expand_layer <- function(layer) {
  if (layer == "L3/4") return(c("Layer3", "Layer4"))
  if (layer == "Vas") return("Layer1")
  return(gsub("L", "Layer", layer))
}
# Apply mapping: For each domain, what layers it corresponds to
domain_layer_expanded <- lapply(domain_layer_map, expand_layer)

################################################################################
# Read the mouse data
################################################################################
ref_dir <- here("/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses")

mouse_layer_df <- read.csv(here(ref_dir, "marker_genes_summary.csv"))

# Filter layer columns and reshape
layer_cols <- c("Layer1", "Layer2", "Layer3", "Layer4", "Layer5", "Layer6", "WM")

#filter for rank <= 1000
df_top200 <- mouse_layer_df |> filter(rank <= 200) |> filter(!duplicated(symbol)) |> arrange(rank)

colnames(mouse_layer_df)
#genes_mouse <- toupper(unique(mouse_layer_df$symbol))

###############################################################################
mouse_symbols <- df_top200$symbol
human_genes <- df_top200$best_gene_name
# Ensure gene names are available in spe_pb
valid_indices <- human_genes %in% rownames(spe_pb)

# Keep only those rows from df_top200 where best_gene_name is found in spe_pb
df_top200_filtered <- df_top200[valid_indices, ]
human_genes_filtered <- df_top200_filtered$best_gene_name

# Create a clean mapping from mouse genes to human genes
gene_map <- df_top200_filtered[, c("symbol", "best_gene_name")]
gene_map <- gene_map[!duplicated(gene_map$symbol), ]  # ensure uniqueness

# Subset expression matrix from spe_pb using human gene names
human_genes <- gene_map$best_gene_name
names(human_genes) <- gene_map$symbol  # optional, for reference

# Make sure genes exist in spe_pb
available_genes <- human_genes[human_genes %in% rownames(spe_pb)]

# Extract expression (rows = genes, cols = spots/domains)
mat_expr <- logcounts(spe_pb)[available_genes, , drop = FALSE]

# Z-score normalization per gene
mat_z <- t(scale(t(mat_expr)))

# # Transpose so genes are columns and domains are rows
# mat_z_t <- t(mat_z)
#
# # double check names
# colnames(mat_z_t)  # human gene names — will become columns
# rownames(mat_z_t)  # spatial domains — will become y-axis

mat_heatmap <- mat_z[ , human_genes]
colnames(mat_heatmap) <- human_genes

mouse_symbols <- names(colnames(mat_heatmap))  # original column names before renaming
human_genes <- as.character(colnames(mat_heatmap))  # current column names

# Create a data.frame for annotation
anno_df <- data.frame(
  Symbol = mouse_symbols,
  Gene = human_genes
)

combined_labels <- paste0(mouse_symbols, "\n", human_genes)

bottom_anno <- HeatmapAnnotation(
  label = anno_text(combined_labels, gp = gpar(fontsize = 8)),
  which = "column"
)

pdf(here(plot_dir, "mouse_genes_vs_human_domains_heatmap.pdf"), width = 16, height = 8)
Heatmap(
  mat_heatmap,
  name = "Z-score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = FALSE,  # hide default colnames
  bottom_annotation = bottom_anno,
  right_annotation = rowAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k16,
    col = list(BayesSpace = colors_bayesSpace),
    show_annotation_name = FALSE
  )
)
dev.off()

################################################################################
# Assign mouse symbols as column names
colnames(mat_heatmap) <- anno_df$Symbol

# Generate annotations (still using both Symbol and Gene for legend clarity)
bottom_anno <- HeatmapAnnotation(
  df = anno_df,
  which = "column",
  col = list(
    Symbol = symbol_colors,
    Gene = gene_colors
  ),
  annotation_name_side = "left",
  annotation_legend_param = list(
    Gene = list(title = "Human Gene"),
    Symbol = list(title = "Mouse Symbol")
  ),
  gp = gpar(fontsize = 8)
)

# Plot heatmap with Symbols as column names
pdf(here(plot_dir, "mouse_symbols_vs_human_domains_heatmap.pdf"), width = 16, height = 8)

Heatmap(
  mat_heatmap,
  name = "Z-score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = TRUE,  # now shows mouse symbols
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 8),
  bottom_annotation = bottom_anno,
  right_annotation = rowAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k16,
    col = list(BayesSpace = colors_bayesSpace),
    show_annotation_name = FALSE
  )
)

dev.off()


################################################################################
# Number of unique symbols and genes
n_symbols <- length(unique(anno_df$Symbol))
n_genes <- length(unique(anno_df$Gene))

# Generate distinct colors for each unique symbol and gene
library("Polychrome")

symbol_colors <- setNames(createPalette(n_symbols, seedcolors = c("#FF0000", "#00FF00", "#0000FF")),
    unique(anno_df$Symbol))
gene_colors <- setNames(createPalette(n_genes, seedcolors = c("#FFD700", "#E066FF", "#00EEEE")), unique(anno_df$Gene))


bottom_anno <- HeatmapAnnotation(
  df = anno_df,
  which = "column",
  col = list(
    Symbol = symbol_colors,
    Gene = gene_colors
  ),
  annotation_name_side = "left",
  annotation_legend_param = list(
    Gene = list(title = "Human Gene"),
    Symbol = list(title = "Mouse Symbol")
  ),
  gp = gpar(fontsize = 8)
)

pdf(here(plot_dir, "mouse_genes_vs_human_domains_heatmap2.pdf"), width = 16, height = 8)

Heatmap(
  mat_heatmap,
  name = "Z-score",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_column_names = TRUE,
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 8),
  bottom_annotation = bottom_anno,
  right_annotation = rowAnnotation(
    BayesSpace = colData(spe_pb)$BayesSpace_PCA_Harmony_k16,
    col = list(BayesSpace = colors_bayesSpace),
    show_annotation_name = FALSE
  )
)

dev.off()


