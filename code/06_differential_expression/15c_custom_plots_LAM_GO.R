##Manisha Barse, October 2026
## script to make different versions of custom plots to explain LAM GO terms

library(SpatialExperiment)
library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(tidyr)
library(org.Hs.eg.db)
library(ggdendro)
library(patchwork)
library(circlize)
library(scales)
library(here)

set.seed(123)
plot_dir <- here("plots", "06_differential_expression", "15c_custom_heatmap_LAM")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", 
    "03i_layer_adjusted_vmf_covars", "offset"
)
data_dir_LAM_GO <- here("processed-data", "06_differential_expression", "09_GO", "offset")

##read LAM DEGs
LAM_DEGs <- read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))

# 100 DEGs query vector
gene_query <- LAM_DEGs |> pull(gene_name)

# Load LAM clusterProfiler results
go_df <- read.csv(here(data_dir_LAM_GO, "GO_sig_terms_genes_LAM_05.csv"))
go_df$Description

options(device = "pdf")
# use headers
go_id      <- "ID"
go_desc    <- "Description"
go_padj    <- "p.adjust"
go_ratio   <- "GeneRatio"
go_count   <- "Count"
go_genes   <- "genes"#"geneID"
go_ontology <- "ONTOLOGY"
deg_id     <- "gene_id"
deg_logfc  <- "logFC"

# Threshold and number of terms shown on the left
padj_cutoff <- 0.05
max_terms_left <- 50

# Number of genes to display in the heatmap
max_genes_heatmap <- 30

go <- go_df |>
    transmute(
        GO_ID = .data[[go_id]],
        Description = .data[[go_desc]],
        padj = as.numeric(.data[[go_padj]]),
        GeneRatio = as.character(.data[[go_ratio]]),
        Count = as.numeric(.data[[go_count]]),
        genes = as.character(.data[[go_genes]]),
        go_ontology = as.character(.data[[go_ontology]])
    ) |>
    filter(!is.na(GO_ID), !is.na(padj), padj < padj_cutoff)

if (!is.null(go_ontology)) {
    go <- go |> filter(go_ontology == "BP")
}

# Convert GeneRatio, e.g. "25/300", into a numeric value
go <- go |>
    mutate(GeneRatio_num = vapply(strsplit(GeneRatio, "/", fixed = TRUE), function(x) {
        if (length(x) == 2) {
            as.numeric(x[1]) / as.numeric(x[2])
        } else {
            NA_real_
        }
    }, numeric(1))) |>
    arrange(padj) |>
    distinct(GO_ID, .keep_all = TRUE) |>
    slice_head(n = max_terms_left)

if (nrow(go) < 2) {
    stop("At least two significant GO BP terms are needed for clustering.")
}

# Calculate semantic similarity between GO terms
sim_mat <- rrvgo::calculateSimMatrix(
    go$GO_ID, orgdb = "org.Hs.eg.db", ont = "BP", method = "Rel") ##default:0.7

# Cluster terms using semantic distance
dist_mat <- as.dist(1 - sim_mat)
hc <- hclust(dist_mat, method = "average") #default is "complete": max distance between clusters

# Cut the dendrogram into broad groups.
# Adjust k to control the number of colored clusters.
n_clusters <- min(16, nrow(go) - 1)
cluster_assignments <- cutree(hc, k = n_clusters)

go$cluster <- factor(cluster_assignments[go$GO_ID], levels = sort(unique(cluster_assignments)))

#set colors
cluster_levels <- levels(go$cluster)

cluster_cols <- setNames(grDevices::hcl.colors(nlevels(go$cluster), palette = "Dark 3"),
    levels(go$cluster))

#left side dendogram
# Order GO terms by dendrogram leaves
term_order <- hc$labels[hc$order]

go <- go |>
    slice(match(term_order, GO_ID)) |>
    mutate(
        Description_short = stringr::str_wrap(Description, width = 60),
        neglog10_padj = -log10(pmax(padj, 1e-300))
    )

n <- nrow(go)

# Extract dendrogram segments
dend <- ggdendro::dendro_data(hc, type = "rectangle")

# IMPORTANT: use different names so original coordinates
# are not overwritten during transformation
seg_plot <- dend$segments |>
    dplyr::transmute(
        x_plot    = y,
        y_plot    = n - x + 1,
        xend_plot = yend,
        yend_plot = n - xend + 1
    )

# Dendrogram: leaves on the right, branches extending left
p_dend <- ggplot() +
    geom_segment(
        data = seg_plot,
        aes(
            x = x_plot,
            y = y_plot,
            xend = xend_plot,
            yend = yend_plot
        ),
        color = "black",
        linewidth = 0.45
    ) +
    scale_x_reverse(limits = c(1.05, -0.05), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    theme_void(base_size = 9) +
    theme(plot.margin = margin(5, 0, 5, 0))

#After the go table is ordered by term_order, set the row positions once
#to ensure other panels use the same vertical positions
go <- go |>
    mutate(y = nrow(go) - row_number() + 1)

n <- nrow(go)


# GO-term labels with cluster colors
# Colored cluster strip beside the dendrogram
p_cluster <- ggplot(go, aes(x = 1, y = y, fill = cluster)) +
    geom_tile(width = 1, height = 0.95) +
    scale_fill_manual(values = cluster_cols) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(5, 0, 5, 0))
# Find boundaries between consecutive clusters
cluster_boundaries <- go |>
    arrange(desc(y)) |>
    mutate(cluster_changed = cluster != lag(cluster)) |>
    filter(cluster_changed) |>
    pull(y)


# GO-term labels
p_terms <- ggplot(go, aes(
    y = y,
    x = 0.015,
    label = Description_short,
    color = cluster
)) +
    geom_hline(
        yintercept = cluster_boundaries + 0.5,
        color = "grey60",
        linewidth = 0.5
    ) +
    geom_text(hjust = 0,
        size = 3,
        lineheight = 0.95) +
    scale_color_manual(values = cluster_cols) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    theme_void() +
    theme(legend.position = "none")

# Enrichment dot plot
p_dot <- ggplot(go, aes(x = GeneRatio_num, y = y)) +
    geom_hline(
        yintercept = cluster_boundaries + 0.5,
        color = "grey60",
        linewidth = 0.5
    ) +
    geom_point(aes(size = Count, color = padj), alpha = 0.95) +
    scale_y_continuous(
        limits = c(0.5, n + 0.5),
        breaks = go$y,
        labels = NULL,
        expand = c(0, 0)
    ) +
    scale_color_gradient(
        low = "#D73027",
        high = "#4575B4",
        trans = "log10",
        name = "Adjusted p-value",
        guide = guide_colorbar(reverse = TRUE)
    ) +
    scale_size_continuous(name = "Genes in term", range = c(2, 5)) +
    labs(title = "Enrichment", x = "Gene ratio", y = NULL) +
    theme_classic(base_size = 10) +
    theme(
        plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "bottom",
        legend.box = "vertical",
        plot.margin = margin(2, 2, 2, 0)
    )

left_panel <- p_dend + p_cluster + p_terms + p_dot +
    patchwork::plot_layout(widths = c(1.5, 0.10, 2, 2)) +
    patchwork::plot_annotation(title = "GO Biological Process enrichment", subtitle = "Significant terms clustered by semantic similarity")


############
## Save
##########
plot_file <- file.path(plot_dir, "dendogram_dotplot.pdf")
ggsave(
    filename = plot_file, plot = left_panel, width = 9, height = 11, dpi = 300
)
