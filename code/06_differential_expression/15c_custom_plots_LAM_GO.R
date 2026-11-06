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
library(seriation)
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

# 100 DEGs query vector
gene_query <- LAM_DEGs |> pull(gene_name)

# Load LAM clusterProfiler results
go_df <- read.csv(here(data_dir_LAM_GO, "GO_sig_terms_genes_LAM_05.csv"))
go_df$Description

options(device = "pdf")

# ------------------------------------------------------------
# 0. Column names and parameters
# ------------------------------------------------------------

go_id       <- "ID"
go_desc     <- "Description"
go_padj     <- "p.adjust"
go_ratio    <- "GeneRatio"
go_count    <- "Count"
go_genes    <- "genes"
go_ontology <- "ONTOLOGY"

padj_cutoff <- 0.05
max_terms_left <- 82

similarity_threshold <- 0.40

# ------------------------------------------------------------
# 1. Prepare significant GO BP terms
# ------------------------------------------------------------

go <- go_df |>
    transmute(
        GO_ID = as.character(.data[[go_id]]),
        Description = as.character(.data[[go_desc]]),
        padj = as.numeric(.data[[go_padj]]),
        GeneRatio = as.character(.data[[go_ratio]]),
        Count = as.numeric(.data[[go_count]]),
        genes = as.character(.data[[go_genes]]),
        go_ontology = as.character(.data[[go_ontology]])
    ) |>
    filter(!is.na(GO_ID),
        !is.na(padj),
        padj < padj_cutoff,
        go_ontology == "BP") |>
    arrange(padj) |>
    distinct(GO_ID, .keep_all = TRUE) |>
    slice_head(n = max_terms_left)

if (nrow(go) < 2) {
    stop("At least two significant GO BP terms are needed.")
}

# Parse GeneRatio
ratio_parts <- strsplit(go$GeneRatio, "/", fixed = TRUE)

go$GeneRatio_num <- vapply(ratio_parts, function(x) {
    if (length(x) == 2) {
        as.numeric(x[1]) / as.numeric(x[2])
    } else {
        NA_real_
    }
}, numeric(1))

# ------------------------------------------------------------
# 2. Calculate Wang semantic similarity
# ------------------------------------------------------------
sim_mat_wang <- sim_mat
sim_mat <- rrvgo::calculateSimMatrix(go$GO_ID,
    orgdb = "org.Hs.eg.db",
    ont = "BP",
    method = "Rel")
sim_mat <- sim_mat_wang
# Keep terms represented in the matrix
go <- go |>
    filter(GO_ID %in% rownames(sim_mat))

sim_mat <- sim_mat[go$GO_ID, go$GO_ID, drop = FALSE]

if (nrow(go) < 2 || any(!is.finite(sim_mat))) {
    stop("Insufficient terms or non-finite similarities.")
}

# Convert similarity to distance
dist_mat <- as.dist(1 - sim_mat)

# ------------------------------------------------------------
# 3. Average-linkage hierarchical clustering
# ------------------------------------------------------------

hc_average <- stats::hclust(dist_mat, method = "average") 

# ------------------------------------------------------------
# 4. Optimal Leaf Ordering (OLO) leaf ordering
# ------------------------------------------------------------

# Use the existing average-linkage tree.
# OLO: Keeps the hierarchical tree structure intact, but reorders the leaves
# (terminal nodes) along the horizontal axis to minimize the sum of distances
# (or path length) between adjacent leaves.
# GW changes branch orientation, not tree topology.

hc_olo <- seriation::seriate(dist_mat,
    method = "OLO",
    #"GW",
    control = list(hclust = hc_average))

# Extract GW ordering
olo_order <- seriation::get_order(hc_olo)

term_order <- hc_average$labels[olo_order]

# Rotate the original dendrogram to match GW order
dend <- as.dendrogram(hc_average)

dend_olo <- stats::reorder(dend,
    wts = setNames(seq_along(term_order), term_order),
    agglo.FUN = min)

# Use the actual dendrogram order for every panel
term_order <- labels(dend_olo)

# ------------------------------------------------------------
# 5. Cut original tree by semantic similarity
# ------------------------------------------------------------

cluster_assignments <- stats::cutree(hc_average, h = 1 - similarity_threshold)

# Order clusters by first appearance
cluster_order <- unique(unname(cluster_assignments[term_order]))

cluster_labels <- setNames(sprintf("C%02d", seq_along(cluster_order)), as.character(cluster_order))

n_clusters <- length(cluster_order)

# ------------------------------------------------------------
# 6. Prepare plotting data
# ------------------------------------------------------------

go <- go |>
    mutate(
        cluster = cluster_labels[as.character(cluster_assignments[GO_ID])],
        order_index = match(GO_ID, term_order),
        neglog10_padj = -log10(pmax(padj, .Machine$double.xmin)),
        Description_short = stringr::str_wrap(Description, width = 60)
    ) |>
    arrange(order_index)

n <- nrow(go)

# First term at the top
go$y <- n - seq_len(n) + 1

go$cluster <- factor(go$cluster, levels = sprintf("C%02d", seq_len(n_clusters)))

# Automatically assigned cluster colors
cluster_cols <- setNames(grDevices::hcl.colors(n_clusters, palette = "Dark 3"),
    levels(go$cluster))

# Boundaries between adjacent clusters
cluster_boundaries <- go |>
    mutate(changed = cluster != lag(cluster)) |>
    filter(!is.na(changed) & changed) |>
    pull(y) + 0.5

# ------------------------------------------------------------
# 7. Dendrogram
# ------------------------------------------------------------

dend_data <- ggdendro::dendro_data(dend_olo, type = "rectangle")

seg_plot <- dend_data$segments |>
    transmute(
        x_plot = y,
        y_plot = n - x + 1,
        xend_plot = yend,
        yend_plot = n - xend + 1
    )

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
    scale_x_reverse(limits = c(max(hc_average$height) * 1.05, -0.05), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    theme_void(base_size = 9) +
    theme(plot.margin = margin(5, 0, 5, 0))

# ------------------------------------------------------------
# 8. Cluster strip
# ------------------------------------------------------------

p_cluster <- ggplot(go, aes(x = 1, y = y, fill = cluster)) +
    geom_tile(width = 1, height = 0.95) +
    scale_fill_manual(values = cluster_cols) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(5, 0, 5, 0))

# ------------------------------------------------------------
# 9. GO-term labels
# ------------------------------------------------------------

p_terms <- ggplot(go, aes(
    x = 0.015,
    y = y,
    label = Description_short,
    color = cluster
)) +
    geom_hline(yintercept = cluster_boundaries,
        color = "grey60",
        linewidth = 0.5) +
    geom_text(hjust = 0,
        size = 3,
        lineheight = 0.95) +
    scale_color_manual(values = cluster_cols) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(5, 2, 5, 0))

# ------------------------------------------------------------
# 10. Enrichment dot plot
# ------------------------------------------------------------

p_dot <- ggplot(go, aes(x = GeneRatio_num, y = y)) +
    geom_hline(yintercept = cluster_boundaries,
        color = "grey60",
        linewidth = 0.5) +
    geom_point(aes(size = Count, color = neglog10_padj), alpha = 0.95) +
    scale_y_continuous(
        limits = c(0.5, n + 0.5),
        breaks = go$y,
        labels = NULL,
        expand = c(0, 0)
    ) +
    scale_color_gradient(
        low = "#4575B4",
        high = "#D73027",
        name = expression(-log[10]("adjusted p"))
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

# ------------------------------------------------------------
# 11. Assemble panels
# ------------------------------------------------------------

left_panel <-
    p_dend +
    p_cluster +
    p_terms +
    p_dot +
    patchwork::plot_layout(widths = c(1.5, 0.2, 2, 2)) +
    patchwork::plot_annotation(
        title = "GO Biological Process enrichment",
        subtitle = paste0("Wang semantic similarity | ", n_clusters, " clusters")
    )


# ------------------------------------------------------------
# 12. Save plot
# ------------------------------------------------------------

plot_file <- file.path(plot_dir, "dendogram_dotplot_wang_OLO.pdf")
ggsave(
    filename = plot_file,
    plot = left_panel,
    width = 10,
    height = 12,
    dpi = 300
)

# ------------------------------------------------------------
# 13. Inspect final ordering
# ------------------------------------------------------------

go |>
    dplyr::select(position = order_index, Description, cluster)
