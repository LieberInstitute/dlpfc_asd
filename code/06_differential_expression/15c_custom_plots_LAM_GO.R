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
sim_mat <- rrvgo::calculateSimMatrix(go$GO_ID,
    orgdb = "org.Hs.eg.db",
    ont = "BP",
    method = "Rel")

# Keep terms represented in the matrix
go <- go |> filter(GO_ID %in% rownames(sim_mat))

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
    method = "OLO", #"GW",
    control = list(hclust = hc_average))

# Extract OLO ordering
olo_order <- seriation::get_order(hc_olo)

term_order <- hc_average$labels[olo_order]

# Rotate the original dendrogram to match OLO order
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
    p_dot+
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

go |> dplyr::select(position = order_index, Description, cluster)


########################################
## heatmap
########################################
library(purrr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)

# ------------------------------------------------------------
# 1. Select GO terms for the five biological themes
# ------------------------------------------------------------

theme_terms <- list(
    "Glutamate handling" = c(
        "modified amino acid metabolic process",
        "alpha-amino acid metabolic process",
        "carnitine metabolic process",
        #"organic acid transport",
        "carboxylic acid transport",
        "fatty acid metabolic process"#,
        #"organic anion transport"
    ),
    
    "Antioxidant defense" = c(
        "glutathione metabolic process",
        "sulfur compound metabolic process",
        "sulfur compound biosynthetic process",
        "response to toxic substance",
        "xenobiotic catabolic process"
    ),
    
    "Glial and neurovascular support" = c(
        "glial cell differentiation",
        "gliogenesis",
        "tissue homeostasis",
        "blood vessel diameter maintenance",
        "vascular process in circulatory system"
    ),
    
    "Immune regulation" = c(
        "negative regulation of leukocyte activation",
        "negative regulation of lymphocyte activation",
        "regulation of leukocyte proliferation",
        "myeloid leukocyte differentiation",
        "regulation of myeloid leukocyte differentiation"
    ),
    
    "Developmental processes" = c(
        "ossification",
        "osteoblast differentiation",
        "sensory organ development",
        "eye development",
        "regulation of neural precursor cell proliferation"
    )
)

theme_order <- names(theme_terms)

# Convert the term list to a data frame
theme_lookup <- tibble(
    theme = rep(names(theme_terms), lengths(theme_terms)),
    Description = unlist(theme_terms, use.names = FALSE)
)

# ------------------------------------------------------------
# 2. Match selected GO terms to the Wang results
# ------------------------------------------------------------

go_plot_df <- theme_lookup |>
    left_join(go |>
            dplyr::select(GO_ID, Description, padj, genes, cluster),
        by = "Description") |>
    filter(!is.na(GO_ID)) |>
    mutate(theme = factor(theme, levels = theme_order),
        cluster = as.character(cluster)) |>
    arrange(theme, padj)

# Report terms not found
missing_terms <- setdiff(theme_lookup$Description, go_plot_df$Description)

if (length(missing_terms) > 0) {
    message("GO terms not found:\n",
        paste(missing_terms, collapse = "\n"))
}

# Check selection
go_plot_df |>
    dplyr::select(theme, Description, cluster, padj) |>
    print(n = Inf)

# ------------------------------------------------------------
# 3. Match GO-associated genes to selected genes
# ------------------------------------------------------------
##read LAM DEGs
LAM_DEGs <- read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.2.csv"))
selected_genes <- c(
    "GRIN2C", "PRODH", "SLC13A5", "SLC1A2", "SLC7A11", "SLC7A10", 
    "BBOX1", "HYDIN", "ALDH9A1", "EYA1", "PIPOX","PLA2G5",
    "GSTM1", "GSTM3", "GSTM4", "ATP1A2", "EDNRB", "GPAM", "ELOVL2", 
    "CLDN10", "NQO1", "CD74", "VEGFA", "EGFR", "GJB6", "GJA1", 
    "SLC4A4", "GLI3", "MERTK", "AXL", "BMPR1B", "FGF2", "GLI3", "MAFB"
)
selected_genes <- unique(selected_genes)

go_membership <- go_plot_df |>
    dplyr::select(GO_ID, genes) |>
    mutate(gene_name = strsplit(as.character(genes), ",", fixed = TRUE)) |>
    dplyr::select(-genes) |>
    unnest(gene_name) |>
    mutate(gene_name = str_trim(gene_name)) |>
    filter(!is.na(gene_name),
        gene_name != "",
        gene_name %in% selected_genes) |>
    distinct(GO_ID, gene_name)

# ------------------------------------------------------------
# 4. Get gene logFC values
# ------------------------------------------------------------

gene_logfc <- LAM_DEGs |>
    filter(gene_name %in% selected_genes) |>
    distinct(gene_name, .keep_all = TRUE) |>
    dplyr::select(gene_name, logFC) |>
    filter(!is.na(logFC))

# Genes that occur in selected GO terms and have logFC
heatmap_genes <- selected_genes[selected_genes %in% go_membership$gene_name &
        selected_genes %in% gene_logfc$gene_name]

missing_genes <- setdiff(selected_genes, heatmap_genes)

cat("Selected genes:", length(selected_genes), "\n")
cat("Heatmap genes:", length(heatmap_genes), "\n")
cat("Excluded genes:", paste(missing_genes, collapse = ", "), "\n")

if (length(heatmap_genes) == 0) {
    stop("No selected genes overlap the chosen GO terms.")
}

# ------------------------------------------------------------
# 5. Construct GO term x gene logFC matrix
# ------------------------------------------------------------

# Start with NA for every term-gene combination
heatmap_mat <- matrix(
    NA_real_,
    nrow = nrow(go_plot_df),
    ncol = length(heatmap_genes),
    dimnames = list(go_plot_df$GO_ID, heatmap_genes)
)

logfc_values <- setNames(gene_logfc$logFC, gene_logfc$gene_name)

# Fill cells only where GO-gene membership exists
row_idx <- match(go_membership$GO_ID, rownames(heatmap_mat))

col_idx <- match(go_membership$gene_name, colnames(heatmap_mat))

valid <- !is.na(row_idx) & !is.na(col_idx)

heatmap_mat[cbind(row_idx[valid], col_idx[valid])] <- logfc_values[go_membership$gene_name[valid]]

# Replace GO IDs with descriptions
rownames(heatmap_mat) <- str_wrap(go_plot_df$Description, width = 42)

# ------------------------------------------------------------
# 6. Biological theme colors
# ------------------------------------------------------------

theme_cols <- c(
    "Glutamate handling" =  "#003A79",
    "Antioxidant defense" = "#D9A441",
    "Glial and neurovascular support" = "#4F8B9D",
    "Immune regulation" = "#B66A72",
    "Developmental processes" = "#6E9B65"
)

# Use the same Wang cluster colors from the dendrogram above
# cluster_cols from teh dendrogram_dotplot.

used_clusters <- unique(go_plot_df$cluster)

stopifnot(all(used_clusters %in% names(cluster_cols)))

# ------------------------------------------------------------
# 7. Two annotation strips on the left
# ------------------------------------------------------------

row_ha <- rowAnnotation(
    Theme = go_plot_df$theme,
    Wang_cluster = factor(go_plot_df$cluster, levels = names(cluster_cols)),
    
    col = list(Theme = theme_cols, Wang_cluster = cluster_cols),
    
    annotation_name_side = "top",
    
    # Annotation names above the colored strips
    annotation_name_gp = gpar(fontsize = 14, fontface = "bold"),
    
    simple_anno_size = unit(5, "mm"),
    
    # Annotation legends
    annotation_legend_param = list(
        Theme = list(
            title = "Biological theme",
            title_gp = gpar(fontsize = 15, fontface = "bold"),
            labels_gp = gpar(fontsize = 13)
        ),
        Wang_cluster = list(
            title = "Wang cluster",
            title_gp = gpar(fontsize = 15, fontface = "bold"),
            labels_gp = gpar(fontsize = 13)
        )
    )
)
# ------------------------------------------------------------
# 8. logFC color scale
# ------------------------------------------------------------

max_abs <- max(abs(heatmap_mat), na.rm = TRUE)

if (!is.finite(max_abs) || max_abs == 0) {
    stop("No nonzero logFC values available.")
}

logfc_col <- circlize::colorRamp2(c(-max_abs, 0, max_abs), c("#4575B4", "white", "#D73027"))

# ------------------------------------------------------------
# 9. Draw heatmap
# ------------------------------------------------------------

# Match adjusted p-values to heatmap gene order
gene_padj <- LAM_DEGs$adj.P.Val[match(colnames(heatmap_mat), LAM_DEGs$gene_name)]

# Significant genes = red; others = black
gene_label_cols <- ifelse(!is.na(gene_padj) & gene_padj < 0.05, "red", "black")

ht <- Heatmap(
    heatmap_mat,
    
    name = "logFC",
    col = logfc_col,
    
    # GO term labels
    row_names_side = "left",
    row_names_gp = gpar(fontsize = 15),
    row_names_max_width = unit(12, "cm"),
    
    # Gene labels
    column_names_side = "bottom",
    column_names_rot = 90,
    column_names_gp = gpar(fontsize = 15, col = gene_label_cols),
    
    left_annotation = row_ha,
    
    row_split = go_plot_df$theme,
    row_gap = unit(2.5, "mm"),
    
    # Biological theme titles between row groups
    row_title_gp = gpar(fontsize = 15, fontface = "bold"),
    
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    cluster_row_slices = FALSE,
    
    na_col = "white",
    
    rect_gp = gpar(col = "grey85", lwd = 0.5),
    
    # # Main title
    # column_title = "Selected genes",
    # column_title_gp = gpar(
    #   fontsize = 18,
    #   fontface = "bold"
    # ),
    
    # logFC legend
    heatmap_legend_param = list(
        title = "logFC",
        title_gp = gpar(fontsize = 15, fontface = "bold"),
        labels_gp = gpar(fontsize = 14)
    ),
    
    border = TRUE
)
draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    merge_legends = TRUE
)

# ------------------------------------------------------------
# 10. Save PDF
# ------------------------------------------------------------

pdf(
    file.path(plot_dir, "GO_five_themes_gene_logFC_heatmap.pdf"),
    width = 14, height = 16
)

draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right",
    merge_legends = TRUE
)

dev.off()
