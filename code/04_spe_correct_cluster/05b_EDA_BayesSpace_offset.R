##Manisha Barse, August 2026
##script related to testing BayesSpace clustering with offset
##EDA

## Required libraries
library("here")
library("sessioninfo")
library("SpatialExperiment")
library("spatialLIBD")
library("HDF5Array")
library("tidyverse")
library("dplyr")

## Load the data
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "final_dataset", "spe_postQC"))

k=11
k_nice <- sprintf("%02d", k)

message("k:", k_nice)

name= "PCA_Harmony"
## Create output directories
dir_plots <- here("plots", "04_spe_correct_cluster", "final_dataset", "05_BayesSpace_test_offset", paste0("offset_clusters_BayesSpace-", name), paste0(name, "_k", k_nice))


dir_rdata <- here("processed-data", "04_spe_correct_cluster", "final_dataset", "05_BayesSpace_test_offset", paste0("offset_clusters_BayesSpace-", name))

bayesSpace_name <- paste0("BayesSpace_",name,"_k", k_nice)

##############################################
## Visualize BayesSpace results
##############################################
##add code to inspect spots with and without offset
# we need to load spe again to make the plots as we are adding offset to the array_row.
message(Sys.time(), " - Visualize clusters")
sample_ids <- unique(spe$sample_id)

## create color pallet
cols <- Polychrome::palette36.colors(k)
if(k ==2) cols <- cols[seq(2)] ## fix return 3 colors bug

cluster_df <- read.csv(here(dir_rdata,"offset_clusters_BayesSpace","BayesSpace_PCA_Harmony_k11", "clusters.csv"))
spe$key2 <- paste0(colnames(spe), "_", spe$sample_id)
all(cluster_df$key == spe$key2) #TRUE
idx <- match(spe$key2, cluster_df$key)
stopifnot(!anyNA(idx))

## add cluster labels back to spe
spe[[bayesSpace_name]] <- factor(cluster_df$cluster[idx])
#names(cols) <- sort(unique(spe[[bayesSpace_name]]))

#   Use 'vis_grid_clus' to preserve all spots (including overlaps)
p_list = vis_grid_clus(
    spe = spe,
    clustervar = bayesSpace_name,
    pdf_file = here(dir_plots, paste0(bayesSpace_name, "-ALL.pdf")),
    sort_clust = FALSE,
    colors = cols,
    spatial = FALSE,
    point_size = 2
)

#  Vis_clus for each sample
walk(sample_ids, function(samp){
    spot_plot <- vis_clus(
        spe = spe,
        sampleid = samp,
        clustervar = bayesSpace_name,
        # sort_clust = FALSE,
        colors = cols,
        point_size = 2
    )
    ggsave(spot_plot, filename = here(dir_plots, paste0(bayesSpace_name, "-", samp, ".pdf")))
})

##BayesSpace::spatialPlot
p_offset <- spatialPlot(
    spe,
    "sample_id",
    color = NA
) +
    labs(
        fill = "Sample",
        title = "Offset check"
    )


ggsave(
    filename = file.path(dir_plots, "BayesSpace_spatial_offset_check.pdf"),
    plot = p_offset#,
    #width = 8,
    #height = 24
)

##check mappings of clusters with and without offset
without_offset_cluster_df <- read.csv(here("processed-data", "04_spe_correct_cluster", "final_dataset", "05_BayesSpace", "clusters_BayesSpace-PCA_Harmony", "clusters_BayesSpace", "BayesSpace_PCA_Harmony_k11", "clusters.csv"))

comparison <- merge(
    without_offset_cluster_df,
    cluster_df,
    by = "key",
    suffixes = c("_old", "_new")
)
table(comparison$cluster_old == comparison$cluster_new)

mean(comparison$cluster_old == comparison$cluster_new) #74.2% spots are in agreement

#2x2 table old vs new
table(old = comparison$cluster_old, new = comparison$cluster_new)

library("mclust")
adjustedRandIndex(comparison$cluster_old, comparison$cluster_new)

comparison |>
    group_by(sample_id = sub(".*_", "", key)) |>
    summarise(
        agreement = mean(cluster_old == cluster_new)
    )

#Agreement per sample:
comparison |>
    mutate(sample_id = sub(".*_", "", key)) |>
    group_by(sample_id) |>
    summarise(
        n_spots = n(),
        agreement = mean(cluster_old == cluster_new),
        changed = sum(cluster_old != cluster_new)
    )

#per sample cluster comparisons
comparison |>
    mutate(sample_id = sub(".*_", "", key)) |>
    filter(cluster_old != cluster_new) |>
    count(sample_id, cluster_old, cluster_new) |>
    arrange(sample_id, desc(n))

## add old and new clusters to spe, check changd spots, make vis_grid plot
spe$old_cluster <- comparison$cluster_old[match(spe$key2, comparison$key)]
spe$new_cluster <- comparison$cluster_new[match(spe$key2, comparison$key)]
spe$changed <- spe$old_cluster != spe$new_cluster ##changed spots
p_list = vis_grid_clus(
    spe = spe,
    clustervar = "changed",
    pdf_file = here(dir_plots, paste0("changed", bayesSpace_name, "-ALL.pdf")),
    sort_clust = FALSE,
    colors = c("FALSE"="grey40", "TRUE"="blue"),
    #spatial = FALSE,
    point_size = 2
)

##escheR plot
library("escheR")
idx <- which(spe$changed)
mismatch_df <- as.data.frame(colData(spe[, idx]))
sample_test <- unique(spe$sample_id)[1]

spe_single <- spe[, spe$sample_id == sample_test]

p <- make_escheR(spe_single)
names(ggplot_build(p)$data[[1]])
# cluster_order <- c("4", "1", "8", "9", "11", "2", "7", "6", "10", "5", "3")
# cluster_labels <- c(
#     "1" = "bad L1",
#     "2" = "L4",
#     "3" = "DWM",
#     "4" = "Vasc",
#     "5" = "SWM",
#     "6" = "L5b",
#     "7" = "L5a",
#     "8" = "L1",
#     "9" = "L2",
#     "10" = "L6",
#     "11" = "L3"
# )
# spe$old_cluster <- factor(spe$old_cluster, levels = cluster_order)
cluster_labels <- levels(spe$old_cluster)
cols <- c("#FE00FA", "grey20", "#1CFFCE", "#B00068", "#2ED9FF", "#E4E1E3", "#FEAF16", "#3283FE", "#90AD1C", "#F6222E", "#16FF32")
names(cols) <- cluster_labels
plot_list <- lapply(unique(spe$sample_id), function(sample_test){

    spe_single <- spe[, spe$sample_id == sample_test]
    spe_single$old_cluster <- factor(spe_single$old_cluster)
    spe_single$mismatch <- factor(ifelse(spe_single$changed, "X", NA),
                                  levels = "X")

    # k <- length(levels(spe_single$old_cluster))
    # 
    # cols <- Polychrome::palette36.colors(k)
    # names(cols) <- levels(spe_single$old_cluster)

    make_escheR(spe_single) |>
        add_fill(var = "old_cluster", point_size = 0.7) |>
        add_ground(var = "old_cluster", stroke = 0.5, point_size = 0.7) |>
        add_symbol(var = "mismatch", size = 0.5) +
        scale_fill_manual(values = cols) +
        scale_color_manual(values = cols, labels = cluster_labels, name = "SpD") +
        scale_shape_manual(values = c(X = 4)) +
        guides(
            color = "none",
            shape = guide_legend(title = "Cluster mismatch")
        )  +
        ggtitle(sample_test) +
        theme(
            plot.title = element_text(size = 12, hjust = 0.5)
        )
})
library(ggpubr)
combined <- ggarrange(
    plotlist = plot_list,
    ncol = 4,
    nrow = 4,
    common.legend = TRUE,
    legend = "right"
)

ggsave(
    file.path(dir_plots, "cluster_mismatch_overlay2.pdf"),
    combined,
    width = 12,
    height = 12
)

####Jaccard Heatmap

old_clusters <- sort(unique(comparison$cluster_old))
new_clusters <- sort(unique(comparison$cluster_new))

jaccard <- matrix(
    0,
    nrow = length(old_clusters),
    ncol = length(new_clusters),
    dimnames = list(
        paste0("Old_", old_clusters),
        paste0("New_", new_clusters)
    )
)
for (i in seq_along(old_clusters)) {
    old <- comparison$cluster_old == old_clusters[i]

    for (j in seq_along(new_clusters)) {
        new <- comparison$cluster_new == new_clusters[j]

        intersection <- sum(old & new)
        union <- sum(old | new)

        jaccard[i, j] <- intersection / union
    }
}

old_names <- c(
    "Old_bad_L1", "Old_L4", "Old_DWM", "Old_Vasc", "Old_SWM",
    "Old_L5b", "Old_L5a", "Old_L1", "Old_L2", "Old_L6", "Old_L3"
)

new_names <- c(
    "New_bad_L1", "New_L4", "New_DWM", "New_Vasc", "New_SWM",
    "New_L5b", "New_L5a", "New_L1", "New_L2", "New_L6", "New_L3"
)

rownames(jaccard) <- old_names
colnames(jaccard) <- new_names

desired_old <- c(
    "Old_Vasc",
    "Old_bad_L1",
    "Old_L1",
    "Old_L2",
    "Old_L3",
    "Old_L4",
    "Old_L5a",
    "Old_L5b",
    "Old_L6",
    "Old_SWM",
    "Old_DWM"
)
desired_new <- c(
    "New_Vasc",
    "New_bad_L1",
    "New_L1",
    "New_L2",
    "New_L3",
    "New_L4",
    "New_L5a",
    "New_L5b",
    "New_L6",
    "New_SWM",
    "New_DWM"
)

jaccard <- jaccard[desired_old, desired_new]
#complex heatmap
library(ComplexHeatmap)
library(circlize)
library(viridisLite)
library(grid)
pdf(
    file = file.path(dir_plots, "jaccard_BayesSpace_offset_check.pdf"),
    width = 8,
    height = 8
)

col_fun <- circlize::colorRamp2(c(0, 0.5, 1), viridisLite::plasma(3))

Heatmap(
    jaccard,
    name = "Jaccard",
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    rect_gp = gpar(col = "white"),
    row_names_gp = gpar(fontsize = 12),
    column_names_gp = gpar(fontsize = 12),
    cell_fun = function(j, i, x, y, width, height, fill) {
        grid.text(sprintf("%.3f", jaccard[i, j]), x, y, gp = gpar(fontsize = 10))
    }
)

dev.off()

## make the 2x2 table with layer annoatations
old_factor <- factor(comparison$cluster_old, levels = old_clusters, labels = old_names)
new_factor <- factor(comparison$cluster_new, levels = new_clusters, labels = new_names)
table(old = old_factor, new = new_factor)
# add layer order
old_factor <- factor(old_factor, levels = desired_old)
new_factor <- factor(new_factor, levels = desired_new)
options(width = 200)
table(old = old_factor, new = new_factor)
## in the future, also plot reduced dims by cluster

# slurmjobs::job_single('05_BayesSpace', create_shell = TRUE, memory = '25G', command = "Rscript 05_BayesSpace.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
