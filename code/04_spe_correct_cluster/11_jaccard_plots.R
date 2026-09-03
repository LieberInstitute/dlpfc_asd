## Compute the jaccard matrices for comparing clusters
## adaptaed from https://github.com/LieberInstitute/dlpfc_asd/blob/67ba56aeb3e2d3e85d98480c3fb0562023f608aa/code/04_spe_correct_cluster/11_jaccard.R#L1

library("ComplexHeatmap")
library("circlize")
library("viridisLite")
library("grid")
library("SpatialExperiment")
library("spatialLIBD")
library("here")
library("HDF5Array")

#set up directory
dir_plots <- here("plots", "04_spe_correct_cluster", "final_dataset", "11_jaccard_plots")
if(!dir.exists(dir_plots)) dir.create(dir_plots, recursive = TRUE)

##load data
old_spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
new_spe <- HDF5Array::loadHDF5SummarizedExperiment(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "spe_ASD_offset"
    )
)
dim(new_spe)
dim(old_spe)

k_values <- 7:12

#this code makes jaccard heatmaps for old k=11 vs new k values from 7 to 12.
pdf(
    file.path(dir_plots, "jaccard_BayesSpace_old_k11_vs_new_k07_k12.pdf"),
    width = 8,
    height = 8
)

col_fun <- circlize::colorRamp2(
    c(0, 0.5, 1),
    viridisLite::plasma(3)
)

## Fixed reference clustering
old_cluster_col <- "BayesSpace_PCA_Harmony_k11"

for (k in k_values) {

    k_name <- sprintf("%02d", k)

    new_cluster_col <- paste0(
        "BayesSpace_PCA_Harmony_k",
        k_name
    )

    message("Comparing ",
            old_cluster_col,
            " vs ",
            new_cluster_col)

    ## Match spots present in both objects
    common_spots <- intersect(
        colnames(old_spe),
        colnames(new_spe)
    )

    message("Common spots: ", length(common_spots))

    ## Subset both objects to the common spots
    old_tmp <- old_spe[, common_spots]
    new_tmp <- new_spe[, common_spots]

    ## Sanity check
    stopifnot(identical(colnames(old_tmp), colnames(new_tmp)))

    ## Extract clusters
    old_cluster <- as.character(
        colData(old_tmp)[[old_cluster_col]]
    )

    new_cluster <- as.character(
        colData(new_tmp)[[new_cluster_col]]
    )

    comparison <- data.frame(
        cluster_old = old_cluster,
        cluster_new = new_cluster
    )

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


    draw(
    Heatmap(
        jaccard,
        name = "Jaccard",
        col = col_fun,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        rect_gp = gpar(col = "white"),
        row_names_gp = gpar(fontsize = 12),
        column_names_gp = gpar(fontsize = 12),
        column_title = paste0("Old k11 vs New k", k_name), 
        cell_fun = function(j, i, x, y, width, height, fill) {
            grid.text(
                sprintf("%.3f", jaccard[i, j]),
                x, y,
                gp = gpar(fontsize = 10)
            )
        }
    )
)
}

dev.off()

# # this code looks at the old vs new same k values eg: old k7 vs new k7
# pdf(
#     file.path(dir_plots, "jaccard_BayesSpace_old_vs_new_k07_k12.pdf"),
#     width = 8,
#     height = 8
# )
# 
# col_fun <- circlize::colorRamp2(
#     c(0, 0.5, 1),
#     viridisLite::plasma(3)
# )
# 
# 
# for (k in k_values) {
# 
#     k_name <- sprintf("%02d", k)
# 
#     cluster_col <- paste0(
#         "BayesSpace_PCA_Harmony_k",
#         k_name
#     )
# 
#     message("Processing ", cluster_col)
# 
# 
#     ## extract clusters
#     old_cluster <- colData(old_spe)[[cluster_col]]
#     new_cluster <- colData(new_spe)[[cluster_col]]
# 
# 
#     ## make sure labels are character
#     old_cluster <- as.character(old_cluster)
#     new_cluster <- as.character(new_cluster)
# 
# 
#     ## ensure same spots/cells are compared
#     if (!identical(colnames(old_spe), colnames(new_spe))) {
#         stop("Spot names do not match for ", cluster_col)
#     }
# 
# 
#     comparison <- data.frame(
#         cluster_old = old_cluster,
#         cluster_new = new_cluster
#     )
# 
# 
#     old_clusters <- sort(unique(comparison$cluster_old))
#     new_clusters <- sort(unique(comparison$cluster_new))
# 
# 
#     jaccard <- matrix(
#         0,
#         nrow = length(old_clusters),
#         ncol = length(new_clusters),
#         dimnames = list(
#             paste0("Old_", old_clusters),
#             paste0("New_", new_clusters)
#         )
#     )
# 
# 
#     for (i in seq_along(old_clusters)) {
# 
#         old <- comparison$cluster_old == old_clusters[i]
# 
#         for (j in seq_along(new_clusters)) {
# 
#             new <- comparison$cluster_new == new_clusters[j]
# 
#             intersection <- sum(old & new)
#             union <- sum(old | new)
# 
#             jaccard[i, j] <- intersection / union
#         }
#     }
# 
# 
#     draw(
#     Heatmap(
#         jaccard,
#         name = "Jaccard",
#         col = col_fun,
#         cluster_rows = FALSE,
#         cluster_columns = FALSE,
#         rect_gp = gpar(col = "white"),
#         row_names_gp = gpar(fontsize = 12),
#         column_names_gp = gpar(fontsize = 12),
#         column_title = paste0("Old k11 vs New k", k_name),
#         cell_fun = function(j, i, x, y, width, height, fill) {
#             grid.text(
#                 sprintf("%.3f", jaccard[i, j]),
#                 x, y,
#                 gp = gpar(fontsize = 10)
#             )
#         }
#     )
# )
# }
# 
# dev.off()
# 
