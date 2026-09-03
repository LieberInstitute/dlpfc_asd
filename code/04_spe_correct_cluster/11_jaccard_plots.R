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

######
#jaccard new k9 vs old k11 with SpD -layer names
##########
old_cluster_col <- "BayesSpace_PCA_Harmony_k11"
new_cluster_col <- "BayesSpace_PCA_Harmony_k09"

## Match spots present in both SPEs
common_spots <- intersect(
    colnames(old_spe),
    colnames(new_spe)
)

message("Old spots: ", ncol(old_spe))
message("New spots: ", ncol(new_spe))
message("Common spots: ", length(common_spots))

old_tmp <- old_spe[, common_spots]
new_tmp <- new_spe[, common_spots]

## Extract clusters
old_cluster <- as.character(
    colData(old_tmp)[[old_cluster_col]]
)

new_cluster <- as.character(
    colData(new_tmp)[[new_cluster_col]]
)
## Give manual names
old_map <- c(
    "Sp11D01" = "drop L1",
    "Sp11D02" = "L4",
    "Sp11D03" = "DWM",
    "Sp11D04" = "Vasc",
    "Sp11D05" = "SWM",
    "Sp11D06" = "L5b",
    "Sp11D07" = "L5a",
    "Sp11D08" = "L1",
    "Sp11D09" = "L2",
    "Sp11D10" = "L6",
    "Sp11D11" = "L3"
)

new_map <- c(
    "Sp09D01" = "SWM",
    "Sp09D02" = "L6",
    "Sp09D03" = "L2",
    "Sp09D04" = "L1",
    "Sp09D05" = "L5",
    "Sp09D06" = "DWM",
    "Sp09D07" = "L4",
    "Sp09D08" = "L3",
    "Sp09D09" = "Vasc"
)

## Convert cluster numbers to SpD names
old_cluster <- unname(old_map[old_cluster])
new_cluster <- unname(new_map[new_cluster])

## Create comparison table
comparison <- data.frame(
    cluster_old = old_cluster,
    cluster_new = new_cluster
)

## Define desired SpD order
old_clusters <- c(
    "Vasc", "drop L1", "L1", "L2", "L3", "L4",
    "L5a", "L5b", "L6", "SWM", "DWM"
)

new_clusters <- c(
    "Vasc", "L1", "L2", "L3", "L4",
    "L5", "L6", "SWM", "DWM"
)

##Jaccard
jaccard <- matrix(
    0,
    nrow = length(old_clusters),
    ncol = length(new_clusters),
    dimnames = list(
        old_clusters,
        new_clusters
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
col_fun <- circlize::colorRamp2(
    c(0, 0.5, 1),
    viridisLite::plasma(3)
)

pdf(
    file.path(
        dir_plots,
        "jaccard_BayesSpace_old_k11_vs_new_k09.pdf"
    ),
    width = 9,
    height = 8
)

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
        row_names_side = "left",
        column_title = "Old k11 vs New k09",
        column_title_gp = gpar(fontsize = 14),
        cell_fun = function(j, i, x, y, width, height, fill) {
            grid.text(
                sprintf("%.3f", jaccard[i, j]),
                x,
                y,
                gp = gpar(fontsize = 10)
            )
        }
    )
)

dev.off()


### code to check how many spots are in agreement 
 library(dplyr)
comparison <- data.frame(
    key = common_keys,
    cluster_old = old_cluster,
    cluster_new = new_cluster
)
comparison$cluster_old <- factor(
    comparison$cluster_old,
    levels = old_clusters
)

comparison$cluster_new <- factor(
    comparison$cluster_new,
    levels = new_clusters
)
table(
    old = comparison$cluster_old,
    new = comparison$cluster_new
)
#          new
# old       Vasc   L1   L2   L3   L4   L5   L6  SWM  DWM
#   Vasc    1181  116   70   39   31   20   29   24   13
#   drop L1   63 1249  289  154  125  118  162  188  146
#   L1         8 4526  126   58   71   38   46   28   60
#   L2         8  190 7462  350   90   39   36   31   71
#   L3        10   93  676 7366  401   68   59   23   46
#   L4         1   26   22  880 7291  112   47   16   44
#   L5a        0   21   26   48  994 3463  321   16   46
#   L5b        1   33   21   29   41 6388  336   14   41
#   L6         3   39   70   54   30  413 7676  285   68
#   SWM        8   54   73   47   38   70  314 4555  392
#   DWM       26   99  106   67   52   47   20  469 4747
adjustedRandIndex(
    comparison$cluster_old,
    comparison$cluster_new
)#0.6427591

mean(comparison$cluster_old == comparison$cluster_new) #[1] 0.6778522

comparison |>
    mutate(
        sample_id = sub(".*_", "", key),
        agreement = cluster_old == cluster_new
    ) |>
    count(sample_id, agreement) |>
    tidyr::pivot_wider(
        names_from = agreement,
        values_from = n,
        names_prefix = "agreement_",
        values_fill = 0
    )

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
