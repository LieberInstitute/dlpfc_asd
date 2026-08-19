## Manisha Barse, August 2026, script edited to include BayesSpace offset
## Adapted from Louise Huuki-Myers, Nov 2024
## Run BayesSpace w/ spatialDLPFC marker genes - run clustering
## Adapted from https://github.com/LieberInstitute/spatial_NAc/blob/f3538df2e932f537f8670bf708f2ff9434ef5d91/code/05_harmony_BayesSpace/05-BayesSpace_k_search.R

## Required libraries
library("here")
library("sessioninfo")
library("SpatialExperiment")
library("spatialLIBD")
library("BayesSpace")
library("tidyverse")
library("HDF5Array")
# if (!requireNamespace("package_name", quietly = TRUE)) {
#   install.packages("Polychrome", repos="http://R-Forge.R-project.org")
#   install.packages("getopt")
# }
library("Polychrome")
library("getopt")

## get input file from params
spec <- matrix(
    c(
        c("spe", "dimred", "name"),
        c("s", "d", "n"),
        c("1", "2", "3"),
        c("character", "character", "character"),
        c("spe filename", "Dimension Reduction", "name for output")
    ),
    ncol = 5
)
opt <- getopt(spec)

#opt = list(spe= "spe_postQC", dimred= "HARMONY", name= "PCA_Harmony")

## get opts
dimred <- opt$dimred
name <- opt$name

message("Load spe from:", opt$spe)
message("Dimension Reduction:", dimred)
message("Output name:", name)

spe_hdf5_path <- here("processed-data", "04_spe_correct_cluster", opt$spe)
stopifnot(file.exists(spe_hdf5_path))

## Choose k
k <- as.numeric(
    #   Only one of these environment variables will be defined, so grab the
    #   defined one (handle SGE or SLURM)
    paste0(Sys.getenv("SLURM_ARRAY_TASK_ID"), Sys.getenv("SGE_TASK_ID"))
)
#k=11
k_nice <- sprintf("%02d", k)

message("k:", k_nice)

## Load the data
message(Sys.time(), " - Load HDF5 SPE")
spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(spe_hdf5_path))
stopifnot(dimred %in% reducedDimNames(spe_original))
## we want to preserve the positional coordinates of spe for making plots as BayesSpace offset uses array_row for offset
spe <- spe_original 

## Set Seed
set.seed(20241120)

## Create output directories
dir_plots <- here("plots", "04_spe_correct_cluster", "05_BayesSpace_offset", paste0("offset_clusters_BayesSpace-", name), paste0(name, "_k", k_nice))
if(!dir.exists(dir_plots)) dir.create(dir_plots, showWarnings = FALSE, recursive = TRUE)

dir_rdata <- here("processed-data", "04_spe_correct_cluster", "05_BayesSpace_offset", paste0("offset_clusters_BayesSpace-", name))
if(!dir.exists(dir_rdata)) dir.create(dir_rdata, showWarnings = FALSE, recursive = TRUE)

## Set the BayesSpace metadata using code from
## https://github.com/edward130603/BayesSpace/blob/master/R/spatialPreprocess.R#L43-L46
metadata(spe)$BayesSpace.data <- list(platform = "Visium", is.enhanced = FALSE)

##############################################
# Add offsets for joint BayesSpace clustering
##############################################
## do offset so we can run BayesSpace
##reference: https://github.com/LieberInstitute/spatialDLPFC/blob/d2ccd7820f6d9ab886888e1c8615f05340d51005/code/analysis/01_build_spe/01_build_spe.R#L653-L657
## https://github.com/edward130603/BayesSpace/blob/ba8b42211ef1581d31a659766559bd6e42be3acc/R/spatialCluster.R#L244-L246

#spe_orig <- spe
auto_offset_row <- as.numeric(factor(unique(spe$sample_id))) * 100
names(auto_offset_row) <- unique(spe$sample_id)
spe$array_row <- colData(spe)$array_row + auto_offset_row[spe$sample_id] ## this sets vertical stacking
#spe$col <- colData(spe)$array_col

stopifnot(
    length(spe$array_row) == ncol(spe),
    #length(spe$col) == ncol(spe),
    !anyNA(spe$array_row)#,
    #!anyNA(spe$col)
)

## Make pixel coordinates available for clusterPlot()
spe$pxl_col_in_fullres <- spatialCoords(spe)[, "pxl_col_in_fullres"]
spe$pxl_row_in_fullres <- spatialCoords(spe)[, "pxl_row_in_fullres"]


# offset check plot
p_offset <- clusterPlot(
    spe,
    "sample_id",
    color = NA
) +
    labs(
        fill = "Sample",
        title = "Offset check"
    )


ggsave(
    filename = file.path(dir_plots, "BayesSpace_offset_check.pdf"),
    plot = p_offset#,
    #width = 8,
    #height = 24
)
ggsave(p_offset, filename = here(dir_plots, "bayes_space_clusterPlot_offset.png"))
##############################################
## Run BayesSpace
##############################################
message(Sys.time(), " - Running spatialCluster: k=", k, ", dimred = ", dimred)
spe <- BayesSpace::spatialCluster(spe, use.dimred = dimred, q = k, nrep = 20000)

message(Sys.time(), " - Format and Export")

table(spe$spatial.cluster)

spe$bayesSpace_temp <- as.factor(spe$spatial.cluster)
bayesSpace_name <- paste0("BayesSpace_",name,"_k", k_nice)
colnames(colData(spe))[ncol(colData(spe))] <- bayesSpace_name

#spe <- add_key(spe, overwrite = overwrite)
# spe$key <- paste0(colnames(spe), "_", spe$sample_id)
# stopifnot(!any(duplicated(spe$key)))

cluster_export(
    spe,
    bayesSpace_name,
    cluster_dir = here(dir_rdata, "offset_clusters_BayesSpace")
)

##############################################
## Visualize BayesSpace results
##############################################
##add code to inspect spots with and without offset
# we need to load spe again to make the plots as we are adding offset to the array_row.
message(Sys.time(), " - Visualize clusters")
sample_ids <- unique(spe$sample_id)
# k=12
# k_nice <- sprintf("%02d", k)
# dir_plots <- here("plots", "04_spe_correct_cluster", "final_dataset", "05_BayesSpace_test_offset", paste0("offset_clusters_BayesSpace-", name), paste0(name, "_k", k_nice))
if(!dir.exists(dir_plots)) dir.create(dir_plots, showWarnings = FALSE, recursive = TRUE)
## create color pallet
cols <- Polychrome::palette36.colors(k)
if(k ==2) cols <- cols[seq(2)] ## fix return 3 colors bug
bayesSpace_name <- paste0("BayesSpace_",name,"_k", k_nice)

cluster_df <- read.csv(here(dir_rdata,"offset_clusters_BayesSpace", bayesSpace_name, "clusters.csv"))
## Create key for matching
spe_original$key2 <- paste0(colnames(spe_original), "_", spe_original$sample_id)
all(cluster_df$key == spe_original$key2)
idx <- match(spe_original$key2, cluster_df$key)
stopifnot(!anyNA(idx))

## add cluster labels back to spe_original
spe_original[[bayesSpace_name]] <- factor(cluster_df$cluster[idx])
names(cols) <- sort(unique(spe_original[[bayesSpace_name]]))
#   Use 'vis_grid_clus' to preserve all spots (including overlaps)
p_list = vis_grid_clus(
    spe = spe_original,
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
        spe = spe_original,
        sampleid = samp,
        clustervar = bayesSpace_name,
        # sort_clust = FALSE,
        colors = cols,
        point_size = 2
    )
    ggsave(spot_plot, filename = here(dir_plots, paste0(bayesSpace_name, "-", samp, ".pdf")))
})

# ##BayesSpace::spatialPlot
# p_offset <- spatialPlot(
#     spe,
#     "sample_id",
#     color = NA
# ) +
#     labs(
#         fill = "Sample",
#         title = "Offset check"
#     )
#
#
# ggsave(
#     filename = file.path(dir_plots, "BayesSpace_spatial_offset_check.pdf"),
#     plot = p_offset#,
#     #width = 8,
#     #height = 24
# )

# ##check mappings of clusters with and without offset
# without_offset_cluster_df <- read.csv(here("processed-data", "04_spe_correct_cluster", "final_dataset", "05_BayesSpace", "clusters_BayesSpace-PCA_Harmony", "clusters_BayesSpace", "BayesSpace_PCA_Harmony_k11", "clusters.csv"))
#
# comparison <- merge(
#     without_offset_cluster_df,
#     cluster_df,
#     by = "key",
#     suffixes = c("_old", "_new")
# )
# table(comparison$cluster_old == comparison$cluster_new)
#
# mean(comparison$cluster_old == comparison$cluster_new)
# table(
#     old = comparison$cluster_old,
#     new = comparison$cluster_new
# )
# library(mclust)
# adjustedRandIndex(
#     comparison$cluster_old,
#     comparison$cluster_new
# )
#  library(dplyr)
#
# comparison |>
#     group_by(sample_id = sub(".*_", "", key)) |>
#     summarise(
#         agreement = mean(cluster_old == cluster_new)
#     )
# comparison |>
#     mutate(sample_id = sub(".*_", "", key)) |>
#     group_by(sample_id) |>
#     summarise(
#         n_spots = n(),
#         agreement = mean(cluster_old == cluster_new),
#         changed = sum(cluster_old != cluster_new)
#     )
# comparison |>
#     mutate(sample_id = sub(".*_", "", key)) |>
#     filter(cluster_old != cluster_new) |>
#     count(sample_id, cluster_old, cluster_new) |>
#     arrange(sample_id, desc(n))
#
# spe$old_cluster <- comparison$cluster_old[
#     match(spe$key2, comparison$key)
# ]
#
# spe$new_cluster <- comparison$cluster_new[
#     match(spe$key2, comparison$key)
# ]
#
# spe$changed <- spe$old_cluster != spe$new_cluster
# p_list = vis_grid_clus(
#     spe = spe,
#     clustervar = "changed",
#     pdf_file = here(dir_plots, paste0("changed", bayesSpace_name, "-ALL.pdf")),
#     sort_clust = FALSE,
#     colors = c("FALSE"="grey40", "TRUE"="blue"),
#     #spatial = FALSE,
#     point_size = 2
# )
##BayesSpace::spatialPlot
## in the future, also plot reduced dims by cluster

# slurmjobs::job_single('05_BayesSpace', create_shell = TRUE, memory = '25G', command = "Rscript 05_BayesSpace.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
