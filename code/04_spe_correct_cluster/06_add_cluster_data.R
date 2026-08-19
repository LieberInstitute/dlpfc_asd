## September 2024, Louise Huuki-Myers (Update Nov w/ SVGm data)
## Add clustering data to spe object


## Required libraries
library("here")
library("sessioninfo")
library("SpatialExperiment")
library("spatialLIBD")
library("HDF5Array")
library("tidyverse")

## Load the data
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_postQC"))

#### Add any missing colData ###

#### Load BayesSpace clustering data ####
bayes_cluster_fn <- list.files(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "05_BayesSpace_offset",
        "offset_clusters_BayesSpace-PCA_Harmony",
        "offset_clusters_BayesSpace"
    ),
    recursive = TRUE,
    full.names = TRUE
)

### For desired values of k ###
#k_values <- c("k07", "k09", "k16", "k28")
## Filter BayesSpace cluster files for the desired k-values
#filtered_bayes_cluster_fn <- bayes_cluster_fn[grepl(paste(k_values, collapse = "|"), bayes_cluster_fn)]
#bayes_clusters <- map2(filtered_bayes_cluster_fn, map(str_split(filtered_bayes_cluster_fn, "/"), 12), function(file, name) {

## map(str_split(bayes_cluster_fn, "/"), 12): there is an additional folder for test_probeset, so change to 13
#bayes_clusters <- map2(bayes_cluster_fn, map(str_split(bayes_cluster_fn, "/"), 13), function(file, name) {
bayes_clusters <- map2(bayes_cluster_fn, map_chr(str_split(bayes_cluster_fn, "/"), \(x) x[13]), function(file, name) {
    sp = sprintf("Sp%02d", parse_number(name))
    clus <- read.csv(file) |>
        mutate(cluster = factor(paste0(sp, "D", str_pad(cluster, 2, pad = "0"))))

    colnames(clus)[2] <- name
    return(clus)
})

bayes_clusters_tab <- purrr::reduce(bayes_clusters, dplyr::left_join, by = c("key"))
head(bayes_clusters_tab)

## fix double BrNum in key if identical
## bayes_clusters_tab$key <- gsub("(^.*?_Br[0-9]+)_Br[0-9+]+$", "\\1", bayes_clusters_tab$key)

identical(colnames(spe), bayes_clusters_tab$key) ##FALSE
bayes_clusters_tab$key <- NULL ## to avoid duplication with spe later

bayes_clusters_tab[1:5, 1:5]

## only add BayesSpace data for now
all_clusters <- cbind(bayes_clusters_tab)

dim(all_clusters)
#[1] 67821    27 for test_probeset

# > dim(all_clusters)
# [1] 68672    22 for with offset. k=17to21 failed at launch and requeued

## bind tables
colData(spe) <- cbind(colData(spe), all_clusters)

colnames(colData(spe))


#### Save data ####
message(Sys.time(), " - Saving HDF5 SPE")
saveHDF5SummarizedExperiment(
    spe,
    dir = here("processed-data", "04_spe_correct_cluster", "spe_ASD_offset"),
    replace = TRUE
)

# slurmjobs::job_single('06_add_cluster_data', create_shell = TRUE, memory = '20G', command = "Rscript 06_add_cluster_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

