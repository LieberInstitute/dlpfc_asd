## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/devel/code/05_spe_correct_cluster/05.5_qTune.R - Louise Huuki-Myers, Nov 2024
## Run BayesSpace qTune on selected reduced dim for k2-28

## Required libraries
library("spatialLIBD")
library("BayesSpace")
library("HDF5Array")
library("getopt")
library("here")
library("sessioninfo")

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

## Create output directories
plot_dir <- here("plots", "04_spe_correct_cluster","test_probeset", "05.5b_qTune")
if(!dir.exists(plot_dir)) dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

data_dir <- here("processed-data", "04_spe_correct_cluster","test_probeset", "05.5_qTune")
if(!dir.exists(data_dir)) dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")

spe_hdf5_path <- here("processed-data", "04_spe_correct_cluster","test_probeset", opt$spe)
stopifnot(file.exists(spe_hdf5_path))

spe <- HDF5Array::loadHDF5SummarizedExperiment(here(spe_hdf5_path))
stopifnot(dimred %in% reducedDimNames(spe))

# reducedDimNames(spe)
#  [1] "10x_pca"      "10x_tsne"     "10x_umap"     "PCA_p1"       "PCA_p2"
#  [6] "TSNE"         "UMAP"         "HARMONY"      "UMAP.HARMONY" "TSNE.HARMONY"

#### Cluster Prep ####
message(Sys.time(), " - Set Up Clustering")
## Set Seed
set.seed(20241202)

cluster_file <- here("processed-data","04_spe_correct_cluster","test_probeset","05_BayesSpace", "clusters_BayesSpace-PCA_Harmony", "clusters_BayesSpace", "BayesSpace_PCA_Harmony_k03", "clusters.csv")

cluster_data <- read.csv(cluster_file)

# #Identify spots from cluster 1 at k = 03
# cluster_1_spots <- cluster_data$key[cluster_data$cluster == 1]
# # length(cluster_1_spots)
# # [1] 3782
# spe_filtered <- spe[, !colData(spe)$key %in% cluster_1_spots]
# # dim(spe_filtered)
# # [1] 18514 43855

## for test_probeset data, cluster 2 shows WM region
cluster_2_spots <- cluster_data$key[cluster_data$cluster == 2]
length(cluster_2_spots)
spe_filtered <- spe[, !colData(spe)$key %in% cluster_2_spots]
dim(spe_filtered)

## Set the BayesSpace metadata using code from
## https://github.com/edward130603/BayesSpace/blob/master/R/spatialPreprocess.R#L43-L46
metadata(spe_filtered)$BayesSpace.data <- list(platform = "Visium", is.enhanced = FALSE)

## Fix colaname for row and col
spe_filtered$row <- spe_filtered$array_row
spe_filtered$col <- spe_filtered$array_col


## pick number of clusters
## qTune uses PCA - replace w/ HARMONY reduced dims
message("Use '", dimred, "' as 'HARMONY'")
reducedDim(spe_filtered, "PCA") <- reducedDim(spe_filtered, dimred)

message(Sys.time(), " - qTune")
spe_filtered <- qTune(spe_filtered, qs=seq(2, 28), platform="Visium")

message("attribute spe")
attr(spe_filtered, "q.logliks")

## save model's log likelihood
message(Sys.time(), " - Done qTune, save and plot")
write.csv(attr(spe_filtered, "q.logliks"), file = here(data_dir, sprintf("new_qTune_logliks_%s.csv", name)))

# qplot
pdf(here(plot_dir, sprintf("new_BayesSpace_asd_qplot_%s.pdf", name)))
qPlot(spe_filtered)
dev.off()

# slurmjobs::job_single('05.5_qTune', create_shell = TRUE, memory = '25G', command = "Rscript 05.5_qTune.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
