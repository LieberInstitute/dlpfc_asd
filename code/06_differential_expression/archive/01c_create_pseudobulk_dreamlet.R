library("spatialLIBD")
library("spatialExperiment")
library("HDF5Array")
library("dreamlet")
library("readxl")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
#spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe))

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

## add lookup table
bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)

#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])

colData(spe)$SpD_11 <- as.character(colData(spe)$SpD_11)
colData(spe)$SpD_11 <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe)$SpD_11))

message("------------------------------------------------------------")

# Define the k values to process
k <- c(11)
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
 # Add group column
spe$sample_processing <- ifelse(spe$sample_id %in% problematic_samples, "batch_2", "batch_1")

## retain is_mito information; simialr to 01b_create_pseudobulk_muscat.R
rowData(spe)$is_mito <- seqnames(spe) == "chrM"

is.matrix(assay(spe, "counts")) #FALSE
assay(spe, "counts") <- as.matrix(assay(spe, "counts"))

#  pseudobulk results
k_nice <- sprintf("%02d", k)  # Format k

message("Processing BayesSpace using dramlet for k=", k_nice)

# Perform pseudobulk aggregation
summed_k <- aggregateToPseudoBulk(
    spe,
    assay = "counts",
    cluster_id = "SpD_11",#BayesSpace_PCA_Harmony_k11
    sample_id = "sample_id",
    verbose = TRUE

)
# cluster_var <- 'SpD_11'
# colData(spe)$cluster_id <- as.factor(colData(spe)[[cluster_var]])
# colData(spe)$sample_id <- as.factor(colData(spe)$sample_id)  # ensure it's factor
# #spe$id <- paste0(spe$SpD_11, spe$sample_id)
# summed_k <- aggregateToPseudoBulk(
#     spe,
#     assay = "counts",
#     cluster_id = "SpD_11",#BayesSpace_PCA_Harmony_k11
#     sample_id = "id",
#     verbose = TRUE
#
# )

# test <- aggregateToPseudoBulk(
#     spe,
#     assay = "counts",
#     cluster_id = "diagnosis",
#     sample_id = "id",
#     verbose = TRUE
#
# )
message("Aggregation completed for k=", k_nice)
message("Dimensions of summed data: ", paste(dim(summed_k), collapse = " x "))
message("Assays: ")
assayNames(summed_k) # levels(spe$SpD_11)
metadata(summed_k) ## similar to muscat

# No ncells directly
library(muscat)
cellCounts(summed_k)

## make this per layer-domain
# # Add nspots (n.cells) if not already in colData
# if (!"nspots" %in% colnames(colData(summed_k))) {
#     colData(summed_k)$nspots <- cellCounts(summed_k)
# }
#
# # Add mitochondrial fraction
# is_mito <- grep("^MT-|^chrM$", rowData(summed_k)$gene_search)
# colData(summed_k)$sum_umi <- colSums(counts(summed_k))
# colData(summed_k)$expr_chrM <- colSums(counts(summed_k)[is_mito, , drop=FALSE])
# colData(summed_k)$expr_chrM_ratio <- colData(summed_k)$expr_chrM / colData(summed_k)$sum_umi

head(as.logical(rowData(summed_k)$is_mito))

# Convert relevant variables
summed_k$diagnosis <- factor(summed_k$diagnosis, levels = c("Control", "Autism"))
summed_k$age <- as.numeric(summed_k$age)

# Add PMI values
summed_k$pmi <- as.numeric(summed_k$pmi) #as.numeric(spe$pmi[match(summed_k$reg_sample_id, spe$sample_id)])

# convert round to factor for batch effect test
summed_k$round <- as.factor(summed_k$round)

summed_k$sample_processing <- as.factor(summed_k$sample_processing)

# #add to colData()
# colData(summed_k)[[paste0("SpD_", k_nice)]] <- factor(lookup$layer_combo[
#     match(colData(summed_k)[[paste0("SpD_", k_nice)]], lookup$cluster)
# ])
# Save the object
saveRDS(summed_k, file = here(data_dir, paste0(
    "final_dataset_dreamlet_k", k_nice, ".rds"
)))

message("Saved pseudobulk data for k=", k_nice)
message("------------------------------------------------------------")



## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
