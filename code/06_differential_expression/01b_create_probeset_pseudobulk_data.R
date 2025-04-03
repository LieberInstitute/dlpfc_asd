library("spatialLIBD")
library("HDF5Array")
library("scater")
library("compositions")
library("tidyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "01_pseudobulk_data")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
#spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "99_round_effect_test", "spe_ASD"))
message("Column names in spe:")
colnames(colData(spe))

message("Load probeset file spe object")
probeset_spe_path <- here("processed-data", "02_build_spe", "new_probeset_file_spe.rds")
probeset_spe <- readRDS(probeset_spe_path)
#unique(probeset_spe$sample_id)

message("colnames of spe and probeset_spe")
tail(colnames(spe))
# [1] "TGTTCTGCTCTGTCGT-1.15" "TGTTGCGTCCAAGATT-1.14" "TGTTGGAACCTTCCGC-1.15"
# [4] "TGTTGGAACGAGGTCA-1.15" "TGTTGGATGGACTTCT-1.15" "TGTTGGCCAGACCTAC-1.15"

tail(colnames(probeset_spe))
# [1] "TGTTGGAACCTTCCGC-1" "TGTTGGAACGAGGTCA-1" "TGTTGGAAGCTCGGTA-1"
# [4] "TGTTGGATGGACTTCT-1" "TGTTGGCCAGACCTAC-1" "TGTTGGCCTACACGTG-1"

common_keys <- intersect(spe$key, probeset_spe$key)
message("length of common keys:")
length(common_keys)
# [1] 67823

# Find indices of matching spots in spe and probeset_spe
spe_indices <- match(common_keys, spe$key)
probeset_indices <- match(common_keys, probeset_spe$key)

# Extract count matrix from probeset_spe for the matched spots
new_counts <- assay(probeset_spe, "counts")[, probeset_indices, drop = FALSE]

# Reorder new_counts based on the matching key order from spe_filtered and probeset_filtered
key_order <- match(spe$key[spe_indices], probeset_spe$key[probeset_indices])
new_counts <- new_counts[, key_order, drop = FALSE]

probeset_spe_filtered <- probeset_spe[, probeset_indices]

# Assign the new count data
assay(probeset_spe_filtered, "counts") <- new_counts
message("checking if order of rownames of filtered probeset spe object matches the new counts")
table(rownames(new_counts) == rownames(probeset_spe_filtered)) #check if ordered
#  TRUE
# 16782

# Transfer colData from spe to probeset_spe_filtered
colData(probeset_spe_filtered) <- colData(spe)[spe_indices, , drop = FALSE]
cat("Dimension of filetered probeset spe object", dim(probeset_spe_filtered))
# [1] 16782 67823

message("Saving filetered probeset rds")
saveRDS(probeset_spe_filtered, file.path(data_dir, "probeset_spe_filtered.rds"))

# Define the k values to process
k_values <- c(7, 9, 12, 16, 28)
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
# Iterate over each k value and save the pseudobulk results
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k

    message("Processing BayesSpace k=", k_nice)

    # Perform pseudobulk aggregation
    summed_k <- aggregateAcrossCells(
        probeset_spe_filtered,
        DataFrame(
            BayesSpace = probeset_spe_filtered[[paste0("BayesSpace_PCA_Harmony_k", k_nice)]],
            reg_sample_id = probeset_spe_filtered$sample_id
        )
    )

    message("Aggregation completed for k=", k_nice)
    message("Dimensions of summed data: ", paste(dim(summed_k), collapse = " x "))

    # Rename ncells to nspots
    colData(summed_k)$nspots <- colData(summed_k)$ncells
    colData(summed_k)$ncells <- NULL  # Remove the old column

    # Exploring nspots
    min_nspots <- 10
    message("Total nspots: ", sum(summed_k$nspots))
    message("Number of groups with nspots < ", min_nspots, ": ", sum(summed_k$nspots < min_nspots))
    message("Summary of nspots:")
    print(summary(summed_k$nspots))

    ## Adapted from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/registration_pseudobulk.R#L137-L154
    ## Drop pseudo-bulked samples that had low initial contribution of raw-samples.
    ## That is, pseudo-bulked samples that are not benefiting from the pseudo-bulking process to obtain higher counts.
    if (!is.null(min_nspots)) {
        message(
            Sys.time(),
            " dropping ",
            sum(summed_k$nspots < min_nspots),
            " pseudo-bulked samples that are below 'min_nspots'."
        )
        summed_k <- summed_k[, summed_k$nspots >= min_nspots]
    }

    if (is.factor(summed_k$BayesSpace)) {
        ## Drop unused var_registration levels if we had to drop some due to min_nspots:
        ## registration_variable equivalent here: BayesSpace
        summed_k$BayesSpace <- droplevels(summed_k$BayesSpace)
    }

    # Compute mitochondrial expression ratio
    is_mito <- which(seqnames(summed_k) == "chrM")
    summed_k$expr_chrM <- colSums(counts(summed_k)[is_mito, , drop = FALSE])
    summed_k$sum_umi <- colSums(counts(summed_k))
    summed_k$expr_chrM_ratio <- summed_k$expr_chrM / summed_k$sum_umi

    # Convert relevant variables
    summed_k$diagnosis <- factor(summed_k$diagnosis, levels = c("Control", "Autism"))
    summed_k$age <- as.numeric(summed_k$age)

    # Add PMI values
    summed_k$pmi <- as.numeric(spe$pmi[match(summed_k$reg_sample_id, spe$sample_id)])

    # Convert BayesSpace to factor
    summed_k$BayesSpace <- as.factor(summed_k$BayesSpace)

    # convert round to factor for batch effect test
    summed_k$round <- as.factor(summed_k$round)

    # Add group column
    summed_k$Visium_Reagent <- ifelse(summed_k$sample_id %in% problematic_samples, "lot_2", "lot_1")
    summed_k$Visium_Reagent <- as.factor(summed_k$Visium_Reagent)

    # Save the object
    saveRDS(summed_k, file = here(data_dir, paste0("round_test_summed_k", k_nice, ".rds")))

    message("Saved pseudobulk data for k=", k_nice)
    message("------------------------------------------------------------")

}


message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
