library("spatialLIBD")
library("HDF5Array")
library("scater")
library("tidyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
cell_type_col <- "cellType_broad_hc"
data_dir <- here("processed-data", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### Load the data ####
## message(Sys.time(), " - Load HDF5 SPE")
# spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))

types <- c("neuropil", "non_neuropil")  # define the two types
k_values <- c(12) # Define the k values to process

for (type in types) {

    message("Processing type: ", type)

    # Load SPE
    spe_path <- here(data_dir, paste0("spe_", type, "_SpD8"))
    spe_SpD8 <- HDF5Array::loadHDF5SummarizedExperiment(spe_path)
    dim(spe_SpD8)
    
    # drop image data for pseudobulked objects
    spatialCoords(spe_SpD8) <- NULL
    imgData(spe_SpD8) <- NULL
    
    # Iterate over each k value and save the pseudobulk results
    for (k in k_values) {
        k_nice <- sprintf("%02d", k)  # Format k
        message("Processing BayesSpace k=", k_nice)

        # Perform pseudobulk aggregation
        summed_k <- aggregateAcrossCells(
            spe_SpD8,
            DataFrame(
                BayesSpace = spe_SpD8[[paste0("BayesSpace_PCA_Harmony_k", k_nice)]],
                reg_sample_id = spe_SpD8$sample_id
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
        # Drop low nspots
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
        summed_k$pmi <- as.numeric(summed_k$pmi)
        
        # Convert BayesSpace to factor
        summed_k$BayesSpace <- as.factor(summed_k$BayesSpace)
        
        # convert round to factor for batch effect test
        summed_k$round <- as.factor(summed_k$round)
        
        # Add group column
        summed_k$Visium_Reagent <- ifelse(summed_k$sample_id %in% problematic_samples, "lot_2", "lot_1")
        summed_k$Visium_Reagent <- as.factor(summed_k$Visium_Reagent)

        # Save the object
        saveRDS(
            summed_k,
            file = here(data_dir, paste0(type, "_summed_k", k_nice, ".rds"))
        )

        message("Saved pseudobulk data for type=", type, " and k=", k_nice)
        message("------------------------------------------------------------")
    }
}


message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
