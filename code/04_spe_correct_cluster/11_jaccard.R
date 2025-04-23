## Compute the jaccard matrices for comparing clusters like at
## https://github.com/LieberInstitute/spatialDLPFC/blob/14a1f253a92e43c01fec3cc3077a9b2cf9ce9fc0/code/analysis/08_spatial_registration/03_jaccard.R#L95-L109

library("here")
library("spatialLIBD")
library("dplyr")
library("bluster")
library("ComplexHeatmap")
library("viridisLite")
library("sessioninfo")

#### Plot Setup ####
plot_dir <- here("plots", "11_jaccard_plots")
if (!dir.exists(plot_dir)) {
    dir.create(plot_dir)
}

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "test_probeset", "spe_ASD"))


## Explore spatialDLPFC data
spatial_dlpfc_dir <- here("/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC")
bayes_layers <-
    get(load(
        here(
            spatial_dlpfc_dir,
            "processed-data",
            "rdata",
            "spe",
            "08_spatial_registration",
            "bayesSpace_layer_annotations.Rdata"
        )
    )) |>
    select(Annotation = bayesSpace, layer_long = cluster, layer_combo) |>
    filter(Annotation %in% c("k09", "k16", "k28"))

## Read the layers test_probeset k=9'
bayes_layers_test_probeset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "test_probeset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))

## Read the layers old data k=9'
bayes_layers_old_probeset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))

# Function to extract annotation data with k labels
extract_annotations <- function(bayes_layers_probeset) {
    # Initialize empty lists to store data frames
    humanpilot_df_list <- list()
    spatialDLPFC_df_list <- list()
    # Loop over the names
    for (name in names(bayes_layers_probeset)) {
        k <- sub("BayesSpace_PCA_Harmony_", "", name)

        # Extract HumanPilot annotation
        humanpilot <- bayes_layers_probeset[[name]]$layer_anno_1$HumanPilot
        humanpilot$k <- k

        # Extract spatialDLPFC annotation
        spatialDLPFC <- bayes_layers_probeset[[name]]$layer_anno_1$spatialDLPFC
        spatialDLPFC$k <- k

        # Store in list
        humanpilot_df_list[[k]] <- humanpilot
        spatialDLPFC_df_list[[k]] <- spatialDLPFC
    }

    # Combine all into single data frames
    list(
        humanpilot_df = do.call(rbind, humanpilot_df_list),
        spatialDLPFC_df = do.call(rbind, spatialDLPFC_df_list)
    )

}

# Apply function to both probesets
old_annotations <- extract_annotations(bayes_layers_old_probeset)
test_annotations <- extract_annotations(bayes_layers_test_probeset)

# Extract final data frames
humanpilot_df_old <- old_annotations$humanpilot_df
spatialDLPFC_df_old <- old_annotations$spatialDLPFC_df
humanpilot_df_test <- test_annotations$humanpilot_df
spatialDLPFC_df_test <- test_annotations$spatialDLPFC_df

# removing rownames
rownames(humanpilot_df_old) <- NULL
rownames(spatialDLPFC_df_old) <- NULL
rownames(humanpilot_df_test) <- NULL
rownames(spatialDLPFC_df_test) <- NULL
