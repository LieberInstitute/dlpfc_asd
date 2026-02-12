#### script to re-visaulise the Sp11D spotplots after dropping Sp11D01

## Required libraries
library("here")
library("sessioninfo")
library("SpatialExperiment")
library("spatialLIBD")
library("BayesSpace")
library("tidyverse")
library("HDF5Array")
library("Polychrome")
library("HDF5Array")

plot_dir <- here(
    "plots",
    "04_spe_correct_cluster",
    "final_dataset",
    "05_BayesSpace",
    "clusters_BayesSpace-PCA_Harmony",
    "PCA_Harmony_k11"
)
spe_postQC <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))

## Sp11Ds
k <- 11
k_nice <- sprintf("%02d", k)

message("k:", k_nice)

## define color palette
all_domains <- paste0("Sp11D", sprintf("%02d", 1:11))

cols_all <- Polychrome::palette36.colors(length(all_domains))
names(cols_all) <- all_domains

bad_domain <- "Sp11D01"

spe_filtered <- spe_postQC[, spe_postQC$BayesSpace_PCA_Harmony_k11 != bad_domain]

spe_filtered$BayesSpace_PCA_Harmony_k11 <- factor(
    spe_filtered$BayesSpace_PCA_Harmony_k11,
    levels = all_domains
)
sample_ids <- unique(spe_filtered$sample_id)
#subset color palette
cols_filtered <- cols_all[names(cols_all) != bad_domain]
p_list = vis_grid_clus(
    spe = spe_filtered,
    clustervar = "BayesSpace_PCA_Harmony_k11",
    pdf_file = here(plot_dir,"QC_BayesSpace_PCA_Harmony_k11-ALL_with_tissue_layer.pdf"),
    sort_clust = FALSE,
    colors = cols_filtered,
    #spatial = FALSE,
    point_size = 2
)

walk(sample_ids, function(samp){
    spot_plot <- vis_clus(
        spe = spe_filtered,
        sampleid = samp,
        clustervar = "BayesSpace_PCA_Harmony_k11",
        colors = cols_filtered,
        point_size = 2
    )
    ggsave(spot_plot, filename = here(plot_dir, paste0("QC_BayesSpace_PCA_Harmony_k11-", samp, ".pdf")))
})
