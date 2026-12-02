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
    "05_BayesSpace_offset",
    "offset_clusters_BayesSpace-PCA_Harmony",
    "PCA_Harmony_k09",
    "update_colors"
)
spe_postQC <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))

## Sp11Ds
k <- 9
k_nice <- sprintf("%02d", k)

message("k:", k_nice)

## define color palette
all_domains <- paste0("Sp09D", sprintf("%02d", 1:9))

cols_all <- Polychrome::palette36.colors(length(all_domains))
names(cols_all) <- all_domains
cols_all
#   Sp09D01   Sp09D02   Sp09D03   Sp09D04   Sp09D05   Sp09D06   Sp09D07   Sp09D08 
# "#5A5156" "#E4E1E3" "#F6222E" "#FE00FA" "#16FF32" "#3283FE" "#FEAF16" "#B00068" 
#   Sp09D09 
# "#1CFFCE"


# layer_order <- c(
#     "Sp09D09", "Sp09D04", "Sp09D03",
#     "Sp09D08", "Sp09D07", "Sp09D05",
#     "Sp09D02", "Sp09D01", "Sp09D06"
# )


## this option passes colorblind friendly test
############################################################
## OPTION 2
############################################################

cols_opt2 <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # white
    Sp09D03 = "#5A5156",  # grey
    Sp09D04 = "#3283FE",  # blue
    Sp09D05 = "#FEAF16",  # orange
    Sp09D06 = "#1CFFCE",  # cyan/teal
    Sp09D07 = "#FE00FA",  # pick
    Sp09D08 = "#16FF32",  # green
    Sp09D09 = "#B00068"   # maroon
)



sample_ids <- unique(spe_postQC$sample_id)

p_list = vis_grid_clus(
    spe = spe_postQC,
    clustervar = "BayesSpace_PCA_Harmony_k09",
    pdf_file = here(plot_dir,"BayesSpace_PCA_Harmony_k09-ALL-spatial.pdf"),
    sort_clust = FALSE,
    colors = cols_opt2,
    #spatial = FALSE,
    point_size = 2
)
p_list = vis_grid_clus(
    spe = spe_postQC,
    clustervar = "BayesSpace_PCA_Harmony_k09",
    pdf_file = here(plot_dir,"BayesSpace_PCA_Harmony_k09-ALL.pdf"),
    sort_clust = FALSE,
    colors = cols_opt2,
    spatial = FALSE,
    point_size = 2
)
walk(sample_ids, function(samp){
    spot_plot <- vis_clus(
        spe = spe_postQC,
        sampleid = samp,
        clustervar = "BayesSpace_PCA_Harmony_k09",
        colors = cols_opt2,
        point_size = 2
    )
    ggsave(spot_plot, filename = here(plot_dir, paste0("BayesSpace_PCA_Harmony_k09-", samp, ".pdf")))
})


walk(sample_ids, function(samp){
    spot_plot <- vis_clus(
        spe = spe_postQC,
        sampleid = samp,
        clustervar = "BayesSpace_PCA_Harmony_k09",
        colors = cols_opt2,
        spatial = FALSE,
        point_size = 2
    )
    ggsave(spot_plot, filename = here(plot_dir, "BayesSpace_cluster_only", paste0("BayesSpace_PCA_Harmony_k09-", samp, ".pdf")))
})

