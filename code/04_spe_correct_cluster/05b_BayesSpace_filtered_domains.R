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
    "PCA_Harmony_k09"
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





############################################################
## OPTION 1
## Strong alternation of warm / cool colors
############################################################

cols_opt1 <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # white
    Sp09D03 = "#3283FE",  # blue
    Sp09D04 = "#FEAF16",  # orange
    Sp09D05 = "#5A5156",  # gray
    Sp09D06 = "#1CFFCE",  # cyan
    Sp09D07 = "#16FF32",  # green
    Sp09D08 = "#FE00FA",  # pink
    Sp09D09 = "#B00068"   # maroon
)


############################################################
## OPTION 2
############################################################

cols_opt2 <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # blue
    Sp09D03 = "#5A5156",  # pink
    Sp09D04 = "#3283FE",  # white
    Sp09D05 = "#FEAF16",  # orange
    Sp09D06 = "#1CFFCE",  # gray
    Sp09D07 = "#FE00FA",  # cyan
    Sp09D08 = "#16FF32",  # green
    Sp09D09 = "#B00068"   # maroon
)

############################################################
## OPTION 3
############################################################
cols_opt3 <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # white
    Sp09D03 = "#3283FE",  # blue
    Sp09D04 = "#FEAF16",  # orange
    Sp09D05 = "#5A5156",  # pink
    Sp09D06 = "#16FF32",  # green
    Sp09D07 = "#1CFFCE",  # gray
    Sp09D08 = "#FE00FA",  # cyan
    Sp09D09 = "#B00068"   # maroon
)

############################################################
## OPTION 4
############################################################
cols_opt4 <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # white
    Sp09D03 = "#1CFFCE",  # blue
    Sp09D04 = "#5A5156",  # orange
    Sp09D05 = "#FE00FA",  # pink
    Sp09D06 = "#16FF32",  # green
    Sp09D07 = "#3283FE",  # gray
    Sp09D08 = "#FEAF16",  # cyan
    Sp09D09 = "#B00068"   # maroon
)

############################################################
## OPTION 5
############################################################

cols_opt5 <- c(
    Sp09D01 = "#B00068",  # red
    Sp09D02 = "#E4E1E3",  # blue
    Sp09D03 = "#5A5156",  # pink
    Sp09D04 = "#3283FE",  # white
    Sp09D05 = "#1CFFCE",  # orange
    Sp09D06 = "#FEAF16",  # gray
    Sp09D07 = "#FE00FA",  # cyan
    Sp09D08 = "#16FF32",  # green
    Sp09D09 = "#F6222E" # maroon
)

############################################################
## OPTION 6
############################################################

cols_opt6 <- c(
    Sp09D01 = "#3283FE",  # red
    Sp09D02 = "#16FF32",  # blue
    Sp09D03 = "#E4E1E3",  # pink
    Sp09D04 = "#1CFFCE",  # white
    Sp09D05 = "#5A5156",  # orange
    Sp09D06 = "#B00068",  # gray
    Sp09D07 = "#FEAF16",  # cyan
    Sp09D08 = "#FE00FA",  # green
    Sp09D09 = "#F6222E"  # maroon
)

############################################################
## OPTION 7
############################################################

cols_opt7 <- c(
    Sp09D01 = "#1CFFCE",  # red
    Sp09D02 = "#5A5156",  # blue
    Sp09D03 = "#3283FE",  # pink
    Sp09D04 = "#16FF32",  # white
    Sp09D05 = "#E4E1E3",  # orange
    Sp09D06 = "#F6222E",  # gray
    Sp09D07 = "#FEAF16",  # cyan
    Sp09D08 = "#FE00FA",  # green
    Sp09D09 = "#B00068" # maroon
)

############################################################
## OPTION 8
############################################################
cols_opt8 <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # white
    Sp09D03 = "#5A5156",  # blue
    Sp09D04 = "#1CFFCE",  # orange
    Sp09D05 = "#FE00FA",  # pink
    Sp09D06 = "#16FF32",  # green
    Sp09D07 = "#3283FE",  # gray
    Sp09D08 = "#FEAF16",  # cyan
    Sp09D09 = "#B00068"   # maroon
)

sample_ids <- unique(spe_postQC$sample_id)

p_list = vis_grid_clus(
    spe = spe_postQC,
    clustervar = "BayesSpace_PCA_Harmony_k09",
    pdf_file = here(plot_dir,"opt8_k09-ALL.pdf"),
    sort_clust = FALSE,
    colors = cols_opt8,
    #spatial = FALSE,
    point_size = 2
)

# walk(sample_ids, function(samp){
#     spot_plot <- vis_clus(
#         spe = spe_filtered,
#         sampleid = samp,
#         clustervar = "BayesSpace_PCA_Harmony_k11",
#         colors = cols_filtered,
#         point_size = 2
#     )
#     ggsave(spot_plot, filename = here(plot_dir, paste0("QC_BayesSpace_PCA_Harmony_k11-", samp, ".pdf")))
# })
