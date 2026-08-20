## Required libraries
library("SpatialExperiment")
library("spatialLIBD")
library("HDF5Array")
library("tidyverse")
library("here")
library("sessioninfo")

## Set up directories
data_dir <- here("processed-data",
    "04_spe_correct_cluster",
    "07_model_pseudobulk_offset",
    "BayesSpace_PCA_Harmony")

plot_dir <- here(
    "plots",
    "04_spe_correct_cluster",
    "08_spatial_registration_offset"
)

k=9
k_nice <- sprintf("%02d", k)
message("k:", k_nice)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))

cluster_var <- "BayesSpace_PCA_Harmony_k09"

levels_var <- levels(colData(spe)[[cluster_var]])

library(Polychrome)

domain_to_layer <- c(
  "Sp09D09" = "Vasc",
  "Sp09D04" = "L1",
  "Sp09D03" = "L2",
  "Sp09D08" = "L3",
  "Sp09D07" = "L4",
  "Sp09D05" = "L5",
  "Sp09D02" = "L6",
  "Sp09D01" = "SWM",
  "Sp09D06" = "DWM"
)

spe$layer <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k09)]
cluster_var_new <- "layer"

spe_asd <- spe[, spe$diagnosis == "Autism"]
spe_ctrl <- spe[, spe$diagnosis == "Control"]

asd_modeling_results <- registration_wrapper(
    sce = spe_asd,
    var_registration = cluster_var_new,
    var_sample_id = "sample_id",
    covars = c("age"),
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    min_ncells = 10
)
saveRDS(asd_modeling_results, file = here(data_dir, "modeling_results_ASD.rds"))
asd_modeling_results<- readRDS(file = here(data_dir, "modeling_results_ASD.rds"))

ctrl_modeling_results <- registration_wrapper(
    sce = spe_ctrl,
    var_registration = cluster_var_new,
    var_sample_id = "sample_id",
    covars = c("age"),
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    min_ncells = 10
)
saveRDS(ctrl_modeling_results, file = here(data_dir, "modeling_results_NTC.rds"))
ctrl_modeling_results<- readRDS(file = here(data_dir, "modeling_results_NTC.rds"))

t_asd <- asd_modeling_results$enrichment[, grep("^t_stat_", colnames(asd_modeling_results$enrichment))]
colnames(t_asd) <- gsub("^t_stat_", "", colnames(t_asd))

t_ctrl <- ctrl_modeling_results$enrichment[, grep("^t_stat_", colnames(ctrl_modeling_results$enrichment))]
colnames(t_ctrl) <- gsub("^t_stat_", "", colnames(t_ctrl))

asd_vs_ctrl_cor <- layer_stat_cor(
    stats = t_asd,
    modeling_results = ctrl_modeling_results,
    model_type = "enrichment",
    top_n = 100
)

desired_order <- c(
  "Vasc",
  "L1",
  "L2",
  "L3",
  "L4",
  "L5",
  "L6",
  "SWM",
  "DWM"
)

asd_vs_ctrl_cor <- asd_vs_ctrl_cor[desired_order, desired_order]

# spd_cols <- spd_cols_full[names(domain_to_layer)]
# names(spd_cols) <- domain_to_layer
# tmp <- spd_cols
# 
# spd_cols["L1"] <- tmp["L2"]
# spd_cols["L2"] <- tmp["L1"]
# 
# spd_cols["SWM"] <- tmp["DWM"]
# spd_cols["DWM"]  <- tmp["SWM"]
# # spd_cols <- spd_cols_full[names(domain_to_layer)]
# # names(spd_cols) <- domain_to_layer

## https://github.com/LieberInstitute/dlpfc_asd/blob/3d681371ed3bd4b876b98c2085a6ec665e55718f/code/04_spe_correct_cluster/05b_BayesSpace_filtered_domains.R#L58-L68
spd_cols <- c(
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
spd_cols <- spd_cols[names(domain_to_layer)]
names(spd_cols) <- unname(domain_to_layer)

anno <- annotate_registered_clusters(
  cor_stats_layer = asd_vs_ctrl_cor,
  confidence_threshold = 0.25,
  cutoff_merge_ratio = 0.1
)
# Precompute annotation matrix
anno_matrix <- spatialLIBD:::create_annotation_matrix(anno, asd_vs_ctrl_cor)
pdf(here(plot_dir, "spatial_registration_ASD_vs_NTC_k09.pdf"),
    height = 6, width = 6)

print(
    spatialLIBD::layer_stat_cor_plot(
        cor_stats_layer = asd_vs_ctrl_cor,
        query_colors = spd_cols,
        reference_colors = spd_cols,
       # annotation = anno,
        cluster_columns = FALSE,
        cluster_rows = FALSE,
        row_title = "ASD",
        column_title = "NTC",
        row_names_gp = grid::gpar(fontsize = 18),
        column_names_gp = grid::gpar(fontsize = 18),
        column_title_gp = grid::gpar(fontsize = 20),
        row_title_gp = grid::gpar(fontsize = 20),
        heatmap_legend_param = list(
            title = "Cor",
            at = c(-1, 0, 1),
            title_gp = grid::gpar(fontsize = 18),
            labels_gp = grid::gpar(fontsize = 16)
        ),
        # Custom cell_fun draws the X/* marks with larger font
        cell_fun = function(j, i, x, y, width, height, fill) {
            grid::grid.text(anno_matrix[i, j], x, y, gp = grid::gpar(fontsize = 20))
        }
  )
)

dev.off()



## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
