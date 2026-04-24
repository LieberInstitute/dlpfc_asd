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
    "final_dataset",
    "07_model_pseudobulk",
    "BayesSpace_PCA_Harmony")
plot_dir <- here(
    "plots",
    "04_spe_correct_cluster",
    "final_dataset",
    "08_spatial_registration_DLPFC"
)

k=11
k_nice <- sprintf("%02d", k)
message("k:", k_nice)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))

cluster_var <- "BayesSpace_PCA_Harmony_k11"

levels_var <- levels(colData(spe)[[cluster_var]])

# sort numerically
levels_var_sorted <- levels_var[order(as.numeric(gsub("\\D", "", levels_var)))]

library(Polychrome)
spd_cols_full <- Polychrome::palette36.colors(length(levels_var_sorted))
names(spd_cols_full) <- levels_var_sorted

drop_domain <- "Sp11D01"

spe_filtered <- spe[, spe[[cluster_var]] != drop_domain]
domain_to_layer <- c(
  "Sp11D04" = "Vasc",
  "Sp11D08" = "L1",
  "Sp11D09" = "L2",
  "Sp11D11" = "L3",
  "Sp11D02" = "L4",
  "Sp11D07" = "L5a",
  "Sp11D06" = "L5b",
  "Sp11D10" = "L6",
  "Sp11D05" = "SWM",
  "Sp11D03" = "DWM"
)

spe_filtered$layer <- domain_to_layer[as.character(spe_filtered$BayesSpace_PCA_Harmony_k11)]
cluster_var_new <- "layer"

spe_asd <- spe_filtered[, spe_filtered$diagnosis == "Autism"]
spe_ctrl <- spe_filtered[, spe_filtered$diagnosis == "Control"]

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
  "L5a",
  "L5b",
  "L6",
  "SWM",
  "DWM"
)

asd_vs_ctrl_cor <- asd_vs_ctrl_cor[desired_order, desired_order]

spd_cols <- spd_cols_full[names(domain_to_layer)]
names(spd_cols) <- domain_to_layer
tmp <- spd_cols

spd_cols["L1"] <- tmp["L2"]
spd_cols["L2"] <- tmp["L1"]

spd_cols["SWM"] <- tmp["DWM"]
spd_cols["DWM"]  <- tmp["SWM"]
# spd_cols <- spd_cols_full[names(domain_to_layer)]
# names(spd_cols) <- domain_to_layer

anno <- annotate_registered_clusters(
  cor_stats_layer = asd_vs_ctrl_cor,
  confidence_threshold = 0.25,
  cutoff_merge_ratio = 0.1
)
# Precompute annotation matrix
anno_matrix <- spatialLIBD:::create_annotation_matrix(anno, asd_vs_ctrl_cor)
pdf(here(plot_dir, "postdrop_spatial_registration_ASD_vs_NTC_k11.pdf"),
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




