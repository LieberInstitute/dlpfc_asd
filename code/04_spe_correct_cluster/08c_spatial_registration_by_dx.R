## Required libraries
library("here")
library("sessioninfo")
library("SpatialExperiment")
library("spatialLIBD")
library("HDF5Array")


data_dir <- here("processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "07_model_pseudobulk",
    "BayesSpace_PCA_Harmony")
plot_dir <- here("plots", "04_spe_correct_cluster", "final_dataset", "08_spatial_registration_DLPFC")

k=11
k_nice <- sprintf("%02d", k)

message("k:", k_nice)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "final_dataset", "spe_ASD"))
library(tidyverse)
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
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot

# Create a combined label for display
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))

# Create lookup table: cluster → layer_combo
lookup <- hp_k11 |> select(cluster, layer_combo)
#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])
colData(spe)$SpD_11 <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe)$SpD_11))

cluster_var <- "BayesSpace_PCA_Harmony_k11"

spe_case <- spe[, spe$diagnosis == "Autism"]
spe_ctrl <- spe[, spe$diagnosis == "Control"]

case_modeling_results <- registration_wrapper(
    sce = spe_case,
    var_registration = cluster_var, #"SpD_11", # k = 11
    var_sample_id = "sample_id",
    covars = c("age"),
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    min_ncells = 10
)

ctrl_modeling_results <- registration_wrapper(
    sce = spe_ctrl,
    var_registration = cluster_var,#"SpD_11",
    var_sample_id = "sample_id",
    covars = c("age"),
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    min_ncells = 10
)

# message(Sys.time(), " - Saving Data")
# saveRDS(modeling_results, file = here(data_dir, sprintf("modeling_results-%s.rds", cluster_var)))
library("Polychrome")
n_spd <- length(unique(colData(spe)$SpD_11))
spd_cols <- Polychrome::palette36.colors(n_spd)

# Ensure colors are matched to sorted levels
levels_var <- levels(colData(spe)$BayesSpace_PCA_Harmony_k11)
#levels_var <- levels(colData(spe)$SpD_11)

# levels contain numeric parts, sort by that
levels_var_sorted <- levels_var[order(as.numeric(gsub("\\D", "", levels_var)))]
#levels_var_sorted <- levels_var[order(as.numeric(substr(levels_var, nchar(levels_var)-1, nchar(levels_var))))]
#levels_var_sorted <- gsub("~", ".", levels_var_sorted)

names(spd_cols) <- levels_var_sorted

# # Replace ~ with .
# names(spd_cols) <- gsub("~", ".", names(spd_cols))

t_case <- case_modeling_results$enrichment[, grep("^t_stat_", colnames(case_modeling_results$enrichment))]
colnames(t_case) <- gsub("^t_stat_", "", colnames(t_case))

t_ctrl <- ctrl_modeling_results$enrichment[, grep("^t_stat_", colnames(ctrl_modeling_results$enrichment))]
colnames(t_ctrl) <- gsub("^t_stat_", "", colnames(t_ctrl))

case_vs_ctrl_cor <- layer_stat_cor(
    stats = t_case,
    modeling_results = ctrl_modeling_results,#list("enrichment" = t_ctrl),#
    model_type = "enrichment",
    top_n = 100
)
# Reorder rows to match sorted levels
case_vs_ctrl_cor <- case_vs_ctrl_cor[levels_var_sorted, ]

# reorder columns
case_vs_ctrl_cor <- case_vs_ctrl_cor[, levels_var_sorted]
anno <- annotate_registered_clusters(
  cor_stats_layer = case_vs_ctrl_cor,
  confidence_threshold = 0.25,
  cutoff_merge_ratio = 0.05
)

#"spatial_registration_ASD_vs_NTC_k11_HPversion.pdf"
pdf(here(plot_dir, "spatial_registration_ASD_vs_NTC_k11.pdf"), height = 5, width = 5)
print(
  spatialLIBD::layer_stat_cor_plot(
    cor_stats_layer = case_vs_ctrl_cor,
    query_colors = spd_cols,   #  HumanPilot/BayesSpace colors
    reference_colors = spd_cols,#NULL,   # palette for controls 
    annotation = anno,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    row_title = "ASD",
    column_title = "NTC"
  )
)
dev.off()


