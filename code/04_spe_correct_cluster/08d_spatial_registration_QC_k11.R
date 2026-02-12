## Spatial Registration after dropping Sp11D01
## Compare ASD spatial Domains to DLPFC layers

library("spatialLIBD")
library("purrr")
library("tidyverse")
library("ComplexHeatmap")
library("here")
library("sessioninfo")

#### Set up dirs ####
## Input dir
dir_input <- file.path(
    "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe")

data_dir <- here("processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "08_spatial_registration_DLPFC")
# if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots",
    "04_spe_correct_cluster",
    "final_dataset",
    "08_spatial_registration_DLPFC")
# if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### get reference layer enrichment statistics ####
layer_modeling_results <- map(c(HumanPilot = "modeling_results", spatialDLPFC = "spatial_DLPFC"), function(type) {
    if (type == "spatial_DLPFC") {
        # Define the path to the k11 modeling results file
        file_path <- file.path(dir_input, "07_layer_differential_expression", "modeling_results_BayesSpace_k11.Rdata")
        # Check if the file exists
        if (file.exists(file_path)) {
            # Load local .Rdata file for k=11, return the data after loading
            load(file_path)
            result <- get("modeling_results")
        } else {
            # If the file does not exist
            stop("k=11 dataset not found. Please download appropriate file.")
        }
    } else {
        result <- fetch_data(type = type) # Call fetch_data() for other types
    }

    return(result)
})

# Check the result
layer_modeling_results


# "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe/08_spatial_registration/bayesSpace_layer_annotations.csv" (2,7,9,16,28)

## Add spatialDLPFC spatial domain annotations to modeling; use this if k not in c(9,16,28)
dlpfc_anno <- read.csv(here(data_dir, "k_10_11_12_bayesSpace_layer_annotations.csv")) |>
    dplyr::filter(bayesSpace == "k11") |>
    mutate(layer_combo2 = gsub(" ", "~", layer_combo2))

# dlpfc_anno <- read.csv(here(dir_input, "08_spatial_registration", "bayesSpace_layer_annotations.csv")) |>
#     dplyr::filter(bayesSpace == "k16") |>
#     mutate(layer_combo2 = gsub(" ", "~", layer_combo2))

dlpfc_anno

dlpfc_colnames <- colnames(layer_modeling_results$spatialDLPFC$enrichment)
pwalk(dlpfc_anno, function(...)
    dlpfc_colnames <<- gsub(..5, ..3, dlpfc_colnames))
colnames(layer_modeling_results$spatialDLPFC$enrichment) <- dlpfc_colnames
head(layer_modeling_results$spatialDLPFC$enrichment)

#### prep data dropping Sp11D01 ####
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

library("Polychrome") ## keep colors consistent
spd_cols_full <- Polychrome::palette36.colors(length(levels_var_sorted))
names(spd_cols_full) <- levels_var_sorted

drop_domain <- "Sp11D01"

spe_filtered <- spe[, spe[[cluster_var]] != drop_domain]

modeling_results_asd <- registration_wrapper(
    sce = spe_filtered,
    var_registration = cluster_var,
    var_sample_id = "sample_id",
    covars = c("age", "diagnosis"),
    ## cannot apply covars to sex and race it has only 1 level run into contrast matrix error
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    # suffix = k_nice,
    min_ncells = 10
)

t_stat_asd <- modeling_results_asd$enrichment[, grep("^t_stat_", colnames(modeling_results_asd$enrichment))]
colnames(t_stat_asd) <- gsub("^t_stat_", "", colnames(t_stat_asd))


sort_layers <- function(layer_names) {
  # Remove 'L' prefix and split by '-'
  nums <- strcapture(
    "L(\\d+)(?:-(\\d+))?",  # main and optional sub
    layer_names,
    proto = list(main = integer(), sub = integer())
  )

  # Replace NA in sub with 0
  nums$sub[is.na(nums$sub)] <- 0

  # Order by main first, then sub
  layer_names[order(nums$main, nums$sub)]
}

# Test:
# cols <- c("L2", "L2-3", "L3", "L3-4", "L4")
# sort_layers(cols)
# > "L2" "L2-3" "L3" "L3-4" "L4"

#### prep data dropping Sp11D01 ####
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

modeling_results_asd <- registration_wrapper(
    sce = spe_filtered,
    var_registration = cluster_var,
    var_sample_id = "sample_id",
    covars = c("age", "diagnosis"),
    ## cannot apply covars to sex and race it has only 1 level run into contrast matrix error
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    # suffix = k_nice,
    min_ncells = 10
)

t_stat_asd <- modeling_results_asd$enrichment[, grep("^t_stat_", colnames(modeling_results_asd$enrichment))]
colnames(t_stat_asd) <- gsub("^t_stat_", "", colnames(t_stat_asd))

cor_layer <- map2(layer_modeling_results, names(layer_modeling_results),
                  function(layer_mod, dataset) {

    cor_layer <- layer_stat_cor(
        stats = t_stat_asd,
        modeling_results = layer_mod,
        model_type = "enrichment",
        top_n = 100
    )

    # Replace / with _
    colnames(cor_layer) <- gsub("/", "_", colnames(cor_layer))

    # Sort layers
    cor_layer <- cor_layer[, sort_layers(colnames(cor_layer))]

    return(cor_layer)
})

print(cor_layer)

## Strict annotation
anno_1 <- map(
    cor_layer,
    ~ annotate_registered_clusters(
        cor_stats_layer = .x,
        confidence_threshold = 0.25,
        cutoff_merge_ratio = 0.1
    )
)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
