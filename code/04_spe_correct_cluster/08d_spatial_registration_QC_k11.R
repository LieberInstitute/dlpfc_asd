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





## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
