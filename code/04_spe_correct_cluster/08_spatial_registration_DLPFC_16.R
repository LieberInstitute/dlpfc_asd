## Adapted from https://github.com/LieberInstitute/LFF_spatial_asd/blob/c17ff195385ea2c2959d4354e2ed8aa582a92bdd/code/05_spe_correct_cluster/10_spatial_registration_DLPFC.R - Louise Huuki-Myers, September 2024
## Compare ERC spatial Domains to DLPFC layers

library("spatialLIBD")
library("purrr")
#library("ExperimentHub")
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
# if (!dir.exists(data_dir))
#     dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots",
    "04_spe_correct_cluster",
    "final_dataset",
    "08_spatial_registration_DLPFC")
# if (!dir.exists(plot_dir))
#     dir.create(plot_dir, recursive = TRUE)

#### get reference layer enrichment statistics ####
layer_modeling_results <- map(c(spatialDLPFC = "spatial_DLPFC"), function(type) {
    if (type == "spatial_DLPFC") {
        # Define the path to the k10 modeling results file
        file_path <- file.path(dir_input, "07_layer_differential_expression", "modeling_results_BayesSpace_k16.Rdata")
        # Check if the file exists
        if (file.exists(file_path)) {
            # Load local .Rdata file for k=16, return the data after loading
            load(file_path)
            result <- get("modeling_results")
        } else {
            # If the file does not exist
            stop("k=16 dataset not found. Please download appropriate file.")
        }
    } else {
        result <- fetch_data(type = type) # Call fetch_data() for other types
    }

    return(result)
})

# Check the result
layer_modeling_results

#### load data ####
modeling_fn <- list.files(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony"
    ),
    pattern = "modeling_results",
    full.names = TRUE
)
names(modeling_fn) <- basename(modeling_fn) |>
  sub("^modeling_results-", "", x = _) |>
  sub("\\.rds$", "", x = _)
#names(modeling_fn) <- gsub("modeling_results-|.rds", "", basename(modeling_fn))

modeling_fn

modeling_fn_k16 <- modeling_fn["BayesSpace_PCA_Harmony_k16"]

# "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe/08_spatial_registration/bayesSpace_layer_annotations.csv" (2,7,9,16,28)

## Add spatialDLPFC spatial domain annotations to modeling; use this if k not in c(9,16,28)
# dlpfc_anno <- read.csv(here(data_dir, "k_10_11_12_bayesSpace_layer_annotations.csv")) |>
#     dplyr::filter(bayesSpace == "k10") |>
#     mutate(layer_combo2 = gsub(" ", "~", layer_combo2))

dlpfc_anno <- read.csv(here(dir_input, "08_spatial_registration", "bayesSpace_layer_annotations.csv")) |>
    dplyr::filter(bayesSpace == "k16") |>
    mutate(layer_combo2 = gsub(" ", "~", layer_combo2))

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

cor_anno <- map2(modeling_fn_k16, names(modeling_fn_k16), function(fn, name) {
    message(Sys.time(), " - ", name)

    asd_modeling_results <- readRDS(fn)

    cor_layer <- map2(layer_modeling_results, names(layer_modeling_results), function(layer_mod, dataset) {
        cor_layer <- layer_stat_cor(
            stats = asd_modeling_results$enrichment,
            modeling_results = layer_mod,
            model_type = "enrichment",
            top_n = 100
        )
        # Replace / with - in column names
        colnames(cor_layer) <- gsub("/", "_", colnames(cor_layer))
        #cor_layer <- cor_layer[, gtools::mixedsort(colnames(cor_layer))]
        cor_layer <- cor_layer[, sort_layers(colnames(cor_layer))]
        return(cor_layer)

    })
    print(cor_layer)
    anno_25 <- map(
        cor_layer,
        ~ annotate_registered_clusters(
            cor_stats_layer = .x,
            confidence_threshold = 0.25,
            cutoff_merge_ratio = 0.25
        )
    )

    anno_1 <- map(
        cor_layer,
        ~ annotate_registered_clusters(
            cor_stats_layer = .x,
            confidence_threshold = 0.25,
            cutoff_merge_ratio = 0.1 ##strict
        )
    )

    return(list(
        cor_layer = cor_layer,
        layer_anno_25 = anno_25,
        layer_anno_1 = anno_1
    ))
})

## save data
# save(cor_anno,
#     file = here(
#         data_dir,
#         "16_spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
#     ))


cor_anno$BayesSpace_PCA_Harmony_k16$cor_layer$spatialDLPFC

cor_anno$BayesSpace_PCA_Harmony_k16$layer_anno_1$spatialDLPFC
#    cluster layer_confidence                                 layer_label
# 1  Sp16D01             good                                  L6~Sp16D07
# 2  Sp16D02             good                       L5~Sp16D04/L5~Sp16D16
# 3  Sp16D07             good                       L5~Sp16D16/L5~Sp16D04
# 4  Sp16D04             good                     L4~Sp16D05/L3/4~Sp16D09
# 5  Sp16D06             good          L3/4~Sp16D09/L3~Sp16D03/L4~Sp16D05
# 6  Sp16D09             good                                  L2~Sp16D08
# 7  Sp16D05             good          L3~Sp16D03/L2~Sp16D08/L3/4~Sp16D09
# 8  Sp16D08             good                                  L3~Sp16D03
# 9  Sp16D11             good                                  WM~Sp16D13
# 10 Sp16D14             good WM~Sp16D15/WM~Sp16D06/WM~Sp16D13/WM~Sp16D11
# 11 Sp16D10             good                       WM~Sp16D06/WM~Sp16D15
# 12 Sp16D13             good                       WM~Sp16D15/WM~Sp16D06
# 13 Sp16D15             good                                  L1~Sp16D02
# 14 Sp16D16             good                                  L1~Sp16D01
# 15 Sp16D03             good                                  L1~Sp16D14
# 16 Sp16D12             good                       L1~Sp16D14/L1~Sp16D02



walk2(cor_anno, names(cor_anno), function(ca, name) {
    #get numeric k
    k <- readr::parse_number(name)
    knice <- gsub("BayesSpace_PCA_Harmony_", "", name)
    message(Sys.time(), " - ", knice)

    ## create color pallet
    asd_colors <- Polychrome::palette36.colors(k)
    if (k == 2)
        asd_colors <- asd_colors[seq(2)] ## fix return 3 colors bug

    names(asd_colors) <- sort(rownames(ca$cor_layer[[1]]))

    pwalk(list(
        cor_matrix = ca$cor_layer,
        dataset = names(ca$cor_layer),
        anno = ca$layer_anno_1
    ), function(cor_matrix, dataset, anno) {
        ## spatial domain color bar
        asd_colors <- asd_colors[rownames(cor_matrix)]

        if (dataset == "HumanPilot") {
            ref_color <- spatialLIBD::libd_layer_colors
        } else
            ref_color <- NULL

        # Create heatmap
        pdf(here(
            plot_dir,
            sprintf(
                "16_spatial_registration_heatmap_asd_%s_v_%s.pdf",
                knice,
                dataset
            )
        ),
            height = 5,
            width = 5)
        print(
            layer_stat_cor_plot(
                cor_stats_layer = cor_matrix,
                query_colors = asd_colors,
                reference_colors = ref_color,
                annotation = anno,
                cluster_columns = FALSE

            )
        )
        dev.off()
    })

})

# slurmjobs::job_single('08_spatial_registration_DLPFC_16.R', create_shell = TRUE, memory = '25G', command = "Rscript 08_spatial_registration_DLPFC_16.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
