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
    "08_spatial_registration_offset")
# if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots",
    "04_spe_correct_cluster",
    "08_spatial_registration_offset")
# if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### get reference layer enrichment statistics ####
layer_modeling_results <- map(c(HumanPilot = "modeling_results", spatialDLPFC = "spatial_DLPFC"), function(type) {
    if (type == "spatial_DLPFC") {
        # Define the path to the k11 modeling results file
        file_path <- file.path(dir_input, "07_layer_differential_expression", "modeling_results_BayesSpace_k09.Rdata")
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
dlpfc_anno <- read.csv("/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe/08_spatial_registration/bayesSpace_layer_annotations.csv") |>
    dplyr::filter(bayesSpace == "k09") |>
    mutate(layer_combo2 = gsub(" ", "~", layer_combo2))
# dlpfc_anno <- read.csv(here(data_dir, "k_10_11_12_bayesSpace_layer_annotations.csv")) |>
#     dplyr::filter(bayesSpace == "k11") |>
#     mutate(layer_combo2 = gsub(" ", "~", layer_combo2))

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
    "spe_ASD_offset"
))

cluster_var <- "BayesSpace_PCA_Harmony_k09"

levels_var <- levels(colData(spe)[[cluster_var]])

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
modeling_results_asd <- registration_wrapper(
    sce = spe,
    var_registration = cluster_var_new,
    var_sample_id = "sample_id",
    covars = c("age", "diagnosis"),
    ## cannot apply covars to sex and race it has only 1 level run into contrast matrix error
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    # suffix = k_nice,
    min_ncells = 10
)

saveRDS( modeling_results_asd, file = here(
        "processed-data",
        "04_spe_correct_cluster",
        "07_model_pseudobulk_offset",
        "BayesSpace_PCA_Harmony",
        "modeling_results_layer_k09.rds")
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


message(Sys.time(), " - enrichment")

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
cor_layer_ordered <- lapply(cor_layer, function(mat) {
  row_order <- intersect(desired_order, rownames(mat))
  mat[row_order, , drop = FALSE]
})

cor_layer_ordered <- lapply(names(cor_layer_ordered), function(dataset) {
  mat <- cor_layer_ordered[[dataset]]

  if (dataset == "HumanPilot") {
    # Columns: reverse Layer1 -> Layer6, WM last
    col_order <- c(paste0("Layer", 1:6), "WM")
    col_order <- intersect(col_order, colnames(mat))  # ensure names match
    mat <- mat[, col_order, drop = FALSE]
  } else if (dataset == "spatialDLPFC") {
    # Columns are already correct, keep as is
    mat <- mat
  }

  mat
})

names(cor_layer_ordered) <- names(cor_layer)


## Strict annotation
anno_1 <- map(
    cor_layer_ordered,
    ~ annotate_registered_clusters(
        cor_stats_layer = .x,
        confidence_threshold = 0.25,
        cutoff_merge_ratio = 0.1
    )
)

cor_anno <- list(
    cor_layer_ordered = cor_layer_ordered,
    layer_anno_1 = anno_1
)

## save data
save(cor_anno,
    file = here(
        data_dir,
        "k09_spatial_registration_asd_v_HP_DLPFC_cor_anno.Rdata"
    ))

# $layer_anno_1
# $layer_anno_1$HumanPilot
#    cluster layer_confidence   layer_label layer_label_simple
# 1  Sp11D04             good        Layer1                 L1
# 2  Sp11D08             good        Layer1                 L1
# 3  Sp11D09             good        Layer2                 L2
# 4  Sp11D11             good        Layer3                 L3
# 5  Sp11D02             good        Layer4                 L4
# 6  Sp11D07             good Layer5/Layer4               L5/4
# 7  Sp11D06             good        Layer5                 L5
# 8  Sp11D10             good        Layer6                 L6
# 9  Sp11D03             good            WM                 WM
# 10 Sp11D05             good            WM                 WM
#
# $layer_anno_1$spatialDLPFC
#    cluster layer_confidence           layer_label
# 1  Sp11D04             good            L1~Sp11D01
# 2  Sp11D08             good L1~Sp11D02/L1~Sp11D09
# 3  Sp11D09             good            L2~Sp11D03
# 4  Sp11D11             good L3~Sp11D05/L2~Sp11D03
# 5  Sp11D02             good L4~Sp11D08/L3~Sp11D05
# 6  Sp11D07             good            L5~Sp11D04
# 7  Sp11D06             good            L5~Sp11D04
# 8  Sp11D10             good            L6~Sp11D07
# 9  Sp11D03             good            WM~Sp11D06
# 10 Sp11D05             good WM~Sp11D10/WM~Sp11D06

cor_anno$cor_layer_ordered$spatialDLPFC

cor_anno$layer_anno_1$spatialDLPFC

str(cor_anno)

anno_summary <- map2_dfr(
    cor_anno$layer_anno_1,
    names(cor_anno$layer_anno_1),
    ~ .x |>
        select(cluster, layer_label) |>
        mutate(dataset = .y)
) |>
    pivot_wider(names_from = "dataset", values_from = "layer_label") |>
    arrange(cluster)

anno_summary
# # A tibble: 10 × 3
#    cluster HumanPilot    spatialDLPFC
#    <chr>   <chr>         <chr>
#  1 Sp11D02 Layer4        L4~Sp11D08/L3~Sp11D05
#  2 Sp11D03 WM            WM~Sp11D06
#  3 Sp11D04 Layer1        L1~Sp11D01
#  4 Sp11D05 WM            WM~Sp11D10/WM~Sp11D06
#  5 Sp11D06 Layer5        L5~Sp11D04
#  6 Sp11D07 Layer5/Layer4 L5~Sp11D04
#  7 Sp11D08 Layer1        L1~Sp11D02/L1~Sp11D09
#  8 Sp11D09 Layer2        L2~Sp11D03
#  9 Sp11D10 Layer6        L6~Sp11D07
# 10 Sp11D11 Layer3        L3~Sp11D05/L2~Sp11D03




# Only one element (k = 11)
ca <- cor_anno       # get correlation + annotation
name <- names(cor_anno)  # for messages

k <- 9
k_nice <- sprintf("%02d", k)
message(Sys.time(), " - ", k_nice)

# Create color palette
asd_colors <- c(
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
asd_colors <- asd_colors[names(domain_to_layer)]
names(asd_colors) <- unname(domain_to_layer)

dataset_labels <- c(
    "HumanPilot" = "Maynard, Collado-Torres (2021)",
    "spatialDLPFC"  = "Huuki-Myers (2024)"
)

pwalk(
    list(
        cor_matrix = ca$cor_layer_ordered,
        dataset = names(ca$cor_layer_ordered),
        anno = ca$layer_anno_1
    ),
    function(cor_matrix, dataset, anno) {
        anno$cluster <- factor(anno$cluster, levels = rownames(cor_matrix))
        asd_colors_sub <- asd_colors[rownames(cor_matrix)]
        ref_color <- if (dataset == "HumanPilot") spatialLIBD::libd_layer_colors else NULL

        dataset_title <- dataset_labels[[dataset]]

        # Precompute annotation matrix
        anno_matrix <- spatialLIBD:::create_annotation_matrix(anno, cor_matrix)

        pdf(
            here(plot_dir,
                 sprintf("k09_spatial_registration_heatmap_asd_%s_v_%s.pdf",
                         k_nice, dataset)),
            height = 6, width = 6
        )

        print(
            layer_stat_cor_plot(
                cor_stats_layer = cor_matrix,
                query_colors = asd_colors_sub,
                reference_colors = ref_color,
                cluster_columns = FALSE,
                cluster_rows = FALSE,
                row_title = "BayesSpace Clusters",
                row_title_side = "right",
                column_title = dataset_title,
                column_title_side = "bottom",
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
                    grid::grid.text(anno_matrix[i, j], x, y,
                                     gp = grid::gpar(fontsize = 20))
                }
            )
        )

        dev.off()
    }
)

print("Done plotting k=09 spatial registration")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
