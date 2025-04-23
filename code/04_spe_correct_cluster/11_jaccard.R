## Compute the jaccard matrices for comparing clusters like at
## https://github.com/LieberInstitute/spatialDLPFC/blob/14a1f253a92e43c01fec3cc3077a9b2cf9ce9fc0/code/analysis/08_spatial_registration/03_jaccard.R#L95-L109

library("here")
library("spatialLIBD")
library("dplyr")
library("bluster")
library("ComplexHeatmap")
library("viridisLite")
library("sessioninfo")

#### Plot Setup ####
plot_dir <- here("plots", "11_jaccard_plots")
if (!dir.exists(plot_dir)) {
    dir.create(plot_dir)
}

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe_test <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "test_probeset", "spe_ASD"))
spe_old <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))

## Explore spatialDLPFC data
spatial_dlpfc_dir <- here("/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC")
bayes_layers <-
    get(load(
        here(
            spatial_dlpfc_dir,
            "processed-data",
            "rdata",
            "spe",
            "08_spatial_registration",
            "bayesSpace_layer_annotations.Rdata"
        )
    )) |>
    select(Annotation = bayesSpace, layer_long = cluster, layer_combo) |>
    filter(Annotation %in% c("k09", "k16", "k28"))

## Read the layers test_probeset k=9'
bayes_layers_test_probeset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "test_probeset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))

## Read the layers old data k=9'
bayes_layers_old_probeset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))

# Function to extract annotation data with k labels
extract_annotations <- function(bayes_layers_probeset) {
    # Initialize empty lists to store data frames
    humanpilot_df_list <- list()
    spatialDLPFC_df_list <- list()
    # Loop over the names
    for (name in names(bayes_layers_probeset)) {
        k <- sub("BayesSpace_PCA_Harmony_", "", name)

        # Extract HumanPilot annotation
        humanpilot <- bayes_layers_probeset[[name]]$layer_anno_1$HumanPilot
        humanpilot$k <- k

        # Extract spatialDLPFC annotation
        spatialDLPFC <- bayes_layers_probeset[[name]]$layer_anno_1$spatialDLPFC
        spatialDLPFC$k <- k

        # Store in list
        humanpilot_df_list[[k]] <- humanpilot
        spatialDLPFC_df_list[[k]] <- spatialDLPFC
    }

    # Combine all into single data frames
    list(
        humanpilot_df = do.call(rbind, humanpilot_df_list),
        spatialDLPFC_df = do.call(rbind, spatialDLPFC_df_list)
    )

}

# Apply function to both probesets
old_annotations <- extract_annotations(bayes_layers_old_probeset)
test_annotations <- extract_annotations(bayes_layers_test_probeset)

# Extract final data frames
humanpilot_df_old <- old_annotations$humanpilot_df
spatialDLPFC_df_old <- old_annotations$spatialDLPFC_df
humanpilot_df_test <- test_annotations$humanpilot_df
spatialDLPFC_df_test <- test_annotations$spatialDLPFC_df

# removing rownames
rownames(humanpilot_df_old) <- NULL
rownames(spatialDLPFC_df_old) <- NULL
rownames(humanpilot_df_test) <- NULL
rownames(spatialDLPFC_df_test) <- NULL

humanpilot_df_old <- humanpilot_df_old |>
  filter(k %in% c("k09", "k12", "k16")) |>
  select(Annotation = k, layer_long = cluster, layer_label_simple)

humanpilot_df_test <- humanpilot_df_test |>
  filter(k %in% c("k09", "k12", "k16")) |>
  select(Annotation = k, layer_long = cluster, layer_label_simple)

## Compute the jaccard matrices, just like at
## https://github.com/LieberInstitute/DLPFC_snRNAseq/blob/4b94e5bf1986df546bdb8624769e2ab746c23e70/code/05_explore_sce/06_explore_azimuth_annotations.R#L109
jacc.mat <-
    with(
        colData(spe),
        linkClustersMatrix(BayesSpace_PCA_Harmony_k09,BayesSpace_PCA_Harmony_k16)
    )

## Mark 0s as NAs
jacc.mat[jacc.mat == 0] <- NA


Sp09_order <- humanpilot_df_test |>
    filter(Annotation == "k09") |>
    select(layer_label_simple) |>
    (`[[`)("layer_label_simple") |>
    as.character()

Sp16_order <- humanpilot_df_test |>
    filter(Annotation == "k16") |>
    select(layer_label_simple) |>
    (`[[`)("layer_label_simple") |>
    as.character()

rownames(jacc.mat) <- sort(Sp09_order)
colnames(jacc.mat) <- sort(Sp16_order)


domain_colors_k09 <-
    setNames(
        Polychrome::palette36.colors(9),
        rownames(jacc.mat)
    )
row_ha <- rowAnnotation(
    df = data.frame(Sp09 = Sp09_order),
    col = list(Sp09 = domain_colors_k09[Sp09_order]),
    show_legend = c(FALSE)
)
domain_colors_k16 <-
    setNames(
        Polychrome::palette36.colors(16),
        colnames(jacc.mat)
    )
col_ha <-
    HeatmapAnnotation(
        df = data.frame(Sp16 = Sp16_order),
        col = list(Sp16 = domain_colors_k16[Sp16_order]),
        annotation_name_side = "left",
        show_legend = c(FALSE)
    )

pdf(here(plot_dir, "Sp09_vs_Sp16_test_probeset.pdf"),
    height = 8,
    width = 12
)
Heatmap(
    jacc.mat[Sp09_order, ][, Sp16_order],
    name = "Correspondence",
    right_annotation = row_ha,
    bottom_annotation = col_ha,
    col = viridisLite::plasma(101),
    na_col = "black",
    cluster_rows = FALSE,
    cluster_columns = FALSE
)
dev.off()

#################################################################
## jaccardnplot between cluster domains in old and new spe
# Extract cluster assignments along with keys
df_old <- data.frame(
  key = colData(spe_old)$key,
  cluster_old = colData(spe_old)$BayesSpace_PCA_Harmony_k09
)

df_test <- data.frame(
  key = colData(spe_test)$key,
  cluster_test = colData(spe_test)$BayesSpace_PCA_Harmony_k09
)

# Merge by key (only keep spots that exist in both)
merged <- inner_join(df_old, df_test, by = "key")

# Now generate Jaccard matrix
jacc.mat_k09 <- linkClustersMatrix(
  merged$cluster_old,
  merged$cluster_test
)

# Optional: replace 0s with NA for better heatmap visuals
jacc.mat_k09[jacc.mat_k09 == 0] <- NA

# Define order and labels using `humanpilot_df_old_probeset` and `humanpilot_df_test_probeset`

Sp09_old_order <- humanpilot_df_old |>
  filter(Annotation == "k09") |>
  pull(layer_label_simple) |>
  as.character()

Sp09_test_order <- humanpilot_df_test|>
  filter(Annotation == "k09") |>
  pull(layer_label_simple) |>
  as.character()

# Set row and column names for jacc.mat_k09
rownames(jacc.mat_k09) <- sort(Sp09_old_order)
colnames(jacc.mat_k09) <- sort(Sp09_test_order)

# Color annotation for heatmap
## in k=09, there are 9 SpDs, but none associated WM partition, using the above code her gives error.
domain_colors_k09_old <- setNames(
  Polychrome::palette36.colors(nrow(jacc.mat_k09)),
  rownames(jacc.mat_k09))

domain_colors_k09_test <- setNames(
  Polychrome::palette36.colors(ncol(jacc.mat_k09)),
  colnames(jacc.mat_k09)
)

row_ha <- rowAnnotation(
  df = data.frame(Old_k09 = Sp09_old_order),
  col = list(Old_k09 = domain_colors_k09_old[Sp09_old_order]),
  show_legend = FALSE
)

col_ha <- HeatmapAnnotation(
  df = data.frame(New_k09 = Sp09_test_order),
  col = list(New_k09 = domain_colors_k09_test[Sp09_test_order]),
  annotation_name_side = "left",
  show_legend = FALSE
)

# Save heatmap plot
pdf(here(plot_dir, "Sp09_old_vs_Sp09_test_probeset.pdf"),
    height = 8,
    width = 12
)
Heatmap(
  jacc.mat_k09[Sp09_old_order, Sp09_test_order],
  name = "Correspondence",
  right_annotation = row_ha,
  bottom_annotation = col_ha,
  col = viridisLite::plasma(101),
  na_col = "black",
  cluster_rows = FALSE,
  cluster_columns = FALSE
)
dev.off()

