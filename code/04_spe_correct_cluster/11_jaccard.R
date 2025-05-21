## Compute the jaccard matrices for comparing clusters like at
## https://github.com/LieberInstitute/spatialDLPFC/blob/14a1f253a92e43c01fec3cc3077a9b2cf9ce9fc0/code/analysis/08_spatial_registration/03_jaccard.R#L95-L109

library("here")
library("spatialLIBD")
library("dplyr")
library("bluster")
library("ComplexHeatmap")
library("viridisLite")
library("forcats")
library("sessioninfo")

#### Plot Setup ####
plot_dir <- here("plots", "04_spe_correct_cluster", "11_jaccard_plots")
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

#######################################################################
### previous script- not ordered
humanpilot_df_old <- humanpilot_df_old |>
  filter(k %in% c("k09", "k12", "k16")) |>
  select(Annotation = k, layer_long = cluster, layer_label_simple)

humanpilot_df_test <- humanpilot_df_test |>
  filter(k %in% c("k09", "k12", "k16")) |>
  select(Annotation = k, layer_long = cluster, layer_label_simple)
#######################################################################

#######################################################################
# Define the custom order for layer_label_simple for ordered k12 k16 plot
layer_order <- c("L1", "L2", "L2/1", "L3", "L4", "L5", "L5/4", "L6", "WM")

# Process the data
humanpilot_df_test <- humanpilot_df_test |>
  filter(k %in% c("k09", "k12", "k16")) |>
  select(Annotation = k, layer_long = cluster, layer_label_simple) |>
  mutate(layer_label_simple = factor(layer_label_simple, levels = layer_order)) |>
  arrange(layer_label_simple) |>
  mutate(layer_combo = paste(layer_long, layer_label_simple, sep = "~"))
###########################################################################

## Compute the jaccard matrices, just like at
## https://github.com/LieberInstitute/DLPFC_snRNAseq/blob/4b94e5bf1986df546bdb8624769e2ab746c23e70/code/05_explore_sce/06_explore_azimuth_annotations.R#L109
jacc.mat <-
    with(
        colData(spe_test),
        linkClustersMatrix(BayesSpace_PCA_Harmony_k12,BayesSpace_PCA_Harmony_k16)
    )

## Mark 0s as NAs
jacc.mat[jacc.mat == 0] <- NA


# Sp09_order <- humanpilot_df_test |>
#     filter(Annotation == "k09") |>
#     select(layer_label_simple) |>
#     (`[[`)("layer_label_simple") |>
#     as.character()

Sp12_order <- humanpilot_df_test |>
    filter(Annotation == "k12") |>
    select(layer_combo) |>
    (`[[`)("layer_combo") |>
    as.character()

Sp16_order <- humanpilot_df_test |>
    filter(Annotation == "k16") |>
    select(layer_combo) |>
    (`[[`)("layer_combo") |>
    as.character()

rownames(jacc.mat) <- sort(Sp12_order) #Sp12_order#
colnames(jacc.mat) <- sort(Sp16_order)#Sp16_order#


# domain_colors_k09 <-
#     setNames(
#         Polychrome::palette36.colors(9),
#         rownames(jacc.mat)
#     )
# row_ha <- rowAnnotation(
#     df = data.frame(Sp09 = Sp09_order),
#     col = list(Sp09 = domain_colors_k09[Sp09_order]),
#     show_legend = c(FALSE)
# )


# Extract the domain names (like Sp12D01) from the layer_combo
domain_names_k12 <- humanpilot_df_test |>
  filter(Annotation == "k12") |>
  pull(layer_long) |>      # pull the 'layer_long' which has Sp12D01 etc.
  unique() |>
  sort()                   # sort to enforce desired order like Sp12D01..Sp12D12

# Assign colors based on sorted domain names
domain_colors_k12 <- setNames(
  Polychrome::palette36.colors(length(domain_names_k12)),
  domain_names_k12
)

# Now create layer_combo strings in sorted order
layer_combos_k12 <- humanpilot_df_test |>
  filter(Annotation == "k12") |>
  mutate(layer_combo = paste(layer_long, layer_label_simple, sep = "~")) |>
  select(layer_long, layer_combo) |>
  distinct()

# Match layer_combo with domain color via layer_long
domain_colors_k12_combo <- setNames(
  domain_colors_k12[layer_combos_k12$layer_long],
  layer_combos_k12$layer_combo
)

row_ha <- rowAnnotation(
  Sp12 = Sp12_order,
  col = list(Sp12 = domain_colors_k12_combo),
  show_legend = FALSE
)

###k16
domain_names_k16 <- humanpilot_df_test |>
  filter(Annotation == "k16") |>
  pull(layer_long) |>      # pull the 'layer_long' which has Sp12D01 etc.
  unique() |>
  sort()                   # sort to enforce desired order like Sp12D01..Sp12D12

# Assign colors based on sorted domain names
domain_colors_k16 <- setNames(
  Polychrome::palette36.colors(length(domain_names_k16)),
  domain_names_k16
)

# Now create layer_combo strings in sorted order
layer_combos_k16 <- humanpilot_df_test |>
  filter(Annotation == "k16") |>
  mutate(layer_combo = paste(layer_long, layer_label_simple, sep = "~")) |>
  select(layer_long, layer_combo) |>
  distinct()

domain_colors_k16_combo <- setNames(
  domain_colors_k16[layer_combos_k16$layer_long],
  layer_combos_k16$layer_combo
)

col_ha <-
    HeatmapAnnotation(
        Sp16 = Sp16_order,
        col = list(Sp16 = domain_colors_k16_combo),
        annotation_name_side = "left",
        show_legend = c(FALSE)
    )

pdf(here(plot_dir, "Sp12_vs_Sp16_test_probeset.pdf"), #Sp09_vs_Sp16_test_probeset.pdf
    height = 8,
    width = 12
)
Heatmap(
    jacc.mat[Sp12_order, ][, Sp16_order],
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

# Define order and labels using humanpilot_df_old_probeset and humanpilot_df_test_probeset
# Define correct orders based on layer_long
old_order_map <- humanpilot_df_old |>
  filter(Annotation == "k09") |>
  arrange(layer_long) |>
  pull(layer_label_simple)

test_order_map <- humanpilot_df_test |>
  filter(Annotation == "k09") |>
  arrange(layer_long) |>
  mutate(layer_label_simple = ifelse(layer_label_simple == "L2/1", "L1/2", layer_label_simple)) |>
  pull(layer_label_simple)

# Define correct biological order explicitly
desired_order <- c("L1", "L1/2", "L2", "L3", "L4", "L5", "L6", "WM")

# Get the correct ordering for the labels (no impact on actual data yet)
sorted_old_order_map <- old_order_map[order(match(old_order_map, desired_order))]
sorted_test_order_map <- test_order_map[order(match(test_order_map, desired_order))]

# Now, keep the original order for the data matrix and sort only for plotting
# Create a sorted version of the data matrix for visualization
sorted_jacc_mat_k09 <- jacc.mat_k09[match(sorted_old_order_map, old_order_map),
                                    match(sorted_test_order_map, test_order_map)]

# Now we have the sorted matrix, but the data is still intact
# The row and column names can be set as follows
rownames(sorted_jacc_mat_k09) <- sorted_old_order_map
colnames(sorted_jacc_mat_k09) <- sorted_test_order_map

# Create color annotations for the sorted labels
domain_colors_k09_old <- setNames(
  Polychrome::palette36.colors(length(sorted_old_order_map)),
  sorted_old_order_map)

domain_colors_k09_test <- setNames(
  Polychrome::palette36.colors(length(sorted_test_order_map)),
  sorted_test_order_map
)

# Create row and column annotations for heatmap
row_ha <- rowAnnotation(
  df = data.frame(Old_k09 = sorted_old_order_map),
  col = list(Old_k09 = domain_colors_k09_old[sorted_old_order_map]),
  show_legend = FALSE
)

col_ha <- HeatmapAnnotation(
  df = data.frame(New_k09 = sorted_test_order_map),
  col = list(New_k09 = domain_colors_k09_test[sorted_test_order_map]),
  annotation_name_side = "left",
  show_legend = FALSE
)

# Create and save the heatmap plot
pdf(here(plot_dir, "Sp09_old_vs_Sp09_test_probeset.pdf"),
    height = 8,
    width = 12
)
Heatmap(
  sorted_jacc_mat_k09,
  name = "Correspondence",
  right_annotation = row_ha,
  bottom_annotation = col_ha,
  col = viridisLite::plasma(101),
  na_col = "black",
  cluster_rows = FALSE,
  cluster_columns = FALSE
)
dev.off()
