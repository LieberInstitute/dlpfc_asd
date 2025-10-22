library("spatialLIBD")
library("HDF5Array")
library("scater")
library("compositions")
library("tidyr")
library("readxl")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
#spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe))

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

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
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)

#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])

message("------------------------------------------------------------")

# Define the k values to process
k_values <- c(11)
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
# Iterate over each k value and save the pseudobulk results
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k

    message("Processing BayesSpace k=", k_nice)

    # Perform pseudobulk aggregation
    summed_k <- aggregateAcrossCells(
        spe,
        DataFrame(
            BayesSpace = spe[[paste0("SpD_", k_nice)]],#BayesSpace_PCA_Harmony_k
            reg_sample_id = spe$sample_id
        )
    )

    message("Aggregation completed for k=", k_nice)
    message("Dimensions of summed data: ", paste(dim(summed_k), collapse = " x "))

    # Rename ncells to nspots
    colData(summed_k)$nspots <- colData(summed_k)$ncells
    colData(summed_k)$ncells <- NULL  # Remove the old column

    # Exploring nspots
    min_nspots <- 10
    message("Total nspots: ", sum(summed_k$nspots))
    message("Number of groups with nspots < ", min_nspots, ": ", sum(summed_k$nspots < min_nspots))
    message("Summary of nspots:")
    print(summary(summed_k$nspots))

    ## Adapted from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/registration_pseudobulk.R#L137-L154
    ## Drop pseudo-bulked samples that had low initial contribution of raw-samples.
    ## That is, pseudo-bulked samples that are not benefiting from the pseudo-bulking process to obtain higher counts.
    if (!is.null(min_nspots)) {
        message(
            Sys.time(),
            " dropping ",
            sum(summed_k$nspots < min_nspots),
            " pseudo-bulked samples that are below 'min_nspots'."
        )
        summed_k <- summed_k[, summed_k$nspots >= min_nspots]
    }

    if (is.factor(summed_k$BayesSpace)) {
        ## Drop unused var_registration levels if we had to drop some due to min_nspots:
        ## registration_variable equivalent here: BayesSpace
        summed_k$BayesSpace <- droplevels(summed_k$BayesSpace)
    }

    # Compute mitochondrial expression ratio
    is_mito <- which(seqnames(summed_k) == "chrM")
    summed_k$expr_chrM <- colSums(counts(summed_k)[is_mito, , drop = FALSE])
    summed_k$sum_umi <- colSums(counts(summed_k))
    summed_k$expr_chrM_ratio <- summed_k$expr_chrM / summed_k$sum_umi

    # Convert relevant variables
    summed_k$diagnosis <- factor(summed_k$diagnosis, levels = c("Control", "Autism"))
    summed_k$age <- as.numeric(summed_k$age)

    # Add PMI values
    summed_k$pmi <- as.numeric(summed_k$pmi) #as.numeric(spe$pmi[match(summed_k$reg_sample_id, spe$sample_id)])

    # Convert BayesSpace to factor
    summed_k$BayesSpace <- as.factor(summed_k$BayesSpace)

    # convert round to factor for batch effect test
    summed_k$round <- as.factor(summed_k$round)

    # Add group column
    summed_k$sample_processing <- ifelse(summed_k$sample_id %in% problematic_samples, "batch_2", "batch_1")
    summed_k$sample_processing <- as.factor(summed_k$sample_processing)

    # #add to colData()
    # colData(summed_k)[[paste0("SpD_", k_nice)]] <- factor(lookup$layer_combo[
    #     match(colData(summed_k)[[paste0("SpD_", k_nice)]], lookup$cluster)
    # ])
    # Save the object
    saveRDS(summed_k, file = here(data_dir, paste0("final_dataset_summed_k", k_nice, ".rds")))

    message("Saved pseudobulk data for k=", k_nice)
    message("------------------------------------------------------------")

}


####################***pseudobulk at just domain level***#####################
## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/devel/code/05_spe_correct_cluster/25_SpD_pseudobulk.R

#### Prep for pseudobulk ####
cluster_var <- 'SpD_11'#'BayesSpace_PCA_Harmony_k12'
stopifnot(cluster_var %in% colnames(colData(spe)))

table(spe[[cluster_var]])
# Br1204 Br2239 Br2371 Br2701 Br2708 Br5311 Br5558 Br5572 Br5586 Br6197 Br6279
#   4171   3954   4731   3840   3808   4219   4060   4627   4639   4363   4633
# Br8007 Br8218 Br8469 Br8545 Br8580
#   3845   3496   4371   4494   4570
class(spe)

## convert to SingleCellExperiment to prevent bug with aggregateAcrossCells
spatialCoords(spe) <- NULL
imgData(spe) <- NULL

spe <- as(spe, "SingleCellExperiment")
# ## add syntacticly valid version of SpD
# if(cluster_var == "SpD"){
#     spe$SpD_syn <- factor(gsub("~", "_", spe$SpD), levels = gsub("~", "_", levels(spe$SpD)))
#     table(spe$SpD_syn)
#
#     cluster_var <- "SpD_syn"
# }

#### pseudobulk ####
message(Sys.time(), " make pseudobulk object on ", cluster_var)
class(spe)

spe_pseudo <- scuttle::aggregateAcrossCells(
    spe,
    ids = spe[[cluster_var]]
)

message(sprintf("pseudobulk dims: %d row, %d col", nrow(spe_pseudo), ncol(spe_pseudo)))

## Compute the logcounts
message(Sys.time(), " - normalize expression")
logcounts(spe_pseudo) <- edgeR::cpm(edgeR::calcNormFactors(spe_pseudo),
               log = TRUE,
               prior.count = 1
    )

logcounts(spe_pseudo)[1:5,1:5]

if(is(spe_pseudo, "SpatialExperiment")) {
    ## Drop things we don't need
    spatialCoords(spe_pseudo) <- NULL
    imgData(spe_pseudo) <- NULL
}

message(Sys.time(), " - save data")
saveRDS(spe_pseudo, file = here(data_dir, sprintf("spe_pseudobulk_only_SpD.rds")))
# spe_pseudo <- readRDS(here(data_dir, sprintf("spe_pseudobulk_only-%s.rds", cluster_var)))




################***Kristen's suggestion: DE at donor level***##################

summed_DE <- aggregateAcrossCells(
    spe,
    DataFrame(
        reg_sample_id = spe$sample_id
    )
)
summed_DE
dim(summed_DE)

# Rename ncells to nspots
colData(summed_DE)$nspots <- colData(summed_DE)$ncells
colData(summed_DE)$ncells <- NULL  # Remove the old column
colnames(summed_DE) <- summed_DE$sample_id

summed_DE$diagnosis <- factor(summed_DE$diagnosis, levels = c("Control", "Autism"))
colData(summed_DE)$sample_processing <- ifelse(colData(summed_DE)$sample_id %in% problematic_samples, "batch_2", "batch_1")
colData(summed_DE)$sample_processing <- as.factor(summed_DE$sample_processing)

# Define the k values to process
k_values <- c(11)

# Loop over each k value and calculate the number of cells per (sample_id + BayesSpace cluster)
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k value

    # Get BayesSpace cluster assignments for the current k
    cluster_ids <- spe[[paste0("BayesSpace_PCA_Harmony_k", k_nice)]]

    # Create a data frame with sample_id and cluster_ids
    df <- data.frame(sample_id = spe$sample_id, cluster_ids = cluster_ids)

    # Create a table between sample_id and cluster_ids
    k_table <- table(df$sample_id, df$cluster_ids)

    # Add a 'Total' column to the table by summing across rows (sum of cells for each sample_id)
    k_table <- cbind(k_table, Total = rowSums(k_table))

    # Add a ncells from summed_DE
    k_table <- cbind(k_table, nspots = summed_DE$nspots)
    k_table_subset <- k_table[colnames(summed_DE), grepl("^Sp", colnames(k_table))]

    ## Compute ILR
    k_table_ilr <- ilr(k_table_subset)
    ## Note that this is basically the same as
    ## ilr(k_table_subset / rowSums(k_table_subset))
    ##rowSums(k_table_subset / rowSums(k_table_subset))  equal to 1
    colnames(k_table_ilr) <- paste0("ILR_SpD", k_nice, "_", seq_len(ncol(k_table_ilr)))

    colData(summed_DE) <- cbind(colData(summed_DE), k_table_subset, as.data.frame(k_table_ilr))

    # Print the table of cell counts per sample_id and cluster
    message("Cell counts per sample_id and cluster for k=", k_nice)
    print(k_table)
    message("-------------------------------------------------------------")
}
#
# ## For being able to still use pseudobulkDGE()
# summed_DE$fake_cluster <- "Donor"
#
## Compute WM fraction in a k-dependent way
summed_DE$WM_fraction_k11 <- (summed_DE$Sp11D03+summed_DE$Sp11D05)/ summed_DE$nspots

## Compute Layer vasc fraction in a k-dependent way
summed_DE$vas_fraction_k11 <- summed_DE$Sp11D04/ summed_DE$nspots

## Compute Layer 1 fraction in a k-dependent way
summed_DE$L1_fraction_k11 <- (summed_DE$Sp11D01+summed_DE$Sp11D08)/ summed_DE$nspots

## Compute Layer 2+3 fraction in a k-dependent way
summed_DE$L2_fraction_k11 <- summed_DE$Sp11D09/ summed_DE$nspots

## Compute Layer 3 fraction in a k-dependent way
summed_DE$L3_fraction_k11 <- summed_DE$Sp11D11/ summed_DE$nspots

## Compute Layer 4 fraction in a k-dependent way
summed_DE$L4_fraction_k11 <- summed_DE$Sp11D02/ summed_DE$nspots

## Compute Layer 5/4 fraction in a k-dependent way
summed_DE$L5_4_fraction_k11 <- summed_DE$Sp11D07/ summed_DE$nspots

## Compute Layer 5 fraction in a k-dependent way
summed_DE$L5_fraction_k11 <- summed_DE$Sp11D06/ summed_DE$nspots
## Compute Layer 6 fraction in a k-dependent way
summed_DE$L6_fraction_k11 <- summed_DE$Sp11D10/ summed_DE$nspots


saveRDS(summed_DE, file = here(data_dir, "donor_summed_DE.rds"))

# Convert data to long format for ggplot
df_long <- data.frame(
  sample_id = summed_DE$sample_id,
  WM_fraction_k11 = summed_DE$WM_fraction_k11 ,
  L1_vas_fraction_k11 = summed_DE$vas_fraction_k11,
  L1_fraction_k11 = summed_DE$L1_fraction_k11,
  L2_fraction_k11 = summed_DE$L2_fraction_k11,
  L3_fraction_k11 = summed_DE$L3_fraction_k11,
  L4_fraction_k11 = summed_DE$L4_fraction_k11,
  L5_4_fraction_k11 = summed_DE$L5_4_fraction_k11,
  L5_fraction_k11 = summed_DE$L5_fraction_k11,
  L6_fraction_k11 = summed_DE$L6_fraction_k11
) |>
pivot_longer(-sample_id, names_to = "Layer", values_to = "Fraction")

df_long <- df_long |>
  separate(Layer, into = c("Layer", "k_value"), sep = "_k", remove = FALSE)

library(Polychrome)
n_layers <- length(unique(df_long$Layer))
pal <- palette36.colors(n_layers)
names(pal) <- levels(factor(df_long$Layer))
# Stacked Bar Plot
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~ k_value, scales = "free_x") +
  theme_bw() +
  labs(title = "Layer Composition Across Samples",
       x = "Sample ID", y = "Fraction") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  scale_fill_manual(values = pal)
ggsave(p, filename = here(plot_dir,"stacked_barplot.png"))

p2 <- ggplot(df_long, aes(x = Layer, y = Fraction, fill = Layer)) +
  geom_boxplot(alpha = 0.7) +
  facet_wrap(~ k_value) +
  theme_bw() +
  labs(title = "Distribution of Layer Fractions by k",
       x = "Layer", y = "Fraction")+
  theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
  scale_fill_manual(values = pal)
ggsave(p2, filename = here(plot_dir, "boxplot.png"))
# slurmjobs::job_single('01_create_pseudobulk_data', create_shell = TRUE, memory = '25G', command = "Rscript 01_create_pseudobulk_data.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
