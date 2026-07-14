library("spatialLIBD")
library("HDF5Array")
library("scater")
library("tidyr")
library("tidyverse")
library("readxl")
library("here")
library("sessioninfo")

#### Set up dirs ####
# cell_type_col <- "cellType_broad_hc"
data_dir <- here("processed-data", "10_neuropil_analysis", "01_pseudobulk_neu_postdrop")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "10_neuropil_analysis", "01_pseudobulk_neu_postdrop")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
## message(Sys.time(), " - Load HDF5 SPE")
# spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))

spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe_original))

## drop image data for pseudobulked objects
spatialCoords(spe_original) <- NULL
imgData(spe_original) <- NULL

#make a cope of original spe.
spe <- spe_original
spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
ncol(spe_original)
ncol(spe)
 dim(spe) # 18019 65631

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

## add layer names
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

spe$layer <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k11)]

spe$layer <- factor(spe$layer,
levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM"))
levels(spe$layer)

message("------------------------------------------------------------")

# Define the k values to process
k_values <- c(11)
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")



nuc_count_fn <- list.files(here("processed-data","08_nuclear_counts"), pattern = ".csv.gz", full.names = TRUE)

nuc_count <- map_dfr(nuc_count_fn, ~read.csv(gzfile(.x), row.names = 1))
dim(nuc_count)
head(nuc_count)

# match key
# spe$key2 <- sub("_Br[0-9]+$", paste0("_", spe$spaceranger_id), spe$key)
spe$key2 <- mapply(
    function(key, sid) {
        sub("_Br[0-9]+$", paste0("_", sid), key)
    },
    spe$key,
    spe$spaceranger_id,
    USE.NAMES = FALSE
)
table(spe$key2 %in% rownames(nuc_count))

spe$num_nuclei_within <- nuc_count[spe$key2, "num_nuclei_within"]
spe$num_nuclei_intersect <- nuc_count[spe$key2, "num_nuclei_intersect"]

pd <- colData(spe) |> as.data.frame()

message("summary by SpD: nuclei_within")
pd |>
    group_by(layer) |>
    summarise(
        median_nuc = median(num_nuclei_within),
        n_0_nuc = sum(num_nuclei_within == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_within, 0.95),
        n_30_nuc = sum(num_nuclei_within > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_within)
    ) |>
    rename(SpD = layer)

message("summary across all SpDs by sample id")
pd |>
    group_by(sample_id) |>
    summarise(
        median_nuc = median(num_nuclei_within),
        n_0_nuc = sum(num_nuclei_within == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_within, 0.95),
        n_30_nuc = sum(num_nuclei_within > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_within)
    )

message("Percent neuropil spots by diagnosis within each SpD")
pd |>
    group_by(layer, diagnosis) |>
    summarise(
        n_spots = n(),
        n_neuropil = sum(num_nuclei_within == 0),
        #p_neuropil = 100 * n_neuropil / n_spots,
        prop_neuropil = n_neuropil / n_spots,
        .groups = "drop"
    ) |>
    rename(
        SpD = layer,
        Diagnosis = diagnosis,
        `Total layer spots` = n_spots,
        `Neuropil layer spots` = n_neuropil,
        `Prop Neuropil` = prop_neuropil
    )

##########neuropil stacked barplot#######
plot_df <- pd |>
    #filter(!layer %in% c("Vasc", "SWM", "DWM")) |>
    mutate(
        spot_type = if_else(
            num_nuclei_within == 0,
            "Neuropil",
            "Non-neuropil"
        )
    ) |>
    mutate(
        diagnosis = recode(
            diagnosis,
            "Control" = "NTC",
            "Autism" = "ASD"
        )
    ) |>
    count(layer, diagnosis, spot_type) |>
    group_by(layer, diagnosis) |>
    mutate(
        prop = n / sum(n)
    ) |>
    ungroup()

##reorder groups
plot_df <- plot_df |>
    mutate(
        spot_type = factor(
            spot_type,
            levels = c("Non-neuropil", "Neuropil")
        )
    )

library(ggplot2)
library(scales)
p<-ggplot(plot_df,
       aes(x = layer, y = prop, fill = spot_type)) +
    geom_col(width = 0.8) +
    facet_wrap(~diagnosis) +
    scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1)) +#labels = percent_format()
    scale_fill_manual(
        values = c(
            "Neuropil" = "darkgreen",
            "Non-neuropil" = "grey70"
        )
    ) +
    labs(
        x = "Layer",
        y = "Proportion of Neuropil spots",
        fill = NULL
    ) +
    theme_bw(base_size = 14)

plot_file <- file.path(plot_dir, "neuropil_prop.pdf")
ggsave(filename = plot_file, plot = p, width = 10, height = 5, dpi = 300)

df_wide <- plot_df |>
    dplyr::select(layer, diagnosis, spot_type, prop) |>
    pivot_wider(names_from = spot_type,
        values_from = prop,
        names_glue = "{spot_type}_prop")

# # A tibble: 14 × 4
#    layer diagnosis Neuropil_prop `Non-neuropil_prop`
#    <fct> <chr>             <dbl>               <dbl>
#  1 L1    ASD              0.180                0.820
#  2 L1    NTC              0.155                0.845
#  3 L2    ASD              0.0723               0.928
#  4 L2    NTC              0.0726               0.927
#  5 L3    ASD              0.0797               0.920
#  6 L3    NTC              0.0762               0.924
#  7 L4    ASD              0.0579               0.942
#  8 L4    NTC              0.0586               0.941
#  9 L5a   ASD              0.0571               0.943
# 10 L5a   NTC              0.0512               0.949
# 11 L5b   ASD              0.0562               0.944
# 12 L5b   NTC              0.0418               0.958
# 13 L6    ASD              0.0686               0.931
# 14 L6    NTC              0.0611               0.939

plot_df |>
    filter(spot_type == "Neuropil") |>
    summarise(total_neuropil = sum(n))
# A tibble: 1 × 1
#   total_neuropil
#            <int>
# 1           3884

##############################################
### check nuclei_intersect
message("summary by SpD: nuclei_intersect")
pd |>
    group_by(layer) |>
    summarise(
        median_nuc = median(num_nuclei_intersect),
        n_0_nuc = sum(num_nuclei_intersect == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_intersect, 0.95),
        n_30_nuc = sum(num_nuclei_intersect > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_intersect)
    ) |>
    rename(SpD = layer)


#################################################
neuropil_counts <- pd |>
    mutate(neuropil = num_nuclei_intersect == 0) |>
    filter(neuropil) |>
    count(spaceranger_id, layer, name = "n_neuropil_spots") |>
    arrange(layer, n_neuropil_spots)

neuropil_counts

neuropil_counts |>
    group_by(layer) |>
    summarise(
        n_samples = n(),
        median_spots = median(n_neuropil_spots),
        q25 = quantile(n_neuropil_spots, 0.25),
        q75 = quantile(n_neuropil_spots, 0.75),
        min_spots = min(n_neuropil_spots)
    )


pd |>
    filter(num_nuclei_intersect == 0) |>
    count(layer, sample_id, diagnosis,
          name = "n_spots") |>
    group_by(layer, diagnosis) |>
    summarise(
        n_samples = n(),
        median_spots = median(n_spots),
        min_spots = min(n_spots),
        max_spots = max(n_spots),
        n_lt10 = sum(n_spots < 10),
        .groups = "drop"
    )


#spe_neuropil <- spe[, spe$num_nuclei_intersect == 0] ## 18019 1781 
spe_neuropil <- spe[, spe$num_nuclei_within == 0] # 18019 4420 
pb_qc <- colData(spe_neuropil) |>
    as.data.frame() |>
    count(sample_id, diagnosis, layer,
          name = "n_spots")

pb_qc
pb_qc |>
    group_by(layer, diagnosis) |>
    summarise(
        n_samples = n(),
        median_spots = median(n_spots),
        min_spots = min(n_spots),
        max_spots = max(n_spots),
        .groups = "drop"
    )
pb_qc |> count(layer, diagnosis)
pb_keep <- pb_qc |> filter(n_spots >= 10)
pb_keep |> count(layer, diagnosis)
table(pb_keep$diagnosis, pb_keep$layer)
summed_k <- aggregateAcrossCells(
    spe_neuropil,
    ids = DataFrame(
        layer = spe_neuropil$layer,
        sample_id = spe_neuropil$sample_id
    )
)
#dim: 18019 128 
# Rename ncells to nspots
colData(summed_k)$nspots <- colData(summed_k)$ncells
colData(summed_k)$ncells <- NULL 

# Exploring nspots
min_nspots <- 10
message("Total nspots: ", sum(summed_k$nspots))
message("Number of groups with nspots < ",
    min_nspots,
    ": ",
    sum(summed_k$nspots < min_nspots))
message("Summary of nspots:")
print(summary(summed_k$nspots))

    if (!is.null(min_nspots)) {
        message(
            Sys.time(),
            " dropping ",
            sum(summed_k$nspots < min_nspots),
            " pseudo-bulked samples that are below 'min_nspots'."
        )
        summed_k <- summed_k[, summed_k$nspots >= min_nspots]
    }

#2026-06-03 10:58:30.115037 dropping 31 pseudo-bulked samples that are below 'min_nspots'.

# Compute mitochondrial expression ratio
is_mito <- which(seqnames(summed_k) == "chrM")
summed_k$expr_chrM <- colSums(counts(summed_k)[is_mito, , drop = FALSE])
summed_k$sum_umi <- colSums(counts(summed_k))
summed_k$expr_chrM_ratio <- summed_k$expr_chrM / summed_k$sum_umi

# Convert relevant variables
summed_k$diagnosis <- factor(summed_k$diagnosis, levels = c("Control", "Autism"))
summed_k$age <- as.numeric(summed_k$age)

# Add PMI values
summed_k$pmi <- as.numeric(summed_k$pmi)

# Convert BayesSpace to factor
summed_k$Layer <- as.factor(summed_k$layer)

# convert round to factor for batch effect test
summed_k$round <- as.factor(summed_k$round)

# Add group column
summed_k$sample_processing <- ifelse(summed_k$sample_id %in% problematic_samples, "lot_2", "lot_1")
summed_k$sample_processing <- as.factor(summed_k$sample_processing)

saveRDS(summed_k, file = here(data_dir, sprintf("summed_k_neuropil.rds")))

summed_k <- readRDS(here(data_dir, sprintf("summed_k_neuropil.rds")))
###########################################
###layer composition of the neuropil spots
library("compositions")

summed_DE <- aggregateAcrossCells(
    spe_neuropil,
    DataFrame(
        reg_sample_id = spe_neuropil$sample_id
    )
)
summed_DE
dim(summed_DE) #[1] 18019    16

# Rename ncells to nspots
colData(summed_DE)$nspots <- colData(summed_DE)$ncells
colData(summed_DE)$ncells <- NULL  # Remove the old column
colnames(summed_DE) <- summed_DE$sample_id

summed_DE$diagnosis <- factor(summed_DE$diagnosis, levels = c("Control", "Autism"))
colData(summed_DE)$sample_processing <- ifelse(colData(summed_DE)$sample_id %in% problematic_samples, "batch_2", "batch_1")
colData(summed_DE)$sample_processing <- as.factor(summed_DE$sample_processing)

saveRDS(summed_DE, file = here(data_dir, paste0("donor_summed_DE_k11_neuropil.rds")))
#summed_DE<- readRDS(file.path(here(data_dir, "donor_summed_DE_k11_neuropil.rds")))
# Define the k values to process
k_values <- c(11)

# Loop over each k value and calculate the number of cells per (sample_id + BayesSpace cluster)
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k value

    # Get BayesSpace cluster assignments for the current k
    cluster_ids <- spe_neuropil$layer

    # Create a data frame with sample_id and cluster_ids
    df <- data.frame(sample_id = spe_neuropil$sample_id, cluster_ids = cluster_ids)

    # Create a table between sample_id and cluster_ids
    k_table <- table(df$sample_id, df$cluster_ids)

    # Add a 'Total' column to the table by summing across rows (sum of cells for each sample_id)
    k_table <- cbind(k_table, Total = rowSums(k_table))

    # Add a ncells from summed_DE
    k_table <- cbind(k_table, nspots = summed_DE$nspots)
    #k_table_subset <- k_table[colnames(summed_DE), grepl("^Sp", colnames(k_table))]
    k_table_subset <- k_table[colnames(summed_DE), seq_len(ncol(k_table) - 2)]

    ## Compute ILR
    k_table_ilr <- ilr(k_table_subset)
    ## Note that this is basically the same as
    ## ilr(k_table_subset / rowSums(k_table_subset))
    ##rowSums(k_table_subset / rowSums(k_table_subset))  equal to 1
    #colnames(k_table_ilr) <- paste0("ILR_SpD", k_nice, "_", seq_len(ncol(k_table_ilr)))
    colnames(k_table_ilr) <- paste0("ILR_SpD", k_nice, "_", seq_len(ncol(k_table_ilr)))

    colData(summed_DE) <- cbind(colData(summed_DE), k_table_subset, as.data.frame(k_table_ilr))

    # Print the table of cell counts per sample_id and cluster
    message("Cell counts per sample_id and cluster for k=", k_nice)
    print(k_table)
    message("-------------------------------------------------------------")
}

library("Polychrome")

# Full set of domains (including the dropped one)
levels_var <- levels(spe_neuropil$BayesSpace_PCA_Harmony_k11)
spd_cols_full <- Polychrome::palette36.colors(length(levels_var))
names(spd_cols_full) <- levels_var

# Fixed palette
pal_all <- spd_cols_full[names(domain_to_layer)]
names(pal_all) <- domain_to_layer
tmp <- pal_all

pal_all["L1"] <- tmp["L2"]
pal_all["L2"] <- tmp["L1"]

pal_all["SWM"] <- tmp["DWM"]
pal_all["DWM"]  <- tmp["SWM"]
# laminar order
domain_order <- c(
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

library(dplyr)
library(tidyr)

cd <- as.data.frame(colData(summed_DE))
df_long <- cd |>
    dplyr::select(sample_id, diagnosis, nspots, all_of(domain_order)) |>
    pivot_longer(
        cols = all_of(domain_order),
        names_to = "Layer",
        values_to = "count"
    ) |>
    mutate(Fraction = count / nspots,
        Layer = factor(Layer, levels = domain_order))

sample_order <- df_long |>
    distinct(sample_id, diagnosis) |>
    mutate(diagnosis = factor(diagnosis, levels = c("Control", "Autism"))) |>
    arrange(diagnosis, sample_id) |>
    pull(sample_id)

df_long <- df_long |>
    mutate(sample_id = factor(sample_id, levels = sample_order))

n_control =8
library(ggtext)

label_colors <- with(
  df_long |>
    distinct(sample_id, diagnosis) |>
    mutate(
      sample_id_new = ifelse(
        diagnosis == "Control",
        paste0(sample_id, "_NTC"),
        paste0(sample_id, "_ASD")
      ),
      label = ifelse(
        diagnosis == "Control",
        paste0("<span style='color:#4F6980'>", sample_id_new, "</span>"),
        paste0("<span style='color:#B66353'>", sample_id_new, "</span>")
      )
    ),
  setNames(label, sample_id)
)

sample_order_spd05 <- df_long |>
  filter(Layer == "DWM") |>
  arrange(Fraction) |>
  pull(sample_id)

df_long <- df_long |>
  mutate(sample_id = factor(sample_id, levels = sample_order_spd05))
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_bw() +
  labs(
    #title = "BayesSpace Composition Across Samples (ordered by DWM)",
    x = "Sample ID",
    y = "Neuropil Layer Proportion per Sample",
    fill = "Layer Label"
  ) +
  scale_fill_manual(values = pal_all) +
  scale_x_discrete(labels = label_colors) +
  theme(
    axis.text.x = ggtext::element_markdown(angle = 90, vjust = 0.5,  hjust = 0.5, size = 18),
    axis.text.y = element_text(size = 18),
    axis.title.x = element_text(size = 20, margin = margin(t = 10)),
    axis.title.y = element_text(size = 20, margin = margin(r = 10)),
    #plot.title = element_text(size = 14),

    legend.title = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.position = "right"
  )

ggsave(p, filename = here(plot_dir,"order_dwm_proportion_plot-color.pdf"))

message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
