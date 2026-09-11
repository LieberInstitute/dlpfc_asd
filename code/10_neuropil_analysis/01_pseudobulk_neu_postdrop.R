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
data_dir <- here("processed-data", "10_neuropil_analysis", "01_pseudobulk")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "10_neuropil_analysis", "01_pseudobulk")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
## message(Sys.time(), " - Load HDF5 SPE")
# spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))

spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))
message("Column names in spe:")
colnames(colData(spe_original))

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL

ncol(spe_original)
ncol(spe)
 dim(spe) # 18019 65631

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

## add layer names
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

spe$layer <- factor(spe$layer,
levels = c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM"))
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

# # A tibble: 9 × 8
#   SpD   median_nuc n_0_nuc p_0_nuc   q95 n_30_nuc p_30_nuc   max
#   <fct>      <dbl>   <int>   <dbl> <dbl>    <int>    <dbl> <int>
# 1 Vasc           7     141  0.108   27.6       43 0.0328      51
# 2 L1             2    1203  0.187    7          5 0.000776    58
# 3 L2             3     695  0.0777   9          0 0           28
# 4 L3             3     694  0.0763  11         19 0.00209     47
# 5 L4             4     518  0.0565  12         42 0.00458     87
# 6 L5             4     550  0.0510  12         31 0.00288     55
# 7 L6             4     615  0.0680  11         17 0.00188     72
# 8 SWM            4     235  0.0416  11         28 0.00496     90
# 9 DWM            5     109  0.0192  11          9 0.00159    113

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
# # A tibble: 16 × 8
#    sample_id median_nuc n_0_nuc p_0_nuc   q95 n_30_nuc p_30_nuc   max
#    <chr>          <dbl>   <int>   <dbl> <dbl>    <int>    <dbl> <int>
#  1 Br1204             5     206  0.0496    14       11 0.00265     44
#  2 Br2239             3     426  0.110      9        0 0           26
#  3 Br2371             4     367  0.0810    11        7 0.00154     46
#  4 Br2701             3     410  0.108      8        2 0.000525    34
#  5 Br2708             5     239  0.0636    18       42 0.0112      87
#  6 Br5311             4     240  0.0594    11        0 0           27
#  7 Br5558             3     401  0.0945     9        1 0.000236    35
#  8 Br5572             5     185  0.0415    13        1 0.000224    37
#  9 Br5586             3     339  0.0769     8        3 0.000681    32
# 10 Br6197             4     189  0.0463    11       55 0.0135      57
# 11 Br6279             3     490  0.108     14       40 0.00878    113
# 12 Br8007             4     204  0.0532    13        7 0.00183     44
# 13 Br8218             4     253  0.0725    11        3 0.000859    50
# 14 Br8469             3     286  0.0666    10       18 0.00419     58
# 15 Br8545             4     239  0.0548     9        0 0           29
# 16 Br8580             4     286  0.0679    10        4 0.000949    47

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
# # A tibble: 18 × 5
#    SpD   Diagnosis `Total layer spots` `Neuropil layer spots` `Prop Neuropil`
#    <fct> <chr>                   <int>                  <int>           <dbl>
#  1 Vasc  Autism                    469                     49          0.104 
#  2 Vasc  Control                   840                     92          0.110 
#  3 L1    Autism                   2251                    435          0.193 
#  4 L1    Control                  4195                    768          0.183 
#  5 L2    Autism                   4056                    307          0.0757
#  6 L2    Control                  4885                    388          0.0794
#  7 L3    Autism                   4508                    344          0.0763
#  8 L3    Control                  4584                    350          0.0764
#  9 L4    Autism                   4521                    257          0.0568
# 10 L4    Control                  4643                    261          0.0562
# 11 L5    Autism                   5711                    319          0.0559
# 12 L5    Control                  5065                    231          0.0456
# 13 L6    Autism                   5144                    353          0.0686
# 14 L6    Control                  3902                    262          0.0671
# 15 SWM   Autism                   3041                    123          0.0404
# 16 SWM   Control                  2608                    112          0.0429
# 17 DWM   Autism                   3070                     72          0.0235
# 18 DWM   Control                  2604                     37          0.0142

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

plot_file <- file.path(plot_dir, "offset_neuropil_prop.pdf")
ggsave(filename = plot_file, plot = p, width = 10, height = 5, dpi = 300)

df_wide <- plot_df |>
    dplyr::select(layer, diagnosis, spot_type, prop) |>
    pivot_wider(names_from = spot_type,
        values_from = prop,
        names_glue = "{spot_type}_prop")

# # A tibble: 18 × 4
#    layer diagnosis Neuropil_prop `Non-neuropil_prop`
#    <fct> <chr>             <dbl>               <dbl>
#  1 Vasc  ASD              0.104                0.896
#  2 Vasc  NTC              0.110                0.890
#  3 L1    ASD              0.193                0.807
#  4 L1    NTC              0.183                0.817
#  5 L2    ASD              0.0757               0.924
#  6 L2    NTC              0.0794               0.921
#  7 L3    ASD              0.0763               0.924
#  8 L3    NTC              0.0764               0.924
#  9 L4    ASD              0.0568               0.943
# 10 L4    NTC              0.0562               0.944
# 11 L5    ASD              0.0559               0.944
# 12 L5    NTC              0.0456               0.954
# 13 L6    ASD              0.0686               0.931
# 14 L6    NTC              0.0671               0.933
# 15 SWM   ASD              0.0404               0.960
# 16 SWM   NTC              0.0429               0.957
# 17 DWM   ASD              0.0235               0.977
# 18 DWM   NTC              0.0142               0.986


plot_df |>
    filter(spot_type == "Neuropil") |>
    summarise(total_neuropil = sum(n))
# A tibble: 1 × 1
#   total_neuropil
#            <int>
# 1          4760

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
  #         Vasc L1 L2 L3 L4 L5 L6 SWM DWM
  # Autism     2  8  8  8  8  8  8   7   2
  # Control    3  8  8  8  8  8  7   5   1

library(scran)
summed_k <- aggregateAcrossCells(
    spe_neuropil,
    ids = DataFrame(
        layer = spe_neuropil$layer,
        sample_id = spe_neuropil$sample_id
    )
)
#dim: 18019 142 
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
