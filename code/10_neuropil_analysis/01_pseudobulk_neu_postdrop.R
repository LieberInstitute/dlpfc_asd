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
data_dir <- here("processed-data", "10_neuropil_analysis", "postdrop")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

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


message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
