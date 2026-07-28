## Script to make a table for spot-level metadata and nucleus counts- Table S6
## Each row corresponds to a single Visium spot and includes the donor number, Visium slide with capture area ID, spot barcode, layer spatial domain, and the number of segmented nuclei fully contained within the spot used for neuropil classification.


library("spatialLIBD")
library("HDF5Array")
library("scater")
library("tidyr")
library("tidyverse")
library("readxl")
library("here")
library("sessioninfo")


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
#spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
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
  "Sp11D03" = "DWM",
  "Sp11D01" = "Dropped" 
)

spe$layer <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k11)]

spe$layer <- factor(spe$layer,
levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM", "Dropped"))
levels(spe$layer)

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
spe$num_nuclei_centroid_within <- nuc_count[spe$key2, "num_nuclei_centroid_within"]
# spe$num_nuclei_within[which(spe$BayesSpace_PCA_Harmony_k11 == "Sp11D01")] <- "NA"
# spe$num_nuclei_intersect[spe$BayesSpace_PCA_Harmony_k11 == "Sp11D01"] <-  "NA"
# spe$num_nuclei_centroid_within[spe$BayesSpace_PCA_Harmony_k11 == "Sp11D01"] <-  "NA"
is.numeric(spe$num_nuclei_within)

spot_table <- data.frame(
    key = colData(spe)$key,
    sample_id = colData(spe)$sample_id,
    spot_barcode = colnames(spe),
    slide = colData(spe)$slide,
    capture_area_id = colData(spe)$spaceranger_id,
    SpD = colData(spe)$layer,
    sum_umi = colData(spe)$sum_umi,
    num_genes_detected = colData(spe)$sum_gene,
    MitoRatio = colData(spe)$expr_chrM_ratio,
    num_nuclei_within = colData(spe)$num_nuclei_within,
    num_nuclei_intersect = colData(spe)$num_nuclei_intersect,
    num_nuclei_centroid_within = colData(spe)$num_nuclei_centroid_within
)

data_dir <- here("processed-data", "10_neuropil_analysis", "08_nuclei_counts")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

library(writexl)
file_path <- file.path(here(data_dir, "nuclei_counts.xlsx"))
write_xlsx(spot_table, path = file_path)

# table(
#     spe$BayesSpace_PCA_Harmony_k11 == "Sp11D01",
#     is.na(spe$num_nuclei_within)
# )
# sum(spe$BayesSpace_PCA_Harmony_k11 == "Sp11D01")
head(rownames(spe))


## check with raw meta data
data_dir <- here("processed-data", "02_build_spe", "04_QC_spe", "final_dataset")
raw_spe <- readRDS(here(data_dir, "QC_final_spe_raw_app.rds"))
colnames(colData(raw_spe))
colnames(colData(spe))
dim(spe)
dim(raw_spe)

# Columns  to add from post-QC spe
cols_to_add <- c(
    "layer",
    "key2",
    "num_nuclei_within",
    "num_nuclei_intersect",
    "num_nuclei_centroid_within"
)

# Match raw_spe keys to post-QC spe keys
idx <- match(raw_spe$key, spe$key)

# Add columns
for (col in cols_to_add) {
    # Convert to character so "Not_Applicable" can be added
    values <- as.character(spe[[col]][idx])
    
    # Assign Not_Applicable to raw_spe spots not present in spe
    values[is.na(idx)] <- "Not_Applicable"
    
    # Add to raw_spe
    raw_spe[[col]] <- values
}

spot_table <- data.frame(
    key = colData(raw_spe)$key,
    sample_id = colData(raw_spe)$sample_id,
    spot_barcode = colnames(raw_spe),
    slide = colData(raw_spe)$slide,
    capture_area_id = colData(raw_spe)$spaceranger_id,
    SpD = colData(raw_spe)$layer,
    sum_umi = colData(raw_spe)$sum_umi,
    num_genes_detected = colData(raw_spe)$sum_gene,
    MitoRatio = colData(raw_spe)$expr_chrM_ratio,
    num_nuclei_within = colData(raw_spe)$num_nuclei_within,
    num_nuclei_intersect = colData(raw_spe)$num_nuclei_intersect,
    num_nuclei_centroid_within = colData(raw_spe)$num_nuclei_centroid_within,
    scran_high_lib_size_edge = colData(raw_spe)$scran_high_lib_size_edge,
    local_outliers = colData(raw_spe)$local_outliers,
    ManualAnnotation = colData(raw_spe)$ManualAnnotation
)
# Replace NA values with "Not_Applicable"
spot_table$scran_high_lib_size_edge <- as.character(
    spot_table$scran_high_lib_size_edge
)
spot_table$scran_high_lib_size_edge[
    is.na(spot_table$scran_high_lib_size_edge)
] <- "NA"

spot_table$local_outliers[
    is.na(spot_table$local_outliers)
] <- "NA"

spot_table$ManualAnnotation[
    is.na(spot_table$ManualAnnotation)
] <- "NA"

data_dir <- here("processed-data", "10_neuropil_analysis", "08_nuclei_counts")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

library(writexl)
file_path <- file.path(here(data_dir, "meta_data_nuclei_counts.xlsx"))
write_xlsx(spot_table, path = file_path)