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
  "Sp11D01" = "N/A" 
)

spe$layer <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k11)]

spe$layer <- factor(spe$layer,
levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM", "N/A"))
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
