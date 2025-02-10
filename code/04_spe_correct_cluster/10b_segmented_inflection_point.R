## Adapted from https://github.com/LieberInstitute/LFF_spatial_asd/blob/c17ff195385ea2c2959d4354e2ed8aa582a92bdd/code/05_spe_correct_cluster/10_spatial_registration_DLPFC.R - Louise Huuki-Myers, September 2024
## Compare ERC spatial Domains to DLPFC layers

## Evaluate fast h+ metric for spatial clusters
## Adapted from https://github.com/LieberInstitute/spatialDLPFC/blob/bd93c980d7653579f81ff1c91c309cea0c7474a6/code/analysis/06_fasthplus/01_fasthplus.R

library("SpatialExperiment")
library("spatialLIBD")
library("tidyverse")
library("segmented")
library("here")
library("sessioninfo")


data_dir <- here("processed-data", "04_spe_correct_cluster", "10_fasthplus")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)



#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))
stopifnot(cluster_k %in% colnames(colData(spe)))


fasthplus <- read.csv(file = here(data_dir, "fasthplus_results-BayesSpace_PCA_Harmony.csv"))
fasthplus <- fasthplus[fasthplus$X != "" & !is.na(fasthplus$X.1), ]
colnames(fasthplus) <- c("cluster", "fasthplus")

# fasthplus <- fasthplus |> 
#     filter(!grepl("cluster","cluster fasthplus")) |>
#     separate("cluster fasthplus", into = c(NA, "cluster", "fasthplus"), sep = " ") |>
#     as_tibble() |>
#     mutate(k = parse_number(cluster)) |>
#     arrange(k)

fasthplus |> arrange(desc(fasthplus))

# Extract k value from cluster names
fasthplus$k <- as.numeric(gsub("BayesSpace_PCA_Harmony_k", "", fasthplus$cluster))
f2 <- lm(fasthplus ~ k, data = fasthplus)


seg2 <- segmented(f2,
    seg.Z = ~k,
    npsi = 2
)

# Call: segmented.lm(obj = f2, seg.Z = ~k, npsi = 2)
# 
# Coefficients of the linear terms:
# (Intercept)            k         U1.k         U2.k  
#     0.16248      0.01671     -0.02876      0.01240  
# 
# Estimated Break-Point(s):
# psi1.k  psi2.k  
#   4.25   10.17  

# slurmjobs::job_single('10b_segmented_inflection', create_shell = TRUE, memory = '25G', command = "Rscript 10b_segmented_inflection.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()