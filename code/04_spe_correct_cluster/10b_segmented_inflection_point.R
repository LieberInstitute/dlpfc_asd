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

plot_dir <- here("plots", "04_spe_correct_cluster", "10_fasthplus")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))


fasthplus <- read.csv(file = here(data_dir, "fasthplus_results-BayesSpace_PCA_Harmony.csv"))
# fasthplus <- fasthplus[fasthplus$X != "" & !is.na(fasthplus$X.1), ]
# Rename the column for easier processing
colnames(fasthplus) <- c("combined_column")

# Check the first few rows
head(fasthplus)

# Remove unwanted rows (those containing "cluster fasthplus")
fasthplus <- fasthplus |>
  filter(!grepl("cluster", combined_column))

# Separate the concatenated column into three parts (assuming space separation)
fasthplus <- fasthplus |>
  separate(combined_column, into = c("X", "cluster", "fasthplus"), sep = " ", extra = "merge")

# Convert to tibble and extract numeric values for k
fasthplus <- fasthplus |>
  as_tibble() |>
  mutate(
    fasthplus = as.numeric(fasthplus),  # Convert fasthplus column to numeric
    k = parse_number(cluster)  # Extract k value from cluster names
  ) |>
  arrange(k)

# View cleaned data
print(fasthplus)

# Arrange data by descending fasthplus values
fasthplus <- fasthplus |> arrange(desc(fasthplus))

# Fit a linear model
f2 <- lm(fasthplus ~ k, data = fasthplus)

# Apply segmented regression
seg2 <- segmented(f2, seg.Z = ~k, npsi = 2)

# Print segmented model summary
summary(seg2)

# Call: segmented.lm(obj = f2, seg.Z = ~k, npsi = 2)
# 
# Coefficients of the linear terms:
# (Intercept)            k         U1.k         U2.k  
#     0.16248      0.01671     -0.02876      0.01240  
# 
# Estimated Break-Point(s):
# psi1.k  psi2.k  
#   4.25   10.17  

pdf(file = here(plot_dir,"fasthplus.pdf"))
ggplot(data = fasthplus, aes(x = k, y = fasthplus, group = 1)) +
    geom_line() +
    geom_point() +
    theme_bw(base_size = 20) +
    geom_vline(xintercept = 12, color = "red", linewidth = 0.75) +
    annotate(geom = "text", label = "k = 12", x = 14, y = 0.3, color = "red", size = 5) +
    geom_vline(xintercept = 4, color = "gray", linewidth = 0.75, linetype = "dotted") +
    annotate(geom = "text", label = "k = 4", x = 6, y = 0.3, color = "gray", size = 5)
dev.off()

seg3 <- segmented(f2,
    seg.Z = ~k,
    npsi = 3
)
# Call: segmented.lm(obj = f2, seg.Z = ~k, npsi = 3)
# 
# Coefficients of the linear terms:
# (Intercept)            k         U1.k         U2.k         U3.k  
#    0.257946    -0.008776     0.016306    -0.009335     0.003757  
# 
# Estimated Break-Point(s):
# psi1.k  psi2.k  psi3.k  
#  12.01   14.79   22.00  

pdf(file = here(plot_dir,"fasthplus.pdf"))
ggplot(data = df, aes(x = k, y = X1.h, group = 1)) +
    geom_line() +
    geom_point() +
    theme_bw(base_size = 20) +
    geom_vline(xintercept = 10, color = "red", linewidth = 0.75) +
    annotate(geom = "text", label = "k = 10", x = 12, y = 0.3, color = "red", size = 5) +
    geom_vline(xintercept = 6, color = "gray", linewidth = 0.75, linetype = "dotted") +
    annotate(geom = "text", label = "k = 4", x = 6, y = 0.3, color = "gray", size = 5)
dev.off()


# slurmjobs::job_single('10b_segmented_inflection', create_shell = TRUE, memory = '25G', command = "Rscript 10b_segmented_inflection.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()