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


data_dir <- here("processed-data", "04_spe_correct_cluster", "final_dataset", "10_fasthplus")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "04_spe_correct_cluster", "final_dataset", "10_fasthplus")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "final_dataset", "spe_ASD"))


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

# Call:
# segmented.lm(obj = f2, seg.Z = ~k, npsi = 2)
#
# Estimated Break-Point(s):
#           Est. St.Err
# psi1.k 12.529  1.588
# psi2.k 22.534  3.620
#
# Coefficients of the linear terms:
#              Estimate Std. Error t value Pr(>|t|)
# (Intercept)  0.252210   0.011467  21.994 1.75e-15 ***
# k           -0.005846   0.001428  -4.094 0.000565 ***
# U1.k         0.007333   0.002019   3.632       NA
# U2.k        -0.003717   0.003413  -1.089       NA
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#
# Residual standard error: 0.01297 on 20 degrees of freedom
# Multiple R-Squared: 0.6401,  Adjusted R-squared: 0.5501
#
# Boot restarting based on 6 samples. Last fit:
# Convergence attained in 3 iterations (rel. change 1.2749e-13)

pdf(file = here(plot_dir,"fasthplus.pdf"))
ggplot(data = fasthplus, aes(x = k, y = fasthplus, group = 1)) +
    geom_line() +
    geom_point() +
    theme_bw(base_size = 20) +
    geom_vline(xintercept = 10, color = "red", linewidth = 0.75) +
    annotate(geom = "text", label = "k = 10", x = 14, y = 0.3, color = "red", size = 5) +
    geom_vline(xintercept = 26, color = "gray", linewidth = 0.75, linetype = "dotted") +
    annotate(geom = "text", label = "k = 26", x = 24, y = 0.3, color = "gray", size = 5)
dev.off()


# slurmjobs::job_single('10b_segmented_inflection', create_shell = TRUE, memory = '25G', command = "Rscript 10b_segmented_inflection.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
