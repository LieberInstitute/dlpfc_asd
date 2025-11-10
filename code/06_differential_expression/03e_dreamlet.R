#Maisha Barse Nov 2025
#Adapted from https://github.com/LieberInstitute/dlpfc_asd/blob/main/code/06_differential_expression/03b_muscat_DD_DS_analysis.R

library("dreamlet")
library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")
library("tidyverse")
library("ggvenn")
library("here")
library("sessioninfo")


#### Set up directories ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "03e_dreamlet", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "03e_dreamlet", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
pb_dreamlet <- readRDS(here(file.path(input_dir, "final_dataset_dreamlet_k11.rds"))) #already dropped spatial coords and images
dim(pb_dreamlet) #[1] 18019   16

# metadata(pb_dreamlet)$aggr_means

gene_info <- rowData(pb_dreamlet)
gene_map <- data.frame(
    gene = rownames(gene_info),
    gene_name = gene_info$gene_name,
    stringsAsFactors = FALSE
)

is_mito_dreamlet <- as.logical(rowData(pb_dreamlet)$is_mito)
pb_loop <- vector("list", 11)
names(pb_loop) <- assayNames(pb_dreamlet)
# a <- assay(pb_dreamlet, "L1~Sp11D01")
# head(a[, 1:3])          # inspect first 3 pseudo-bulks
# summary(as.numeric(a))  # quick check- not binary
    # Min.  1st Qu.   Median     Mean  3rd Qu.     Max.
    # 0.00     0.00     3.00    13.34    11.00 14928.00

# cellCounts gives matrix [pseudo-bulk x assay]
ncell_mat <- cellCounts(pb_dreamlet) #16 rows x 11 cols

message("Model formulae to test")
formulas <- list(
    f1 = ~ diagnosis * expr_chrM_ratio + ncells,
    f2 = ~ diagnosis * expr_chrM_ratio + ncells + age + RIN,
    f3 = ~ diagnosis * expr_chrM_ratio + ncells + age + sample_processing
)
# Coefficient of interest
coef_name <- "diagnosisAutism:expr_chrM_ratio"

# for (domain in assayNames(pb_dreamlet)) {
#     message(Sys.time(), " Processing domain: ", domain)
#
#     # Subset assays
#     pb_subset <- pb_dreamlet
#     assays(pb_subset) <- assays(pb_subset)[domain]
#
#     # Compute mitochondrial metrics
#     colData(pb_subset)$expr_chrM <- colSums(assay(pb_subset, 1)[is_mito_dreamlet, , drop = FALSE])
#     colData(pb_subset)$sum_umi <- colSums(assay(pb_subset, 1))
#     colData(pb_subset)$expr_chrM_ratio <- colData(pb_subset)$expr_chrM / colData(pb_subset)$sum_umi
#
#     # Add nCells
#     colData(pb_subset)$ncells <- ncell_mat[colnames(pb_subset), domain]
#
#     # Print first few values
#     message("expr_chrM_ratio:")
#     print(head(colData(pb_subset)$expr_chrM_ratio))
#
#     message("ncells:")
#     print(head(colData(pb_subset)$ncells))
# }



#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
