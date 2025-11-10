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


############## for loop: ##################
# Formula to test
formula_to_use <- ~ diagnosis * expr_chrM_ratio + ncells +age +RIN
coef_name <- "diagnosisAutism:expr_chrM_ratio"
res_list <- list()

for (domain in assayNames(pb_dreamlet)) {
  message(Sys.time(), " Processing domain: ", domain)

  # --- Subset assays ---
  pb_subset <- pb_dreamlet
  assays(pb_subset) <- assays(pb_subset)[domain]

  # --- Compute metrics ---
  expr_chrM <- colSums(assay(pb_subset, 1)[is_mito_dreamlet, , drop = FALSE])
  sum_umi <- colSums(assay(pb_subset, 1))
  expr_chrM_ratio <- expr_chrM / sum_umi
  ncells <- ncell_mat[colnames(pb_subset), domain]

  # --- Clean and merge metrics into aggr_means ---
  aggr_meta <- metadata(pb_subset)$aggr_means |> as.data.frame()
  aggr_meta <- aggr_meta |> select(-matches("expr_chrM_ratio|ncells"))

  metrics_df <- data.frame(
    SpD_11 = domain,
    sample_id = colnames(pb_subset),
    expr_chrM_ratio = expr_chrM_ratio,
    ncells = ncells,
    stringsAsFactors = FALSE
  )

  aggr_meta <- aggr_meta %>%
    left_join(metrics_df, by = c("SpD_11", "sample_id"))

  metadata(pb_subset)$aggr_means <- aggr_meta

  # --- Run processAssays ---
  message(Sys.time(), "  Running processAssays for domain: ", domain)
  res_proc <- processAssays(
    sceObj = pb_subset,
    formula = formula_to_use,
    assays = domain,
    min.count = 10,
    BPPARAM = SerialParam()
  )

  # View details: check if terms were dropped
  message("Details of dropped terms and sample retention:")
  print(details(res_proc))

  # Run differential expression with dreamlet
  res_dl <- dreamlet(res_proc, formula_to_use)

  # Names of estimated coefficients
  coef_names <- coefNames(res_dl)
  message("Coefficients available for domain ", domain, ": ", paste(coef_names, collapse = ", "))

     # Safely extract top table for the coefficient of interest
    if (coef_name %in% coef_names) {
        tt <- topTable(res_dl, coef = coef_name)
        coef_values <- tt$logFC   # or $t / $P.Value depending on what you want
    } else {
        warning("Coefficient ", coef_name, " not found for domain ", domain, ". It may have been dropped.")
        coef_values <- NULL
    }

   # --- Full results from DE analysis ---
  full_results <- topTable(res_dl, coef = coef_name)

    # Save results
    res_list[[domain]] <- list(
        res_proc = res_proc,
        res_dl = res_dl,
        coef_name = coef_name,
        coef_values = coef_values,
      full_results = full_results
    )
}

res_list
library(dplyr)

# Extract full results for the domain
full_res <- as.data.frame(res_list$`L5_4~Sp11D07`$full_results)

# Filter for significant genes
sig_genes <- full_res |> filter(adj.P.Val < 0.2)

# View results
sig_genes


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
