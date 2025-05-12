library("spatialLIBD")
library("HDF5Array")
library("Matrix")
library("here")
library("sessioninfo")

## local data
#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "test_probeset", "spe_ASD"))

lobstr::obj_size(spe)

#### Convert Assays to sparseMatrix for portability ####
assayNames(spe)
message(Sys.time(), " - Convert Assays")
logcounts(spe) <- as(logcounts(spe), "sparseMatrix")
counts(spe) <- as(counts(spe), "sparseMatrix")

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$Visium_Reagent <- ifelse(spe$sample_id %in% problematic_samples, "lot_2", "lot_1")

## keep 10x UMAP **check
# reducedDimNames(spe)
# # [1] "10x_pca"  "10x_tsne" "10x_umap" "PCA_p1"   "PCA_p2"   "TSNE"     "UMAP"     "HARMONY"
# reducedDims(spe)$`10x_pca` <- NULL
# reducedDims(spe)$`10x_tsne` <- NULL
# reducedDims(spe)$`10x_umap` <- NULL

## Drop images we don't really use in the app
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),
]

lobstr::obj_size(spe)

spe

saveRDS(spe, here("code", "05_spatialLIBD_app", "spe_ASD_postQC_app.rds"))

#### Extract sig genes #####
## use the below code for k=16 also
message("Load modeling and pseudobulked results from registartion_wrapper()")
modeling_results_k12 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "test_probeset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "modeling_results-BayesSpace_PCA_Harmony_k12.rds"
    )
)

spe_pb_k12 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "test_probeset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "spe_pseudobulk-BayesSpace_PCA_Harmony_k12.rds"
    )
)

#### Re-create the model and block correlation (like registration_wrapper())
message("Add Anova results to modeling_results")
registration_mod <- registration_model(spe_pb_k12, covars = c("age", "diagnosis"))
block_cor <- registration_block_cor(spe_pb_k12, registration_model = registration_mod)

# Compute ANOVA results
results_anova <- registration_stats_anova(
    spe_pb_k12,
    block_cor = block_cor,
    covars = c("age", "diagnosis"),
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    suffix = "k12" # optional but useful if saving more than 1 results
)
# Add or overwrite the anova component
modeling_results_k12$anova <- results_anova

# save fixed modeling_results
saveRDS(modeling_results_k12, file = here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "modeling_results_with_anova_k12.rds"))

##define cluster col - needs better documentation in spatialLIBD::sig_genes_extract_all
spe_pb_k12$spatialLIBD <- spe_pb_k12$BayesSpace_PCA_Harmony_k12

tests <- lapply(modeling_results_k12, function(x) {
    colnames(x)[grep("stat", colnames(x))]
})

k=12
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))

sig_genes_k12 <- sig_genes_extract_all(
    modeling_results = modeling_results_k12,
    sce_layer = spe_pb_k12,
    n = nrow(spe_pb_k12)
)

message("nrow significant genes:")
nrow(sig_genes_k12)


saveRDS(sig_genes_k12, file = here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "sig_genes_k12.rds"))

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
