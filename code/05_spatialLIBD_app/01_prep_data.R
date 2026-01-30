library("spatialLIBD")
library("HDF5Array")
library("Matrix")
library("here")
library("sessioninfo")

## local data
#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "final_dataset", "spe_ASD"))

## Drop images we don't really use in the app
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),
]

lobstr::obj_size(spe)

#### Convert Assays to sparseMatrix for portability ####
assayNames(spe)
message(Sys.time(), " - Convert Assays")
logcounts(spe) <- as(logcounts(spe), "sparseMatrix")
counts(spe) <- as(counts(spe), "sparseMatrix")

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$sample_processing <- ifelse(spe$sample_id %in% problematic_samples, "batch_2", "batch_1")

## keep 10x UMAP **check
# reducedDimNames(spe)
# # [1] "10x_pca"  "10x_tsne" "10x_umap" "PCA_p1"   "PCA_p2"   "TSNE"     "UMAP"     "HARMONY"
# reducedDims(spe)$`10x_pca` <- NULL
# reducedDims(spe)$`10x_tsne` <- NULL
# reducedDims(spe)$`10x_umap` <- NULL


spe

saveRDS(spe, here("code", "05_spatialLIBD_app", "spe_ASD_postQC_app_final.rds"))
lobstr::obj_size(spe) #7.54 GB

spe_shiny <- spe
assays(spe_shiny) <- assays(spe_shiny)["logcounts"]
lobstr::obj_size(spe_shiny) #3.84GB
saveRDS(spe_shiny, here("code", "05_spatialLIBD_app","spe_shiny.rds"))

#### Extract sig genes #####
## use the below code for k=16 also
message("Load modeling and pseudobulked results from registartion_wrapper()")
modeling_results_k11 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "modeling_results-BayesSpace_PCA_Harmony_k11.rds"
    )
)

spe_pb_k11 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "spe_pseudobulk-BayesSpace_PCA_Harmony_k11.rds"
    )
)

# #### Re-create the model and block correlation (like registration_wrapper())
# message("Add Anova results to modeling_results")
# registration_mod <- registration_model(spe_pb_k12, covars = c("age", "diagnosis"))
# block_cor <- registration_block_cor(spe_pb_k12, registration_model = registration_mod)
#
# # Compute ANOVA results
# results_anova <- registration_stats_anova(
#     spe_pb_k12,
#     block_cor = block_cor,
#     covars = c("age", "diagnosis"),
#     gene_ensembl = "gene_id",
#     gene_name = "gene_name",
#     suffix = "k12" # optional but useful if saving more than 1 results
# )
# # Add or overwrite the anova component
# modeling_results_k12$anova <- results_anova
#
# # save fixed modeling_results
# saveRDS(modeling_results_k12, file = here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "modeling_results_with_anova_k12.rds"))

##define cluster col - needs better documentation in spatialLIBD::sig_genes_extract_all
spe_pb_k11$spatialLIBD <- spe_pb_k11$BayesSpace_PCA_Harmony_k11

tests <- lapply(modeling_results_k11, function(x) {
    colnames(x)[grep("stat", colnames(x))]
})

k=11
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))

sig_genes_k11 <- sig_genes_extract_all(
    modeling_results = modeling_results_k11,
    sce_layer = spe_pb_k11,
    n = nrow(spe_pb_k11)
)

message("nrow significant genes:")
nrow(sig_genes_k11)

message("save significant genes object at k=11")
#saveRDS(sig_genes_k11, file = here("processed-data", "04_spe_correct_cluster", "final_dataset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "sig_genes_k11.rds"))

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
