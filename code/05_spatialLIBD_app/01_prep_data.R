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

modeling_results_k09 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "test_probeset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "modeling_results-BayesSpace_PCA_Harmony_k09.rds"
    )
)

spe_pb_k09 <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "test_probeset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "spe_pseudobulk-BayesSpace_PCA_Harmony_k09.rds"
    )
)

##define cluster col - needs better documentation in spatialLIBD::sig_genes_extract_all

spe_pb_k09$spatialLIBD <- spe_pb_k09$BayesSpace_PCA_Harmony_k09

tests <- lapply(modeling_results_k09, function(x) {
    colnames(x)[grep("stat", colnames(x))]
})

k=9
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))

sig_genes_k09 <- sig_genes_extract_all(
    modeling_results = modeling_results_k09,
    sce_layer = spe_pb_k09,
    n = nrow(spe_pb_k09)
)

nrow(sig_genes_k09)


saveRDS(sig_genes_k09, file = here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "sig_genes_k09.rds"))

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
