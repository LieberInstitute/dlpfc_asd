library("spatialLIBD")
library("edgeR")
library("tidyr")
library("tidyverse")
library("here")
library("sessioninfo")

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
spe_pseudo <- readRDS(here(file.path(data_dir, "postdrop_dataset_summed_k11.rds"))) #already dropped spatial coords and images
dim(spe_pseudo)##18019   160

#colnames(colData(spe_pseudo))
assays(spe_pseudo)

logcounts_pseudobulk <- cpm(calcNormFactors(spe_pseudo), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pseudo)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pseudo)$counts)
assays(spe_pseudo)$logcounts <- logcounts_pseudobulk

pca <- prcomp(t(assays(spe_pseudo)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(spe_pseudo)
metadata(spe_pseudo) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca)[seq_len(2)])
metadata(spe_pseudo)
pca_pseudo <- pca$x[, seq_len(2)]
colnames(pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_pseudo))))
reducedDims(spe_pseudo) <- list(PCA = pca_pseudo)

spe_pseudo$MitoRatio <- spe_pseudo$expr_chrM_ratio
levels(spe_pseudo$diagnosis) <- c("NTC", "ASD")
spe_pseudo$SpD <- spe_pseudo$layer

keep_cols <- c(
    "sample_id",
    "slide",
    "array",
    "round",
    "sample_processing",
    "diagnosis",
    "race",
    "sex",
    "age",
    "pmi",
    "BayesSpace_PCA_Harmony_k11",
    "SpD",
    "RIN",
    "nspots",
    "MitoRatio"
)

setdiff(keep_cols, colnames(colData(spe_pseudo)))


colData(spe_pseudo) <- colData(spe_pseudo)[, keep_cols]

data_dir <- here("processed-data", "07_iSEE_app")
saveRDS(spe_pseudo, file = here(data_dir, "spe_pseudobulk_iSEE.rds"))



