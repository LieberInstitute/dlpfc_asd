# Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ae1cee8d2419ea09221bd8921c0356f1958f499a/code/12_voomLmFit/01_Clusterwise_voomLmFit.R#L56

library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")
library("data.table")
library("tidyverse")
library("here")
library("sessioninfo")


#### Set up directories ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
data_dir <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### Load the data ####
sce_pb <- readRDS(here(file.path(input_dir, "test_probeset_summed_k12.rds"))) #already dropped spatial coords and images
dim(sce_pb)
table(sce_pb$BayesSpace)

clusters <- levels(sce_pb$BayesSpace)
names(clusters) <- clusters

message(Sys.time(), " - Loop voomlmFit by cluster")

lmf_summary <- map_dfr(clusters, function(clus){

    dge <- sce_pb[,sce_pb$BayesSpace == clus]

    des <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + nspots + age, data = colData(dge))
    des <- as.data.frame(des)

    # filter low expression genes
    dge <- edgeR::calcNormFactors(dge)
    keep <- edgeR::filterByExpr.DGEList(dge,design=des)
    dge <- dge[keep,,keep.lib.sizes=FALSE]
    dge <- edgeR::calcNormFactors(dge)

    message(Sys.time(), sprintf(" - voomLmFit - cluster: %s, ncol: %s, ngene: %i", clus, ncol(dge), nrow(dge$genes))) #default block=NULL

    # make these more readable
    # colnames(des) <- gsub(colnames(des),pattern="_syn",replacement="_")

    ## run voomLmFit for the pseudobulked data, referring donor to duplicateCorrelation;
    ## using an adaptive span (number of genes, based on the number of genes in the dge) for smoothing the mean-variance trend
    v.swt <- voomLmFit(dge,design = des,adaptive.span = T,sample.weights = T)

    v.swt.e <- eBayes(v.swt)

    ## run top table over contrasts
    v.swt.e.tt <- topTable(v.swt.e,coef = "diagnosisAutism", number=Inf, adjust.method = "BH") |>
                                 mutate( cluster = clus,.before = 1) |>
                                 arrange(adj.P.Val)

    message("Done - Save data")
    saveRDS(v.swt.e.tt, file = here(data_dir, sprintf("voomLmFit_%s.rds", clus)))
    return(tibble(
        cluster = clus,
        n_sig_0.05 = sum(v.swt.e.tt$adj.P.Val < 0.05),
        n_sig_0.1 = sum(v.swt.e.tt$adj.P.Val < 0.1),
        n_sig_0.2 = sum(v.swt.e.tt$adj.P.Val < 0.2)
    ))

})

write.csv(lmf_summary, file = here(data_dir, "vlmf_FDR_summary.csv"), row.names = FALSE)


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
