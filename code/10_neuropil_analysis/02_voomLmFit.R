library("spatialLIBD")
library("scater")
library("tidyr")
library("tidyverse")
library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")

#### Set up dirs ####
data_dir <- here("processed-data", "10_neuropil_analysis", "postdrop")


#### load pseudobulk objects ####
sce_pb <-readRDS(file = here(data_dir, sprintf("summed_k_neuropil.rds")))

clusters <- levels(sce_pb$layer)
names(clusters) <- clusters
message(Sys.time(), " - Loop voomlmFit by cluster")
save_deg_csv <- function(df, fdr, clus) {
    df_filt <- dplyr::filter(df, adj.P.Val < fdr)
    
    if (nrow(df_filt) > 0) {
        df_filt <- df_filt |>
            dplyr::mutate(
                Regulation = dplyr::case_when(
                    logFC > 0 ~ "Upregulated",
                    logFC < 0 ~ "Downregulated",
                    TRUE ~ "No change"
                )
            )
        
        out_path <- here(data_dir, sprintf("DEG_%s_FDR%s.csv", clus, fdr))
        write.csv(df_filt, out_path, row.names = FALSE)
    }
    
    return(df_filt)
}
clusters <- c("L1","L2", "L3", "L4", "L5a", "L5b", "L6")
lmf_summary_i <- map_dfr(clusters, function(clus) {
    dge <- sce_pb[, sce_pb$layer == clus]
    des <- model.matrix( ~ diagnosis * expr_chrM_ratio + nspots+ age + RIN, data = colData(dge))
    des <- as.data.frame(des)

    # filter low expression genes
    dge <- edgeR::calcNormFactors(dge)
    keep <- edgeR::filterByExpr.DGEList(dge, design = des)
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    dge <- edgeR::calcNormFactors(dge)

    message(Sys.time(),
        sprintf(" - voomLmFit - cluster: %s, ncol: %s, ngene: %i", clus,ncol(dge),
            nrow(dge$genes))) #default block=NULL

    ## run voomLmFit for the pseudobulked data, referring donor to duplicateCorrelation;
    ## using an adaptive span (number of genes, based on the number of genes in the dge) for smoothing the mean-variance trend
    v.swt <- voomLmFit(dge,design = des,adaptive.span = T,sample.weights = T, block = dge$sample_processing)

    v.swt.e <- eBayes(v.swt)

    ## run top table over coef diagnosisAutism and diagnosisAutism:expr_chrM_ratio (i_vlmf)
    v.swt.e.tt <- topTable(v.swt.e,
        coef = "diagnosisAutism:expr_chrM_ratio", number = Inf, adjust.method = "BH") |>
        mutate(cluster = clus, .before = 1) |>
        arrange(adj.P.Val)

    message("Done - Save data")
    #saveRDS(v.swt.e.tt, file = here(data_dir, sprintf("i_voomLmFit_%s.rds", clus)))

    # # Apply thresholds
     degs_list <- list(
         "0.05" = save_deg_csv(v.swt.e.tt, 0.05, clus)
     )

    return(tibble(
        cluster = clus,
        n_sig_0.05 = sum(v.swt.e.tt$adj.P.Val < 0.05),
        n_sig_0.1 = sum(v.swt.e.tt$adj.P.Val < 0.1),
        n_sig_0.2 = sum(v.swt.e.tt$adj.P.Val < 0.2),
        
        n_up_0.05 = sum(
        v.swt.e.tt$adj.P.Val < 0.05 &
        v.swt.e.tt$logFC > 0
    ),
        n_down_0.05 = sum(
        v.swt.e.tt$adj.P.Val < 0.05 &
        v.swt.e.tt$logFC < 0
    )
    ))

})
lmf_summary_i
#   cluster n_sig_0.05 n_sig_0.1 n_sig_0.2
#   <chr>        <int>     <int>     <int>
# 1 L2              37       111       432
# 2 L3               0         0         0
# 3 L4               0         0         0
# 4 L5a              0         0         1
# 5 L5b              0         0         0
# 6 L6               0         0         0


message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()