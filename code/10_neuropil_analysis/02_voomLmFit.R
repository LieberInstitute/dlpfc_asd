library("spatialLIBD")
library("scater")
library("tidyr")
library("tidyverse")
library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")
library("here")

#### Set up dirs ####
input_dir  <- here("processed-data", "10_neuropil_analysis", "01_pseudobulk")
data_dir <-  here("processed-data", "10_neuropil_analysis", "02_voomLmFit")

#### load pseudobulk objects ####
sce_pb <-readRDS(here(input_dir, "summed_k_neuropil.rds"))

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
clusters <- c("L1","L2", "L3", "L4", "L5", "L6")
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
    saveRDS(v.swt.e.tt, file = here(data_dir, sprintf("i_voomLmFit_%s.rds", clus)))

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
# # A tibble: 6 × 6
#   cluster n_sig_0.05 n_sig_0.1 n_sig_0.2 n_up_0.05 n_down_0.05
#   <chr>        <int>     <int>     <int>     <int>       <int>
# 1 L1               0         0         0         0           0
# 2 L2              31       110       351        20          11
# 3 L3               0         0       286         0           0
# 4 L4               0         0         0         0           0
# 5 L5               0         0         0         0           0
# 6 L6               0         0         0         0           0

#############################
##check overlap with iDEGs
#############################
neu_idegs <- read.csv(here(data_dir,"DEG_L2_FDR0.05.csv"))

neu_idegs |> count(cluster, Regulation)
#   cluster    Regulation  n
# 1      L2 Downregulated 11
# 2      L2   Upregulated 20

data_dir_LSIM_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "offset")
LSIM_layer3 <- read.csv(file = here(data_dir_LSIM_DEGs, "DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
LSIM_layer4 <- read.csv(file = here(data_dir_LSIM_DEGs, "DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
LSIM_layer5 <- read.csv(file = here(data_dir_LSIM_DEGs, "DEG_L5_FDR0.05.csv"), stringsAsFactors = FALSE)
LSIM_layer3$Regulation <- ifelse(LSIM_layer3$logFC < 0, "Downregulated", "Upregulated")
LSIM_layer4$Regulation <- ifelse(LSIM_layer4$logFC < 0, "Downregulated", "Upregulated")
LSIM_layer5$Regulation <- ifelse(LSIM_layer5$logFC < 0, "Downregulated", "Upregulated")
LSIM_all_layers <- dplyr::bind_rows(
  LSIM_layer3,
  LSIM_layer4,
  LSIM_layer5
)

colnames(LSIM_all_layers)


length(intersect(neu_idegs$gene_id, LSIM_all_layers$gene_id)) #26

overlap_df <- neu_idegs |>
    inner_join(LSIM_all_layers,
        by = "gene_id",
        suffix = c(".neuropil", ".lsim"))

overlap_df |>
    distinct(gene_id, gene_name.neuropil, cluster.neuropil, cluster.lsim) |>
    arrange(gene_name.neuropil)

overlap_summary <- overlap_df |>
    select(
        gene_id,
        gene_name = gene_name.neuropil,
        cluster_neuropil = cluster.neuropil,
        cluster_lsim = cluster.lsim,
        Regulation_neuropil = Regulation.neuropil,
        Regulation_lsim = Regulation.lsim,
        logFC_neuropil = logFC.neuropil,
        logFC_lsim = logFC.lsim,
        adj.P.Val_neuropil = adj.P.Val.neuropil,
        adj.P.Val_lsim = adj.P.Val.lsim
    ) ##45 total:

# sum(overlap_summary$Regulation_neuropil == overlap_summary$Regulation_lsim, na.rm = TRUE) ## all 45
overlap_summary |>
    mutate(match_status = case_when(
        is.na(Regulation_neuropil) | is.na(Regulation_lsim) ~ "NA",
        Regulation_neuropil == Regulation_lsim ~ "Match", 
        TRUE ~ "Mismatch"
  )) |>
  count(match_status)

overlap_df |>
    distinct(gene_id, cluster.neuropil, Regulation.neuropil) |>
    count(cluster.neuropil, Regulation.neuropil)

#   cluster.neuropil Regulation.neuropil  n
# 1          L2  Downregulated  7
# 2          L2    Upregulated 19


##save
write.csv(
    overlap_summary,
    file = file.path(data_dir, "overlap_neuropil_LSIM.csv"),
    row.names = FALSE
)



full_df <- neu_idegs |>
    select(
        gene_id,
        gene_name.neuropil = gene_name,
        cluster_neuropil = cluster,
        Regulation_neuropil = Regulation,
        logFC_neuropil = logFC,
        adj.P.Val_neuropil = adj.P.Val
    ) |>
    full_join(
        LSIM_all_layers |>
            select(
                gene_id,
                gene_name.lsim = gene_name,
                cluster_lsim = cluster,
                Regulation_lsim = Regulation,
                logFC_lsim = logFC,
                adj.P.Val_lsim = adj.P.Val
            ),
        by = "gene_id"
    )

full_df <- full_df |>
    mutate(
        Regulation_neuropil = trimws(as.character(Regulation_neuropil)),
        Regulation_lsim = trimws(as.character(Regulation_lsim)),
        
        match_status = case_when(
            is.na(Regulation_neuropil) & is.na(Regulation_lsim) ~ "NA_both_missing",
            is.na(Regulation_neuropil) ~ "Only_LSIM",
            is.na(Regulation_lsim) ~ "Only_NEUROPIL",
            Regulation_neuropil == Regulation_lsim ~ "Match",
            TRUE ~ "Mismatch"
        )
    )
full_df |> count(match_status)
# match_status    n
# 1         Match   45
# 2     Only_LSIM 2250
# 3 Only_NEUROPIL    5

write.csv(
    overlap_summary,
    file = file.path(data_dir, "overlap_neuropil_LSIM.csv"),
    row.names = FALSE
)

write.csv(
    full_df,
    file = file.path(data_dir, "neuropil_LSIM_degs_comparison_full.csv"),
    row.names = FALSE
)

message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()