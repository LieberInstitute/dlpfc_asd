# Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ae1cee8d2419ea09221bd8921c0356f1958f499a/code/12_voomLmFit/01_Clusterwise_voomLmFit.R#L56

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
data_dir <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "03d_voomLmFit", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
# data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset", "redefine_models") ## to compare with test_probeset DEGs

#### Load the data ####
sce_pb <- readRDS(here(file.path(input_dir, "final_dataset_summed_k11.rds"))) #already dropped spatial coords and images
dim(sce_pb)

colData(sce_pb)$BayesSpace <- as.character(colData(sce_pb)$BayesSpace)
colData(sce_pb)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(sce_pb)$BayesSpace))
table(sce_pb$BayesSpace)
clusters <- levels(sce_pb$BayesSpace)
names(clusters) <- clusters

############################################################
## coef diagnosisAutism:expr_chrM_ratio (i_vlmf); i_ prefix
## coef diagnosisAutism (vlmf) ; no prefix
#############################################################

# Helper: save filtered DEGs at given FDR threshold
save_deg_csv <- function(df, fdr, clus) {
    df_filt <- filter(df, adj.P.Val < fdr)
    if (nrow(df_filt) > 0) {
        out_path <- here(data_dir, sprintf("DEG_%s_FDR%s.csv", clus, fdr))
        write.csv(df_filt, out_path, row.names = FALSE)
    }
    return(df_filt)
}

message(Sys.time(), " - Loop voomlmFit by cluster")

lmf_summary_i <- map_dfr(clusters, function(clus) {
    dge <- sce_pb[, sce_pb$BayesSpace == clus]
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
        coef = "diagnosisAutism:expr_chrM_ratio ", number = Inf, adjust.method = "BH") |>
        mutate(cluster = clus, .before = 1) |>
        arrange(adj.P.Val)

    message("Done - Save data")
    saveRDS(v.swt.e.tt, file = here(data_dir, sprintf("i_voomLmFit_%s.rds", clus)))

    # Apply thresholds
     degs_list <- list(
         "0.05" = save_deg_csv(v.swt.e.tt, 0.05, clus),
         "0.1"  = save_deg_csv(v.swt.e.tt, 0.1, clus),
         "0.2"  = save_deg_csv(v.swt.e.tt, 0.2, clus)
     )

    return(tibble(
        cluster = clus,
        n_sig_0.05 = sum(v.swt.e.tt$adj.P.Val < 0.05),
        n_sig_0.1 = sum(v.swt.e.tt$adj.P.Val < 0.1),
        n_sig_0.2 = sum(v.swt.e.tt$adj.P.Val < 0.2)
    ))

})

write.csv(lmf_summary_i, file = here(data_dir, "i_vlmf_FDR_summary.csv"), row.names = FALSE)

## combine voomLMFit at fdr=0.05
combine_all_degs <- function(data_dir, fdr = 0.05) {
  # find all FDR-specific CSVs
    files <- list.files(data_dir, pattern = paste0("^i_DEG_L.*FDR", fdr, "\\.csv$"), full.names = TRUE)
    if (length(files) == 0) {
        message("No DEG files found for FDR ", fdr)
        return(invisible(NULL))
  }

    # read and combine all cluster CSVs
    combined <- dplyr::bind_rows(lapply(files, read.csv))

    # ensure Regulation column exists (if not already in files)
    if (!"Regulation" %in% names(combined)) {
        combined <- combined |>
            dplyr::mutate(
                Regulation = dplyr::case_when(
                    logFC > 0 ~ "Upregulated",
                    logFC < 0 ~ "Downregulated",
                    TRUE ~ "NoChange")
                )
    }

    # select relevant columns (and drop others)
    combined <- combined |>
        select(cluster, gene_name, adj.P.Val, logFC, Regulation, gene_id, AveExpr)
    combined <- rename(combined, BayesSpace_Domain = cluster) # rename colum
    # save combined file
    out_path <- file.path(data_dir, sprintf("i_DEG_combined_FDR%s.csv", fdr))
    write.csv(combined, out_path, row.names = FALSE)
    message("voomLMFit Combined file saved: ", out_path)

    return(combined)
}

combined_deg_0.05 <- combine_all_degs(data_dir, fdr = 0.05)

# find duplicates within each BayesSpace_Domain based on gene_name and gene_id
# repeated_genes <- combined_deg_0.05 |>
#     group_by(gene_id) |>
#     filter(n() > 1) |>
#     arrange(BayesSpace_Domain, gene_name)

# Keep only repeated genes
dup_long <- combined_deg_0.05 |>
    group_by(gene_id) |>
    filter(n() > 1) |>
    ungroup()

# Compute domain combos
combo <- dup_long |>
    distinct(gene_id, gene_name, BayesSpace_Domain) |>
    group_by(gene_id, gene_name) |>
    summarise(
        dom_set = paste(sort(unique(BayesSpace_Domain)), collapse = "_"),
        n_domains = n(),
        .groups = "drop"
    )

# Merge ordering info (silence many-to-many warning)
dup_long <- dup_long |>
    left_join(combo, by = c("gene_id", "gene_name"), relationship = "many-to-many")

# Pivot wider
dup_wide <- dup_long |>
    mutate(domain_index = BayesSpace_Domain) |>
    pivot_wider(
        names_from = domain_index,
        values_from = c(BayesSpace_Domain, adj.P.Val, logFC, Regulation, AveExpr)
  ) |> arrange(desc(n_domains), dom_set, gene_name) |>
    mutate(across(starts_with("BayesSpace_Domain"), ~ ifelse(is.na(.), "No", "Yes")))

# Save
write.csv(dup_wide, file.path(data_dir, "DEG_repeated_genes.csv"), row.names = FALSE)

## read Sp11D07 object from vooLmFit
# i_vlmf<- readRDS(here(data_dir,"i_voomLmFit_L5_4~Sp11D07.rds"))
i_vlmf_54<- readRDS(here(data_dir,"i_voomLmFit_L5_4~Sp11D07.rds"))
i_vlmf_4<- readRDS(here(data_dir,"i_voomLmFit_L4~Sp11D02.rds"))
i_vlmf_3<- readRDS(here(data_dir,"i_voomLmFit_L3~Sp11D11.rds"))

i_DEG_gene_sets <- list(
    i_vlmf_54 = i_vlmf_54 |> filter(adj.P.Val < 0.05) |> pull(gene_name),
    i_vlmf_4 = i_vlmf_4 |> filter(adj.P.Val < 0.05) |> pull(gene_name),
    i_vlmf_3 = i_vlmf_3 |> filter(adj.P.Val < 0.05) |> pull(gene_name)
)

p <- ggvenn(
    i_DEG_gene_sets,
    fill_alpha = 0.3,# default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 100, 100, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "L3_L4_L54_vlmf_deg_venn_fdr05.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)

i_DEG_gene_sets <- list(
    i_vlmf_54 = i_vlmf_54 |>
        filter(adj.P.Val < 0.05) |>
        mutate(Regulation = ifelse(logFC > 0, "Upregulated", ifelse(logFC < 0, "Downregulated", NA))) |>
        select(gene_name, Regulation),

    i_vlmf_4 = i_vlmf_4 |>
        filter(adj.P.Val < 0.05) |>
        mutate(Regulation = ifelse(logFC > 0, "Upregulated", ifelse(logFC < 0, "Downregulated", NA))) |>
        select(gene_name, Regulation),

    i_vlmf_3 = i_vlmf_3 |>
        filter(adj.P.Val < 0.05) |>
        mutate(Regulation = ifelse(logFC > 0, "Upregulated", ifelse(logFC < 0, "Downregulated", NA))) |>
        select(gene_name, Regulation)
)

# Extract Upregulated genes
gene_sets_up <- lapply(i_DEG_gene_sets, function(df) {
    df$gene_name[df$Regulation == "Upregulated"]
})

# Extract Downregulated genes
gene_sets_down <- lapply(i_DEG_gene_sets, function(df) {
    df$gene_name[df$Regulation == "Downregulated"]
})

p <- ggvenn(
    gene_sets_up,
    fill_alpha = 0.3,# default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 100, 100, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "L3_L4_L54_up_deg_venn_fdr05.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
