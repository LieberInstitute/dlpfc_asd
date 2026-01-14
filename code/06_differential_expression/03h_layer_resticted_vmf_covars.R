# Manisha Barse, December 2025

#### Load Libraries ######
library("SpatialExperiment")
library("SingleCellExperiment")
library("tidyverse")
library("scuttle")
library("edgeR")
library("here")
library("sessioninfo")


#### Set up directories ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "03f_layer_restricted", "final_dataset", "blockby-sample_id_other_covars")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
# plot_dir <- here("plots", "06_differential_expression", "03f_layer_restricted", "final_dataset")
# if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
spe_pseudo <- readRDS(here(file.path(input_dir, "final_dataset_summed_k11.rds"))) #already dropped spatial coords and images
dim(spe_pseudo)##18019   176

colData(spe_pseudo)$BayesSpace <- as.character(colData(spe_pseudo)$BayesSpace)
colData(spe_pseudo)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe_pseudo)$BayesSpace))
spe_pseudo$BayesSpace <- gsub("~", "_", spe_pseudo$BayesSpace) #syntactically valid names
table(spe_pseudo$BayesSpace)
# clusters <- levels(spe_pseudo$BayesSpace)
# names(clusters) <- clusters

## were are not using PC as covariate

#revised genes, recalculated on filtered samples
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group = spe_pseudo$BayesSpace)
spe_pseudo <- spe_pseudo[rowData(spe_pseudo)$high_expr_group_sample_id==T & rowData(spe_pseudo)$high_expr_group_cluster==T,]
dim(spe_pseudo) ##14177   176

with(rowData(spe_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(spe_pseudo)[rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster]

spe_pseudo <- spe_pseudo[spe_keep.genes, ]
dim(spe_pseudo) #[1] 14177   176
#make DGE
dge_pseudo = DGEList(counts(spe_pseudo))
dge_pseudo <- calcNormFactors(dge_pseudo)

dx = spe_pseudo$diagnosis
clus = spe_pseudo$BayesSpace
group = interaction(dx, clus)
table(group) # 22 combinations

#group = interaction(spe_pseudo$condition, spe_pseudo$sex)
# here it would be a linear model in our case; all male samples.

###############################################
#######  LR Dx*SpD model ######
###############################################
dx_mod_dx_spd <- model.matrix(
    ~ 0 + group +sample_processing+nspots+age+RIN, 
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod_dx_spd))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod_dx_spd, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_id)
corfit$consensus.correlation # 0.4099235;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_id, correlation = corfit$consensus.correlation)
colnames(coef(fit))

domains <- unique(spe_pseudo$BayesSpace)
#domains <- unique(clus)
contrasts <- sapply(domains, function(dom) {
    paste0("groupAutism.", dom, " - groupControl.", dom)
})
# > colnames(coef(fit))
#  [1] "groupControl.L1_Sp11D01"   "groupAutism.L1_Sp11D01"   
#  [3] "groupControl.L1_Sp11D04"   "groupAutism.L1_Sp11D04"   
contr_mtx <- makeContrasts(contrasts = contrasts, levels = colnames(coef(fit)))
fit2 <- contrasts.fit(fit, contr_mtx)
eb <- eBayes(fit2, trend=TRUE)

deg_list_dx_spd <- lapply(1:length(domains), function(i) topTable(eb, coef = i, number = Inf))
names(deg_list_dx_spd) <- domains
# Use FDR < 0.05
lapply(deg_list_dx_spd, function(df) sum(df$adj.P.Val < 0.05))

# thresholds 
thresholds <- c(0.05, 0.1, 0.2)

# loop over domains and thresholds
sig_counts <- lapply(domains, function(dom) {
    df <- deg_list_dx_spd[[dom]]
    sapply(thresholds, function(p) sum(df$adj.P.Val < p))
})

# convert to a data frame for easy viewing
sig_counts_df_dx_spd <- do.call(rbind, sig_counts)
colnames(sig_counts_df_dx_spd) <- paste0("FDR<", thresholds)
rownames(sig_counts_df_dx_spd) <- domains
sig_counts_df_dx_spd
#              FDR<0.05 FDR<0.1 FDR<0.2
# L1_Sp11D01       3598    4698    6194
# L1_Sp11D04        942    1417    2292
# L1_Sp11D08        172     345     706
# L2_Sp11D09          1       1       6
# L3_Sp11D11          0       5      10
# L4_Sp11D02          0       7       9
# L5_4_Sp11D07        0       6      19
# L5_Sp11D06          2       2      17
# L6_Sp11D10          3      10      34
# WM_Sp11D03        132     294     595
# WM_Sp11D05         47     111     247

###############################################
#######  LR Dx*SpD+ expr_chrM_ratio model ######
###############################################
dx_mod <- model.matrix(
    ~ 0 + group + expr_chrM_ratio+ sample_processing+nspots+age+RIN, 
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_id)
corfit$consensus.correlation # 0.4485574;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_id, correlation = corfit$consensus.correlation)
colnames(coef(fit))

domains <- unique(spe_pseudo$BayesSpace)
#domains <- unique(clus)
contrasts <- sapply(domains, function(dom) {
    paste0("groupAutism.", dom, " - groupControl.", dom)
})
# > colnames(coef(fit))
#  [1] "groupControl.L1_Sp11D01"   "groupAutism.L1_Sp11D01"   
#  [3] "groupControl.L1_Sp11D04"   "groupAutism.L1_Sp11D04"   
contr_mtx <- makeContrasts(contrasts = contrasts, levels = colnames(coef(fit)))
fit2 <- contrasts.fit(fit, contr_mtx)
eb <- eBayes(fit2, trend=TRUE)

deg_list <- lapply(1:length(domains), function(i) topTable(eb, coef = i, number = Inf))
names(deg_list) <- domains
# Use FDR < 0.05
lapply(deg_list, function(df) sum(df$adj.P.Val < 0.05))

# thresholds 
thresholds <- c(0.05, 0.1, 0.2)

# loop over domains and thresholds
sig_counts <- lapply(domains, function(dom) {
    df <- deg_list[[dom]]
    sapply(thresholds, function(p) sum(df$adj.P.Val < p))
})

# convert to a data frame for easy viewing
sig_counts_df <- do.call(rbind, sig_counts)
colnames(sig_counts_df) <- paste0("FDR<", thresholds)
rownames(sig_counts_df) <- domains
sig_counts_df



###############################################
#######  LR Dx*SpD*expr_chrM_ratio model ######
###############################################
## R code way of writing Dx*SpD*expr_chrM_ratio is equivalent to Dx*SpD + Dx*SpD:expr_chrM_ratio to avoid losing relevant colum when model.matrix() tries to make a full rank matrix
dx_mod_i <- model.matrix(
    ~ 0 + group + group:expr_chrM_ratio + sample_processing+nspots+age+RIN, 
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod_i))

cat("\nvoom applied = TRUE\n")
y_i = voom(dge_pseudo, dx_mod_i, plot=F)
corfit_i <- duplicateCorrelation(y_i, block = colData(spe_pseudo)$sample_id)
corfit_i$consensus.correlation # 0.419029;  default is 0.75
fit_i <- lmFit(y_i, block = colData(spe_pseudo)$sample_id, correlation = corfit_i$consensus.correlation)
colnames(coef(fit_i))

# Interaction with expr_chrM_ratio
# contr_inter <- sapply(domains, function(dom) {
#   paste0("groupAutism.", dom, ":expr_chrM_ratio - groupControl.", dom, ":expr_chrM_ratio")
# }) ##

# contr_mtx <- makeContrasts(contrasts = contr_inter, levels = colnames(coef(fit_i))) 
# error with syntactically valid names

rename_fit_columns <- function(fit, new_names) {
    # coefficients
    colnames(fit$coefficients) <- new_names
    
    # stdev.unscaled
    if (!is.null(fit$stdev.unscaled)) {
        colnames(fit$stdev.unscaled) <- new_names
    }
    
    # cov.coefficients
    if (!is.null(fit$cov.coefficients)) {
        colnames(fit$cov.coefficients) <- new_names
        rownames(fit$cov.coefficients) <- new_names
    }
    
    # design matrix
    if (!is.null(fit$design)) {
        colnames(fit$design) <- new_names
    }
    
    fit
}
orig_names <- colnames(coef(fit_i))
clean_names <- make.names(orig_names)

fit_i <- rename_fit_columns(fit_i, clean_names)
colnames(coef(fit_i))

contr_inter <- sapply(domains, function(dom) {
  paste0("groupAutism.", dom, ".expr_chrM_ratio - groupControl.", dom, ".expr_chrM_ratio")
 })

contr_mtx_i <- makeContrasts(contrasts = contr_inter, levels = colnames(coef(fit_i)))
fit2_i <- contrasts.fit(fit_i, contr_mtx_i)
eb_i   <- eBayes(fit2_i, trend = TRUE)
deg_list_interaction <- lapply(seq_along(contr_inter), function(k) {
    topTable(eb_i, coef = k, number = Inf)
})
names(deg_list_interaction) <- domains
thresholds <- c(0.05, 0.1, 0.2)

sig_counts_i <- lapply(deg_list_interaction, function(df) {
    sapply(thresholds, function(p) sum(df$adj.P.Val < p))
})

sig_counts_df_i <- do.call(rbind, sig_counts_i)
colnames(sig_counts_df_i) <- paste0("FDR<", thresholds)
sig_counts_df_i
#              FDR<0.05 FDR<0.1 FDR<0.2
# L1_Sp11D01         23      46     233
# L1_Sp11D04          0       0       0
# L1_Sp11D08          0       0       0
# L2_Sp11D09         16     299    1556
# L3_Sp11D11         13     532    2172
# L4_Sp11D02          0       0      35
# L5_4_Sp11D07        0       0       2
# L5_Sp11D06          1       1       3
# L6_Sp11D10          1       1       1
# WM_Sp11D03          0      21      48
# WM_Sp11D05          0       0       0

# deg_L5_4_Sp11D07 <- deg_list_interaction$L5_4_Sp11D07
# deg_L5_4_Sp11D07_FDR05 <- subset(deg_L5_4_Sp11D07$adj.P.Val < 0.05)
domain <- "L4_Sp11D02"

# Get the DEG table for this domain
deg_domain <- deg_list_interaction[[domain]]

# Subset to significant DEGs (FDR < 0.05)
deg_domain_sig <- subset(deg_domain, adj.P.Val < 0.05)

# get just the gene names
sig_genes <- rownames(deg_domain_sig)

# # inspect
# head(deg_domain_sig)
# sig_genes

#########################################################
########### summary counts and DEG names #############
#########################################################
# vector of gene_id in same order as rows of deg tables
gene_ids <- rownames(rowData(spe_pseudo))

# map gene names (matching on gene_id)
gene_name_map <- rowData(spe_pseudo)$gene_name
names(gene_name_map) <- gene_ids

process_domain_deg <- function(df) {

    # gene_id from rownames of topTable result
    df$gene_id <- rownames(df)

    # add gene_name
    df$gene_name <- gene_name_map[df$gene_id]

    # add Regulation based on logFC
    df$Regulation <- ifelse(
        df$logFC > 0,  "Upregulated",
        ifelse(df$logFC < 0, "Downregulated", "NoChange")
    )

    # reorder columns
    df <- df[, c("gene_id", "gene_name", "Regulation",
                 "logFC", "P.Value", "adj.P.Val", "t", "AveExpr", "B")]

    df
}

process_and_save_deg_list <- function(
    deg_list,
    folder_name,
    threshold,
    thr_label, # use label for threshold
    process_fun = process_domain_deg
) {
    # Build full path relative to data_dir    
    out_dir <- here(data_dir, folder_name)
    # Create output folder if it doesn't exist
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

    # Process each domain
    processed_list <- lapply(names(deg_list), function(dom) {

        df <- process_fun(deg_list[[dom]])

        # Filter using FDR threshold
        df_sig <- subset(df, adj.P.Val < threshold)

        if (nrow(df_sig) == 0) {
            message("Skipping ", dom, " (no DEGs at FDR < ", threshold, ")")
            return(NULL)
        }

        # Save CSV
        out_file <- file.path(
            out_dir,
            paste0("DEGs_", dom, "_FDR", thr_label, ".csv")
        )

        write.csv(df_sig, out_file, row.names = FALSE)

        return(df_sig)
    })

    names(processed_list) <- names(deg_list)
    return(processed_list)
}

deg_list_interaction_processed <- process_and_save_deg_list(
    deg_list = deg_list_interaction,
    folder_name = "interaction_with_MTratio",
    threshold = 0.05,
    thr_label = "05"
)

deg_list_noninteraction_processed <- process_and_save_deg_list(
    deg_list = deg_list,
    folder_name = "no_interaction_with_MTratio",
    threshold = 0.05,
    thr_label = "05"
)

deg_list_dx_spd_processed <- process_and_save_deg_list(
    deg_list = deg_list_dx_spd,
    folder_name = "dx_spd_only",
    threshold = 0.05,
    thr_label = "05"
)
############
summarize_and_save_deg_list <- function(
    deg_list,
    output_csv,
    model_label,
    thresholds = c(0.05, 0.1, 0.2)
) {

    domains <- names(deg_list)

    deg_summary <- lapply(domains, function(dom) {
        df <- deg_list[[dom]]

        # total DEGs for each threshold
        total_counts <- sapply(thresholds, function(p) sum(df$adj.P.Val < p))

        # Up / Down for each threshold
        up_counts <- sapply(thresholds, function(p) sum(df$adj.P.Val < p & df$logFC > 0))
        down_counts <- sapply(thresholds, function(p) sum(df$adj.P.Val < p & df$logFC < 0))

        # Build row
        row <- data.frame(
            Model = model_label,
            Domain = dom
        )

        for (i in seq_along(thresholds)) {
            thr <- thresholds[i]
            row[[paste0("Total_FDR_", thr)]] <- total_counts[i]
            row[[paste0("Up_FDR_", thr)]]    <- up_counts[i]
            row[[paste0("Down_FDR_", thr)]]  <- down_counts[i]
        }

        row
    })

    summary_df <- do.call(rbind, deg_summary)
    rownames(summary_df) <- NULL

    # Save CSV
    write.csv(summary_df, output_csv, row.names = FALSE)

    return(summary_df)
}

combine_deg_summaries <- function(summary_list, output_csv) {

    # rbind all summary tables
    combined_df <- do.call(rbind, summary_list)

    # Save CSV
    write.csv(combined_df, output_csv, row.names = FALSE)

    return(combined_df)
}
summary_interaction <- summarize_and_save_deg_list(
    deg_list_interaction,
    output_csv = file.path(data_dir,"summary_interaction.csv"),
    model_label = "Dx.SpD.expr_chrM_ratio slope difference"
)

summary_no_inter <- summarize_and_save_deg_list(
    deg_list,
    output_csv = file.path(data_dir,"summary_no_interaction.csv"),
    model_label = "Dx difference (ASD.SpD - Ctr.SpD) with expr_chrM_ratio" 
)

summary_dx_spd <- summarize_and_save_deg_list(
    deg_list_dx_spd,
    output_csv = file.path(data_dir,"summary_diagnosis_only.csv"),
    model_label = "Dx difference (ASD.SpD - Ctr.SpD) only" 
)

combined_summary <- combine_deg_summaries(
    list(deg_list_dx_spd, summary_no_inter, summary_interaction),
    output_csv = file.path(data_dir,"combined_summary.csv")
)


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()