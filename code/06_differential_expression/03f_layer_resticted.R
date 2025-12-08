## Adapted from Jacqui's code:https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/07_dx_DE/01_layer-adjusted.r#L17
# Step 1: pseudobulk: https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/06_pseudobulk/Seurat/01_create_pseudobulk.r#L60
## Goes with default values
#spe_pseudo <- aggregateAcrossCells(spe, ids=colData(spe)[,c("sample_id","seurat_pc20")], statistics="sum", store.number="nspots", use.assay.type="counts")
## using my pseudobulked object for final dataset using aggregateAcrossCells()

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
data_dir <- here("processed-data", "06_differential_expression", "03f_layer_restricted", "final_dataset")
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
dx_mod <- model.matrix(
  ~ 0 + group + expr_chrM_ratio + sample_processing,
  colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_id)
corfit$consensus.correlation # 0.4060602;  default is 0.75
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






#########################################
##helper function : https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/07_dx_DE/custom_functions.r#L18-L55
# groupContrasts <- function(.fit_results, .comparisons, add_covar = NULL, return_contrasts = FALSE) {
#   coef_names <- colnames(coef(.fit_results))
#   cont_mtx <- matrix(
#     0,
#     nrow = length(coef_names),
#     ncol = length(.comparisons),
#     dimnames = list(coef_names, .comparisons)
#   )
# 
#   for (i in .comparisons) {
#     if (grepl("_groupAutism\\.", i)) {
#       parts <- strsplit(i, "_groupAutism\\.")[[1]]
#       left_name <- parts[1]                     # groupControl.DOMAIN
#       right_name <- paste0("groupAutism.", parts[2])  # groupAutism.DOMAIN
# 
#       if (!(left_name %in% coef_names)) warning(paste("Left coefficient not found:", left_name))
#       else cont_mtx[left_name, i] <- -1
# 
#       if (!(right_name %in% coef_names)) warning(paste("Right coefficient not found:", right_name))
#       else cont_mtx[right_name, i] <- 1
# 
#     } else if (grepl("\\.", i)) {
#       # simple dot contrast e.g., "Autism.Control"
#       dx_refer <- unlist(strsplit(i, "\\."))[[1]]
#       dx_compare <- unlist(strsplit(i, "\\."))[[2]]
# 
#       if (!(dx_refer %in% coef_names)) warning(paste("Reference coefficient not found:", dx_refer))
#       else cont_mtx[dx_refer, i] <- -1
# 
#       if (!(dx_compare %in% coef_names)) warning(paste("Comparison coefficient not found:", dx_compare))
#       else cont_mtx[dx_compare, i] <- 1
# 
#     } else {
#       stop("Comparison string not recognized: ", i)
#     }
# 
#     # Add covariates
#     if (!is.null(add_covar)) {
#       for (cov in add_covar) {
#         if (cov %in% coef_names) cont_mtx[cov, i] <- 1
#         else warning(paste("Covariate not found in coefficients:", cov))
#       }
#     }
#   }
# 
#   zero_cols <- which(apply(cont_mtx, 2, function(x) all(x == 0)))
#   if (length(zero_cols) > 0) {
#     warning("Some contrast columns are all zeros! Check comparison names: ",
#             paste(colnames(cont_mtx)[zero_cols], collapse = ", "))
#   }
# 
#   if (return_contrasts) return(cont_mtx)
#   contrasts.fit(.fit_results, cont_mtx)
# }
# 
# 
# domains <- unique(spe_pseudo$BayesSpace)
# # comparisons <- c("groupControl.groupAutism")
# # names(comparisons) <- domains
# comparisons_full <- paste0("groupControl.", domains, "_groupAutism.", domains)
# names(comparisons_full) <- domains
# 
# eb <- eBayes(
#   groupContrasts(fit, comparisons_full, add_covar = c("expr_chrM_ratio","sample_processingbatch_2")),
#   trend = TRUE
# )
# 
# 
# getTopTable <- function(eBayes_results, .coef) {
#   t1 <- topTable(eBayes_results, coef = .coef, number = Inf, sort.by = "P")
#   t1$coef <- .coef
#   t1$gene_id <- rownames(t1)
# 
#   if ("gene_name" %in% colnames(rowData(spe_pseudo))) {
#     t1$gene_name <- rowData(spe_pseudo)[rownames(t1), "gene_name"]
#   } else {
#     t1$gene_name <- NA
#   }
# 
#   rownames(t1) <- NULL
#   return(t1)
# }
# 
# #
# # out <- getTopTable(eb, .coef = "groupControl.groupAutism", coef_name = "Autism_vs_Control")
# 
# ######### TODO #######
# clusTopTable <- function(.eBayes_results, cluster = NA, add_covar = NULL) {
#   coef_names <- colnames(coef(.eBayes_results))
# 
#   # Remove covariates
#   if (!is.null(add_covar)) coef_names <- setdiff(coef_names, add_covar)
# 
#   # Keep only coefficients for this cluster
#   if (!is.na(cluster)) {
#     pattern <- paste0("\\.", cluster, "$")
#     coef_names <- grep(pattern, coef_names, value = TRUE)
#   }
# 
#   resList <- lapply(coef_names, function(coef_name) {
#     t1 <- getTopTable(.eBayes_results, .coef = coef_name)
# 
#     # Parse group1 and group2 robustly
#     if (grepl("_group", coef_name)) {
#       # Split exactly on "_group" followed by anything (matches your contrast names)
#       split_pos <- regexpr("_group", coef_name)
#       left <- substr(coef_name, 1, split_pos - 1)
#       right <- substr(coef_name, split_pos + 1, nchar(coef_name))
# 
#       # Extract group names before first dot
#       t1$group1 <- sub("\\..*", "", left)
#       t1$group2 <- sub("\\..*", "", right)
#     } else {
#       t1$group1 <- NA
#       t1$group2 <- NA
#     }
# 
#     # Extract cluster from coefficient (after the last dot)
#     last_dot <- max(unlist(gregexpr("\\.", coef_name)))
#     t1$cluster <- substr(coef_name, last_dot + 1, nchar(coef_name))
# 
#     return(t1)
#   })
# 
#   # Combine all contrasts for this cluster
#   tmp <- do.call(rbind, resList)
#   return(tmp)
# }
# 
# names(domains) <- domains
# 
# clus.resList <- lapply(names(domains), function(x) {
#   clusTopTable(
#     eb,
#     cluster = x,
#     add_covar = c("expr_chrM_ratio","sample_processingbatch_2")
#   )
# })
# 
# out_all <- do.call(rbind, clus.resList)
# head(out_all)
# degs <- subset(out_all, adj.P.Val < 0.05)
# library(dplyr)
# 
# sig_degs <- degs |>
#   filter(adj.P.Val < 0.05, abs(logFC) > 2)
# 
# # Count per cluster
# deg_summary <- sig_degs |>
#   group_by(cluster) |>
#   summarize(
#     n_up = sum(logFC > 0),
#     n_down = sum(logFC < 0),
#     n_total = n(),
#     .groups = "drop"
#   )
# 
# deg_summary

