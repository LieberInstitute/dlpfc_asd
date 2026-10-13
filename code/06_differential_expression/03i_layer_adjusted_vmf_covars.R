## Adapted from Jacqui's code:https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/07_dx_DE/01_layer-adjusted.r#L17
# Step 1: pseudobulk: https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/06_pseudobulk/Seurat/01_create_pseudobulk.r#L60
##### group = interaction(spe_pseudo$condition, spe_pseudo$sex) ###### https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/07_dx_DE/01_layer-adjusted.r#L35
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
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset")
data_dir <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars", "offset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)


#### Load the data ####
spe_pseudo <- readRDS(here(file.path(input_dir, "offset_summed_k09.rds"))) #already dropped spatial coords and images
dim(spe_pseudo)##18019   144

colData(spe_pseudo)$BayesSpace <- as.character(colData(spe_pseudo)$layer_anno)

table(spe_pseudo$BayesSpace)
# clusters <- levels(spe_pseudo$BayesSpace)
# names(clusters) <- clusters

## were are not using PC as covariate

#revised genes, recalculated on filtered samples
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group = spe_pseudo$BayesSpace)
spe_pseudo <- spe_pseudo[rowData(spe_pseudo)$high_expr_group_sample_id==T & rowData(spe_pseudo)$high_expr_group_cluster==T,]
message("dimenssions: revised genes, recalculated on filtered samples")
dim(spe_pseudo) ##14184  144

with(rowData(spe_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(spe_pseudo)[rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster]

spe_pseudo <- spe_pseudo[spe_keep.genes, ]
dim(spe_pseudo)  ##14184   144

##save LAM pseudobulk object for fetch_data()
vars <- colnames(colData(spe_pseudo))
drop_vars <- c(
    vars[grep("^10x_", vars)],
    "ManualAnnotation",
    "drop", "pmi", "brain_id",
    vars[grep("^scran_", vars)],
    vars[grep("^ss_", vars)],
    vars[grep("^edge_", vars)],
    vars[grep("^qc_", vars)],
    "local_outliers",
    "sizeFactor", "sum_gene",
    vars[grep("^key", vars)],
    vars[grep("^X10x_", vars)],
    vars[grep("^registration_", vars)],
    vars[grep("^array_", vars)],
    vars[grep("^num_nuclei_", vars)],
    paste0("BayesSpace_PCA_Harmony_k", sprintf("%02d", 2:28)[
        sprintf("%02d", 2:28) != "09"
    ])
)

colData(spe_pseudo) <- colData(spe_pseudo)[, !colnames(colData(spe_pseudo)) %in% drop_vars]
## add Ancestry
colnames(colData(spe_pseudo))[colnames(colData(spe_pseudo)) == "race"] <- "Ancestry"
spe_pseudo$Ancestry <- "EUA"
saveRDS(spe_pseudo, file = here(data_dir,"spe_pseudobulk_LAM.rds"))


# Add gene IDs and names safely
gene_map <- data.frame(
    gene_id = rownames(spe_pseudo),
    gene_name = rowData(spe_pseudo)$gene_name
)

#make DGE
dge_pseudo = DGEList(counts(spe_pseudo))
dge_pseudo <- calcNormFactors(dge_pseudo)

#group = interaction(spe_pseudo$condition, spe_pseudo$sex)
# here it would be a linear model in our case; all male samples.
###################################
####### only diagnosis ######
###################################
message("only diagnosis model")
dx_mod <- model.matrix(
    ~ 0 + diagnosis + BayesSpace +sample_processing+nspots+age+RIN,
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_id)
corfit$consensus.correlation # 0.2505339;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_id, correlation = corfit$consensus.correlation)
colnames(coef(fit))

contr <- makeContrasts(diagnosisAutism - diagnosisControl, levels = colnames(coef(fit)))
contr
fit2 <- contrasts.fit(fit, contr)
eb <- eBayes(fit2, trend = TRUE)
tt <- topTable(eb, number = Inf, sort.by = "none")
tt$gene_id <- rownames(tt)
tt <- merge(tt, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)
saveRDS(tt, file = here(data_dir, "tt_diagnosis_only.rds"))

topTable(eb, number = 20)
res <- decideTests(eb)
summary(res)
#        diagnosisAutism - diagnosisControl
# Down                                   59
# NotSig                              14084
# Up                                     41

top_int <- topTable(eb,
    coef = "diagnosisAutism - diagnosisControl",
    number = Inf,
    sort.by = "P")

top_int$gene_id <- rownames(top_int)
top_int <- merge(top_int, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)

# Filter significant genes directly using adj.P.Val
res_sig <- subset(top_int, adj.P.Val < 0.05)

# Add regulation column
res_sig$Regulation <- ifelse(
  res_sig$logFC > 0, "Upregulated",
  ifelse(res_sig$logFC < 0, "Downregulated", "no_change")
)

# Reorder columns
res_sig <- res_sig[, c(
  "gene_id", "gene_name", "Regulation", "logFC", "P.Value", "adj.P.Val",
  "t", "AveExpr", "B"
)]

# Save
write.csv(res_sig, here(data_dir,"Dx_only_FDR0.05.csv"), row.names = FALSE)

# ###################################
# ####### with expr_chrM_ratio ######
# ###################################
# message("diagnosis + expr_chrM_ratio model")
# dx_mod <- model.matrix(
#     ~ 0 + diagnosis + expr_chrM_ratio + BayesSpace +sample_processing+nspots+age+RIN,
#     colData(spe_pseudo)
# )
# stopifnot(is.fullrank(dx_mod))
# 
# cat("\nvoom applied = TRUE\n")
# y = voom(dge_pseudo, dx_mod, plot=F)
# corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_id)
# corfit$consensus.correlation # 0.3383887;  default is 0.75
# fit <- lmFit(y, block = colData(spe_pseudo)$sample_id, correlation = corfit$consensus.correlation)
# colnames(coef(fit))
# 
# contr <- makeContrasts(diagnosisAutism - diagnosisControl, levels = colnames(coef(fit)))
# contr
# fit2 <- contrasts.fit(fit, contr)
# eb <- eBayes(fit2, trend = TRUE)
# topTable(eb, number = 20)
# res <- decideTests(eb)
# summary(res)
# 
# top_int <- topTable(eb,
#     coef = "diagnosisAutism - diagnosisControl",
#     number = Inf,
#     sort.by = "P")
# top_int$gene_id <- rownames(top_int)
# top_int <- merge(top_int, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)
# 
# # Filter significant genes directly using adj.P.Val
# res_sig <- subset(top_int, adj.P.Val < 0.05)
# 
# # Add regulation column
# res_sig$Regulation <- ifelse(
#   res_sig$logFC > 0, "Upregulated",
#   ifelse(res_sig$logFC < 0, "Downregulated", "no_change")
# )
# 
# # Reorder columns
# res_sig <- res_sig[, c(
#   "gene_id", "gene_name", "Regulation", "logFC", "P.Value", "adj.P.Val",
#   "t", "AveExpr", "B"
# )]
# 
# # Save
# write.csv(res_sig, here(data_dir,"no_interaction_chrM_slope_FDR0.05.csv"), row.names = FALSE)
# domains <- unique(spe_pseudo$BayesSpace)
# 
# 
# # LA model: this has BayesSpace as a covariate not as interaction term.
# # so we get the DEGs only at the global level.
# 
# 
# ###################################
# ######### interaction term ########
# ###################################
# message("ineteraction model: slope difference")
# dx_mod_i <- model.matrix(
#   ~ 0 + diagnosis * expr_chrM_ratio + BayesSpace +sample_processing+nspots+age+RIN,
#   colData(spe_pseudo)
# )
# stopifnot(is.fullrank(dx_mod_i))
# 
# cat("\nvoom applied = TRUE\n")
# y_i = voom(dge_pseudo, dx_mod_i, plot=F)
# corfit_i <- duplicateCorrelation(y_i, block = colData(spe_pseudo)$sample_id)
# corfit_i$consensus.correlation # 0.3280154;  default is 0.75
# fit_i <- lmFit(y_i, block = colData(spe_pseudo)$sample_id, correlation = corfit_i$consensus.correlation)
# colnames(coef(fit_i))
# 
# coef_names <- colnames(coef(fit_i))
# coef_names
# # build a contrast matrix that picks the interaction term
# contr_int <- matrix(0, nrow = length(coef_names), ncol = 1,
#                     dimnames = list(coef_names, "chrM_slope_diff_Autism_minus_Control"))
# contr_int["diagnosisAutism:expr_chrM_ratio", "chrM_slope_diff_Autism_minus_Control"] <- 1
# contr_int
# 
# #  fit contrast & eBayes
# fit2_i <- contrasts.fit(fit_i, contr_int)
# eb_int <- eBayes(fit2_i, trend = TRUE)
# res_int <- decideTests(eb_int)
# summary(res_int)
# # top table
# top_int <- topTable(eb_int,
#     coef = "chrM_slope_diff_Autism_minus_Control",
#     number = Inf,
#     sort.by = "P")
# top_int$gene_id <- rownames(top_int)
# top_int <- merge(top_int, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)
# 
# # Filter significant genes directly using adj.P.Val
# res_sig <- subset(top_int, adj.P.Val < 0.05)
# 
# # Add regulation column
# res_sig$Regulation <- ifelse(
#   res_sig$logFC > 0, "Upregulated",
#   ifelse(res_sig$logFC < 0, "Downregulated", "no_change")
# )
# 
# # Reorder columns
# res_sig <- res_sig[, c(
#   "gene_id", "gene_name", "Regulation", "logFC", "P.Value", "adj.P.Val",
#   "t", "AveExpr", "B"
# )]
# 
# # Save
# write.csv(res_sig, here(data_dir,"i_DE_interaction_chrM_slope_FDR0.05.csv"), row.names = FALSE)


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
