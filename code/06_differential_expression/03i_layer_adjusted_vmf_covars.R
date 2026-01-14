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
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "03f_layer_adjusted", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
# plot_dir <- here("plots", "06_differential_expression", "03f_layer_adjusted", "final_dataset")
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
dim(spe_pseudo)  ##14177   176

#make DGE
dge_pseudo = DGEList(counts(spe_pseudo))
dge_pseudo <- calcNormFactors(dge_pseudo)

#group = interaction(spe_pseudo$condition, spe_pseudo$sex)
# here it would be a linear model in our case; all male samples.
###################################
####### only diagnosis ######
###################################
dx_mod <- model.matrix(
    ~ 0 + diagnosis + BayesSpace, 
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_processing)
corfit$consensus.correlation # 0.2505339;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_processing, correlation = corfit$consensus.correlation)
colnames(coef(fit))

contr <- makeContrasts(diagnosisAutism - diagnosisControl, levels = colnames(coef(fit)))
contr
fit2 <- contrasts.fit(fit, contr)
eb <- eBayes(fit2, trend = TRUE)
topTable(eb, number = 20)
res <- decideTests(eb)
summary(res)
#        diagnosisAutism - diagnosisControl
# Down                                  732
# NotSig                              13049
# Up                                    396

###################################
####### with expr_chrM_ratio ######
###################################
dx_mod <- model.matrix(
    ~ 0 + diagnosis + expr_chrM_ratio + BayesSpace, 
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_processing)
corfit$consensus.correlation # 0.3383887;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_processing, correlation = corfit$consensus.correlation)
colnames(coef(fit))

contr <- makeContrasts(diagnosisAutism - diagnosisControl, levels = colnames(coef(fit)))
contr
fit2 <- contrasts.fit(fit, contr)
eb <- eBayes(fit2, trend = TRUE)
topTable(eb, number = 20)
res <- decideTests(eb)
summary(res)
#        diagnosisAutism - diagnosisControl
# Down                                 1463
# NotSig                              11442
# Up                                   1272
domains <- unique(spe_pseudo$BayesSpace)


#LA model: this has BayesSpace as a covariate not as interaction term. so we get the DEGs only at the global level.


###################################
######### interaction term ########
###################################

dx_mod_i <- model.matrix(
  ~ 0 + diagnosis * expr_chrM_ratio + BayesSpace,
  colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod_i))

cat("\nvoom applied = TRUE\n")
y_i = voom(dge_pseudo, dx_mod_i, plot=F)
corfit_i <- duplicateCorrelation(y_i, block = colData(spe_pseudo)$sample_processing)
corfit_i$consensus.correlation # 0.3280154;  default is 0.75
fit_i <- lmFit(y_i, block = colData(spe_pseudo)$sample_processing, correlation = corfit_i$consensus.correlation)
colnames(coef(fit_i))

coef_names <- colnames(coef(fit_i))
coef_names
# build a contrast matrix that picks the interaction term
contr_int <- matrix(0, nrow = length(coef_names), ncol = 1,
                    dimnames = list(coef_names, "chrM_slope_diff_Autism_minus_Control"))
contr_int["diagnosisAutism:expr_chrM_ratio", "chrM_slope_diff_Autism_minus_Control"] <- 1
contr_int

#  fit contrast & eBayes
fit2_i <- contrasts.fit(fit_i, contr_int)
eb_int <- eBayes(fit2_i, trend = TRUE)

# top table
top_int <- topTable(eb_int, coef = "chrM_slope_diff_Autism_minus_Control", number = Inf, sort.by = "P")
top_int$gene_id <- rownames(top_int)
# Add gene names based on rownames
top_int$gene_name <- rowData(spe_pseudo)$gene_name[match(rownames(top_int),
                                                        rownames(spe_pseudo))]

# decideTests summary
dt_int <- decideTests(eb_int, method = "separate", adjust.method = "BH", p.value = 0.05)
summary(dt_int)

sig_genes <- rownames(dt_int)[dt_int[,1] != 0]
sig_genes

res_sig <- top_int[rownames(top_int) %in% sig_genes, ]
res_sig
# Add regulation column
res_sig$Regulation <- ifelse(res_sig$logFC > 0, "Upregulated",
                             ifelse(res_sig$logFC < 0, "Downregulated", "no_change"))
# reorder columns nicely
res_sig <- res_sig[, c("gene_id", "gene_name", "Regulation", "logFC", "P.Value", "adj.P.Val", "t", "AveExpr", "B")]

# Save
write.csv(res_sig, here(data_dir,"i_DE_interaction_chrM_slope_FDR0.05.csv"), row.names = FALSE)


