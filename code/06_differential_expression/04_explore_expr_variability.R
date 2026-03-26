## This script makes plots to explore gene expression variablity plots at
#whole sce level. not domain wise

library("spatialLIBD")
library("SingleCellExperiment")
library("scater")
library("edgeR")
library("batchelor")
library("here")
library("purrr")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability", "post_drop")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# ## Choose k
# k <- as.numeric(
#     #   Only one of these environment variables will be defined, so grab the
#     #   defined one (handle SGE or SLURM)
#     paste0(Sys.getenv("SLURM_ARRAY_TASK_ID"), Sys.getenv("SGE_TASK_ID"))
# )
k=11
k_nice <- sprintf("%02d", k)
message("k:", k_nice)

## load spe data
spe_pseudo <-
    readRDS(
        file.path(
            data_dir,
            paste0("postdrop_dataset_summed_k", k_nice, ".rds")
        )
    )

#spe_pseudo <- logNormCounts(spe_pseudo, size.factors = NULL)
assays(spe_pseudo)

logcounts_pseudobulk <- cpm(calcNormFactors(spe_pseudo), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pseudo)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pseudo)$counts)
assays(spe_pseudo)$logcounts <- logcounts_pseudobulk


## Adapted from https://github.com/LieberInstitute/Visium_SPG_AD/blob/6ef1a1225d3dcd115f6272711ab684d050711378/code/11_grey_matter_only/01_create_pseudobulk_data.R#L138-L156
## Explore the resulting data
options(width = 400)
as.data.frame(colData(spe_pseudo))

################################################################################
######                           PCA plots                               #######
################################################################################

## PCA Approach 1
pca <- prcomp(t(assays(spe_pseudo)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(spe_pseudo)
metadata(spe_pseudo) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca)[seq_len(20)])
metadata(spe_pseudo)
pca_pseudo <- pca$x[, seq_len(20)]
colnames(pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_pseudo))))
reducedDims(spe_pseudo) <- list(PCA = pca_pseudo)

## PCA Approach 2
batch_1 <- spe_pseudo[, spe_pseudo$sample_processing == "batch_1"]
batch_2 <- spe_pseudo[, spe_pseudo$sample_processing == "batch_2"]
pca1 <- prcomp(t(assays(batch_1)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(batch_1)
metadata(batch_1) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca1)[seq_len(20)])
metadata(batch_1)
pca_batch_1 <- pca1$x[, seq_len(20)]
colnames(pca_batch_1) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_batch_1))))
reducedDims(batch_1) <- list(PCA = pca_batch_1)

pca2 <- prcomp(t(assays(batch_2)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(batch_2)
metadata(batch_2) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca2)[seq_len(20)])
metadata(batch_2)
pca_batch_2 <- pca2$x[, seq_len(20)]
colnames(pca_batch_2) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_batch_2))))
reducedDims(batch_2) <- list(PCA = pca_batch_2)

################################################################################
######                      multiBatchPCA()                              #######
################################################################################

# ## Approach 1
# batch_labels <- spe_pseudo$Visium_Reagent
# multibatch_pca <- multiBatchPCA(
#     spe_pseudo,
#     batch = batch_labels,
#     preserve.single = TRUE,
#     get.variance = TRUE,
#     assay.type="logcounts"
# )
# str(multibatch_pca)
# metadata(multibatch_pca)
# ### multibatch_pca has numbers, doesnt have % of variance explained
# var_explained <- multibatch_pca@metadata$var.explained / sum(multibatch_pca@metadata$var.explained) * 100
# metadata(spe_pseudo) <- list("PCA_var_explained" = var_explained[seq_len(20)])
# metadata(spe_pseudo)
# # Access the PCA result from listData (inside the SimpleList object)
# multibatch_pca_result <- multibatch_pca@listData[[1]]
# dim(multibatch_pca_result)
# # Extract the top 20 PCs
# multibatch_pca_pseudo <- multibatch_pca_result[, seq_len(20)]
#
# # Set the column names for the PCs
# colnames(multibatch_pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(multibatch_pca_pseudo))))
# head(multibatch_pca_pseudo)
#
# # Store the multiBatchPCA results
# reducedDims(spe_pseudo) <- list(multiBatchPCA = multibatch_pca_pseudo)
#
#
# ## Approach 2
# common_genes <- intersect(rownames(lot1), rownames(lot2))
# lot1 <- lot1[common_genes, ]
# lot2 <- lot2[common_genes, ]
#
# # Run multiBatchPCA
# multibatch_pca <- multiBatchPCA(
#     lot1 = lot1,
#     lot2 = lot2,
#     preserve.single = TRUE,
#     get.variance = TRUE,
#     assay.type="logcounts"
# )
#
# # Check the structure of the PCA result
# str(multibatch_pca)
# # Access the PCA results from both lots
# lot1_pca <- multibatch_pca$lot1
# lot2_pca <- multibatch_pca$lot2
#
# # Combine the PCA matrices for both lots (using cbind for columns)
# multibatch_pca_pseudo <- rbind(lot1_pca, lot2_pca)
#
# # Extract the top 20 PCs (ensure to keep the first 20 components from combined PCA result)
# multibatch_pca_pseudo <- multibatch_pca_pseudo[, seq_len(20)]
#
# # Set column names for the PCs
# colnames(multibatch_pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(multibatch_pca_pseudo))))
# head(multibatch_pca_pseudo)
#
# # Store the combined PCA results in reducedDims
# reducedDims(spe_pseudo) <- list(multiBatchPCA = multibatch_pca_pseudo)
#
# # Calculate variance explained (as percentage)
# var_explained <- multibatch_pca@metadata$var.explained / sum(multibatch_pca@metadata$var.explained) * 100
# metadata(spe_pseudo) <- list("PCA_var_explained" = var_explained[seq_len(20)])
#
# # Check the metadata
metadata(spe_pseudo)


## Compute some reduced dims
set.seed(20250304)
spe_pseudo <- scater::runMDS(spe_pseudo, ncomponents = 20)
spe_pseudo <- scater::runPCA(spe_pseudo, name = "runPCA")

## Adapted from https://github.com/LieberInstitute/Visium_SPG_AD/blob/6ef1a1225d3dcd115f6272711ab684d050711378/code/11_grey_matter_only/02_explore_expr_variability.R#L60-L101
spe_pseudo$diagnosis_num <- ifelse(spe_pseudo$diagnosis == "Control", 0, 1)
# Now create interaction
spe_pseudo$diag_expr_interact <- spe_pseudo$diagnosis_num * spe_pseudo$expr_chrM_ratio
 #interaction(pb_data$diagnosis, pb_data$expr_chrM_ratio)

covars <- c(
    "sample_id",
    "sample_processing",
    "slide",
    "diagnosis",
    "layer_anno",
    "RIN",
    "round",
    "nspots",
    #"diag_expr_interact",
    "expr_chrM_ratio",
    "age",
    "sum_umi"
)

library("Polychrome")
## add layer names
domain_to_layer <- c(
  "Sp11D04" = "Vasc",
  "Sp11D08" = "L1",
  "Sp11D09" = "L2",
  "Sp11D11" = "L3",
  "Sp11D02" = "L4",
  "Sp11D07" = "L5a",
  "Sp11D06" = "L5b",
  "Sp11D10" = "L6",
  "Sp11D05" = "SWM",
  "Sp11D03" = "DWM"
)
## define color palette
all_domains <- paste0("Sp11D", sprintf("%02d", 1:11))

levels_var <- levels(spe_pseudo$BayesSpace_PCA_Harmony_k11)
spd_cols_full <- Polychrome::palette36.colors(length(levels_var))
names(spd_cols_full) <- levels_var

# Fixed palette
col_spd <- spd_cols_full[names(domain_to_layer)]
names(col_spd) <- domain_to_layer

col_spd

## Plot PCs with different colors
## Each point here is a sample
pdf(file = file.path(plot_dir, paste0("PCA_plot_k",k_nice,"_PC10.pdf")), width = 10, height = 10)
for (var in covars) {
    p <- plotPCA(
        spe_pseudo,#batch_2,
        #dimred = "multiBatchPCA",
        colour_by = var,
        ncomponents = 10, #2,
        point_size = 1, #2,
        label_format = c("%s %02i", " (%i%%)"),
        percentVar = metadata(spe_pseudo)$PCA_var_explained
    )
    if (var == "layer_anno") {
        p <- p + scale_color_manual(name = "Layer", values = col_spd)
    }
    p <- p + theme( axis.title = element_text(size = 16),
          axis.text = element_blank(),           # remove numbers
          axis.ticks = element_blank() )          # remove tick marks)
    print(p)
}
dev.off()

pdf(file = file.path(plot_dir, paste0("PCA_Layer_PC2.pdf")), width = 4, height = 3)
percentVar <- metadata(spe_pseudo)$PCA_var_explained
p_layer <- plotPCA(
    spe_pseudo,
    colour_by = "layer_anno",
    ncomponents = 2
)  +scale_color_manual(name = "Layer", values = col_spd)
# change point shape
p_layer$layers[[1]]$aes_params$shape <- 16
p_layer$layers[[1]]$aes_params$size <- 3
p_layer$layers[[1]]$aes_params$alpha <- 0.7

p_layer <- p_layer+
    labs(
    x = paste0("PC1 (", round(percentVar[1],1), "%)"),
    y = paste0("PC2 (", round(percentVar[2],1), "%)")
)+ theme(
    axis.title = element_text(size = 18),
    axis.text = element_blank(),# remove numbers
    axis.ticks = element_blank(), # remove tick marks
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 14)
)

print(p_layer)
dev.off()

## Obtain percent of variance explained at the gene level
## using scater::getVarianceExplained()
vars <- getVarianceExplained(spe_pseudo,
    variables = covars
)
colMeans(vars)[c("age", "RIN")]
sort(colMeans(vars), decreasing = TRUE)
## Now visualize the percent of variance explained across all genes
pdf(file = file.path(plot_dir, paste0("spe_pseudo_gene_explanatory_vars_k",k_nice,".pdf")))
plotExplanatoryVariables(vars)
dev.off()

pdf(file = file.path(plot_dir, paste0("spe_pseudo_varPart_20PCs_k",k_nice,".pdf")))
plotExplanatoryPCs(vars, npcs_to_plot = 20) + scale_y_continuous()
dev.off()

reducedDimNames(spe_pseudo)

spe_pseudo_full <- spe_pseudo #dim: 18019 176

##filter data ##
#filter by expression before recalculating norm counts
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group = spe_pseudo$SpD_11)

with(rowData(spe_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(spe_pseudo)[rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster]

spe_pseudo <- spe_pseudo[spe_keep.genes, ]
dim(spe_pseudo) #14177   176

logcounts_pseudobulk <- cpm(calcNormFactors(spe_pseudo), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pseudo)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pseudo)$counts)
assays(spe_pseudo)$logcounts <- logcounts_pseudobulk
pca <- prcomp(t(assays(spe_pseudo)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(spe_pseudo)
metadata(spe_pseudo) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca)[seq_len(20)])
metadata(spe_pseudo)
pca_pseudo <- pca$x[, seq_len(20)]
colnames(pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_pseudo))))
reducedDims(spe_pseudo) <- list(PCA = pca_pseudo)
spe_pseudo <- scater::runMDS(spe_pseudo, ncomponents = 20)
spe_pseudo <- scater::runPCA(spe_pseudo, name = "runPCA")
spe_pseudo$diagnosis_num <- ifelse(spe_pseudo$diagnosis == "Control", 0, 1)
spe_pseudo$diag_expr_interact <- spe_pseudo$diagnosis_num * spe_pseudo$expr_chrM_ratio
vars_filtered <- getVarianceExplained(spe_pseudo,
    variables = covars
) ##reassign vars
pdf(file = file.path(plot_dir, paste0("filtered_spe_pseudo_varPart_PCs10_k",k_nice,".pdf")))
plotExplanatoryPCs(vars_filtered, npcs_to_plot = 20) + scale_y_continuous()
dev.off()

###
# Select the PCs
pcs_to_plot <- paste0("PC", sprintf("%02d", 1:10))
var.m <- getExplanatoryPCs(spe_pseudo, dimred="PCA", variables= covars)
head(var.m)

# Prepare data frame for plotting
tmp_all <- do.call(rbind, lapply(pcs_to_plot, function(pc) {
  df <- data.frame(
    PC = pc,
    variance = var.m[pc, ],
    variable = colnames(var.m)
  )
  df
}))

# Set factor levels by variance within each PC
tmp_all$variable_f <- factor(tmp_all$variable, levels=unique(tmp_all$variable[order(tmp_all$variance)]))

# Plot
p1 <- ggplot(tmp_all, aes(y=variable_f, x=variance, fill=variable)) +
  geom_bar(stat="identity", position="stack") +
  #scale_fill_manual(values=exp.vars.colors, guide="none") +
  facet_wrap(vars(PC), ncol=5) +  # One column per PC
  labs(x="Variance explained", y="Experimental variables", title="Variance explained by experimental variables in PC1–PC10") +
  theme_minimal() +
  theme(
    plot.margin = margin(.5,1,.5,.5, "cm"),
    axis.text.x = element_text(size=8),
    panel.spacing = unit(.5, "cm")
  )

# Save plot
ggsave(file=here(plot_dir, "filterd_PC1_to_PC10_variance.pdf"),
       p1, bg="white", width=12, height=5)


# ====================================================================

# slurmjobs::job_single('04_explore_expr_variability', create_shell = TRUE, memory = '25G', command = "Rscript 04_explore_expr_variability.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
