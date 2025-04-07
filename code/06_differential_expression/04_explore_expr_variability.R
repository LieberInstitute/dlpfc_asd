library("spatialLIBD")
library("SingleCellExperiment")
library("scater")
library("edgeR")
library("batchelor")
library("here")
library("purrr")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability", "test_probeset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

## Choose k
k <- as.numeric(
    #   Only one of these environment variables will be defined, so grab the
    #   defined one (handle SGE or SLURM)
    paste0(Sys.getenv("SLURM_ARRAY_TASK_ID"), Sys.getenv("SGE_TASK_ID"))
)
k=7
k_nice <- sprintf("%02d", k)
message("k:", k_nice)

## load spe data
spe_pseudo <-
    readRDS(
        file.path(
            data_dir,
            paste0("round_test_summed_k", k_nice, ".rds")
        )
    )

#spe_pseudo <- logNormCounts(spe_pseudo, size.factors = NULL)
assays(spe_pseudo)

logcounts_pseudobulk <- cpm(calcNormFactors(spe_pseudo), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pseudo)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pseudo)$counts)
assays(spe_pseudo)$logcounts <- logcounts_pseudobulk

problematic_samples <- c("Br2371", " Br5311", " Br6197", " Br5586", " Br5558", " Br8545")
spe_pseudo$sample_status <- ifelse(spe_pseudo$sample_id %in% problematic_samples, "Test", "Other")
spe_pseudo$sample_status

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
lot1 <- spe_pseudo[, spe_pseudo$Visium_Reagent == "lot_1"]
lot2 <- spe_pseudo[, spe_pseudo$Visium_Reagent == "lot_2"]
pca1 <- prcomp(t(assays(lot1)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(lot1)
metadata(lot1) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca1)[seq_len(20)])
metadata(lot1)
pca_lot1 <- pca1$x[, seq_len(20)]
colnames(pca_lot1) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_lot1))))
reducedDims(lot1) <- list(PCA = pca_lot1)

pca2 <- prcomp(t(assays(lot2)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(lot2)
metadata(lot2) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca2)[seq_len(20)])
metadata(lot2)
pca_lot2 <- pca2$x[, seq_len(20)]
colnames(pca_lot2) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_lot2))))
reducedDims(lot2) <- list(PCA = pca_lot2)

################################################################################
######                      multiBatchPCA()                              #######
################################################################################

## Approach 1
batch_labels <- spe_pseudo$Visium_Reagent
multibatch_pca <- multiBatchPCA(
    spe_pseudo,
    batch = batch_labels,
    preserve.single = TRUE,
    get.variance = TRUE,
    assay.type="logcounts"
)
str(multibatch_pca)
metadata(multibatch_pca)
### multibatch_pca has numbers, doesnt have % of variance explained
var_explained <- multibatch_pca@metadata$var.explained / sum(multibatch_pca@metadata$var.explained) * 100
metadata(spe_pseudo) <- list("PCA_var_explained" = var_explained[seq_len(20)])
metadata(spe_pseudo)
# Access the PCA result from listData (inside the SimpleList object)
multibatch_pca_result <- multibatch_pca@listData[[1]]
dim(multibatch_pca_result)
# Extract the top 20 PCs
multibatch_pca_pseudo <- multibatch_pca_result[, seq_len(20)]

# Set the column names for the PCs
colnames(multibatch_pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(multibatch_pca_pseudo))))
head(multibatch_pca_pseudo)

# Store the multiBatchPCA results
reducedDims(spe_pseudo) <- list(multiBatchPCA = multibatch_pca_pseudo)


## Approach 2
common_genes <- intersect(rownames(lot1), rownames(lot2))
lot1 <- lot1[common_genes, ]
lot2 <- lot2[common_genes, ]

# Run multiBatchPCA
multibatch_pca <- multiBatchPCA(
    lot1 = lot1,
    lot2 = lot2,
    preserve.single = TRUE,
    get.variance = TRUE,
    assay.type="logcounts"
)

# Check the structure of the PCA result
str(multibatch_pca)
# Access the PCA results from both lots
lot1_pca <- multibatch_pca$lot1
lot2_pca <- multibatch_pca$lot2

# Combine the PCA matrices for both lots (using cbind for columns)
multibatch_pca_pseudo <- rbind(lot1_pca, lot2_pca)

# Extract the top 20 PCs (ensure to keep the first 20 components from combined PCA result)
multibatch_pca_pseudo <- multibatch_pca_pseudo[, seq_len(20)]

# Set column names for the PCs
colnames(multibatch_pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(multibatch_pca_pseudo))))
head(multibatch_pca_pseudo)

# Store the combined PCA results in reducedDims
reducedDims(spe_pseudo) <- list(multiBatchPCA = multibatch_pca_pseudo)

# Calculate variance explained (as percentage)
var_explained <- multibatch_pca@metadata$var.explained / sum(multibatch_pca@metadata$var.explained) * 100
metadata(spe_pseudo) <- list("PCA_var_explained" = var_explained[seq_len(20)])

# Check the metadata
metadata(spe_pseudo)



## Compute some reduced dims
set.seed(20250304)
spe_pseudo <- scater::runMDS(spe_pseudo, ncomponents = 20)
spe_pseudo <- scater::runPCA(spe_pseudo, name = "runPCA")

## Adapted from https://github.com/LieberInstitute/Visium_SPG_AD/blob/6ef1a1225d3dcd115f6272711ab684d050711378/code/11_grey_matter_only/02_explore_expr_variability.R#L60-L101

vars <- c(
    "sample_id",
    "Visium_Reagent",
    "slide",
    "diagnosis",
    "BayesSpace",
    "round",
    "nspots",
    "expr_chrM_ratio",
    "age",
    "pmi"
)

library(Polychrome)
colors_bayesSpace <- Polychrome::palette36.colors(28)
names(colors_bayesSpace) <- levels(spe_pseudo$BayesSpace)

colors_visium_reagent <- c("lot_1" = "red", "lot_2" = "darkgreen")

## Plot PCs with different colors
## Each point here is a sample
pdf(file = file.path(plot_dir, paste0("lot2_PCA_plot_k",k_nice,".pdf")), width = 7, height = 7)
for (var in vars) {
    p <- plotPCA(
        lot2,
        #dimred = "multiBatchPCA",
        colour_by = var,
        ncomponents = 2, #12
        point_size = 5, #1,
        label_format = c("%s %02i", " (%i%%)"),
        percentVar = metadata(lot2)$PCA_var_explained
    )
    if (var == "BayesSpace") {
        p <- p + scale_color_manual("BayesSpace", values = colors_bayesSpace)
    }
    # if (var == "Visium_Reagent") {
    #     p <- p + scale_color_manual("Visium Reagent", values = colors_visium_reagent, aesthetics = "colour")
    # }
    print(p)
}
dev.off()


## Obtain percent of variance explained at the gene level
## using scater::getVarianceExplained()
vars <- getVarianceExplained(spe_pseudo,
    variables = vars
)

## Now visualize the percent of variance explained across all genes
pdf(file = file.path(plot_dir, paste0("test_probeset_spe_pseudo_gene_explanatory_vars_k",k_nice,".pdf")))
plotExplanatoryVariables(vars)
dev.off()

reducedDimNames(spe_pseudo)


# ====================================================================

# slurmjobs::job_single('04_explore_expr_variability', create_shell = TRUE, memory = '25G', command = "Rscript 04_explore_expr_variability.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
