library("spatialLIBD")
library("SingleCellExperiment")
library("scater")
library("edgeR")
library("batchelor")
library("here")
library("purrr")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

## Choose k
k <- as.numeric(
    #   Only one of these environment variables will be defined, so grab the
    #   defined one (handle SGE or SLURM)
    paste0(Sys.getenv("SLURM_ARRAY_TASK_ID"), Sys.getenv("SGE_TASK_ID"))
)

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
# ## For the spatialLIBD shiny app
# rowData(spe_pseudo)$gene_search <-
#     paste0(
#         rowData(spe_pseudo)$gene_name,
#         "; ",
#         rowData(spe_pseudo)$gene_id
#     )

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

pca <- prcomp(t(assays(spe_pseudo)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(spe_pseudo)
metadata(spe_pseudo) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca)[seq_len(20)])
metadata(spe_pseudo)
pca_pseudo <- pca$x[, seq_len(20)]
colnames(pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_pseudo))))
reducedDims(spe_pseudo) <- list(PCA = pca_pseudo)


### multiBatchPCA()
batch_labels <- spe_pseudo$Visium_Reagent
multiBatchPCA <- multiBatchPCA(
    spe_pseudo,
    batch = batch_labels,
    preserve.single = TRUE,
    get.variance = TRUE,
    assay.type="logcounts"
)
str(multiBatchPCA)
# Access the PCA result from listData (inside the SimpleList object)
multiBatchPCA_result <- multiBatchPCA@listData[[1]]
dim(multiBatchPCA_result)

# Extract the top 20 PCs
multi_pca_pseudo <- multiBatchPCA_result[, seq_len(20)]
# Set the column names for the PCs
colnames(multi_pca_pseudo) <- paste0("PC", sprintf("%02d", seq_len(ncol(multi_pca_pseudo))))
head(multi_pca_pseudo)

var_explained <- multiBatchPCA@metadata$var.explained / sum(multiBatchPCA@metadata$var.explained) * 100
metadata(spe_pseudo) <- list("PCA_var_explained" = var_explained[seq_len(20)])
metadata(spe_pseudo)
# Store the multiBatchPCA results
reducedDims(spe_pseudo) <- list(multiBatchPCA = multi_pca_pseudo)


## Compute some reduced dims
set.seed(20250304)
spe_pseudo <- scater::runMDS(spe_pseudo, ncomponents = 20)
spe_pseudo <- scater::runPCA(spe_pseudo, name = "runPCA")

## Adapted from https://github.com/LieberInstitute/Visium_SPG_AD/blob/6ef1a1225d3dcd115f6272711ab684d050711378/code/11_grey_matter_only/02_explore_expr_variability.R#L60-L101
## Define variables to use
var_test = "sample_status"
colors_sample_status <- c("lot_1" = "red", "lot_2" = "darkgreen")
pdf(file = file.path(plot_dir, paste0("round_spe_pseudo_pca_k", k_nice, "_problematic.pdf")), width = 14, height = 14)
for (var in var_test) {
    p <- plotPCA(
        spe_pseudo,
        colour_by = var,
        ncomponents = 6, #12
        point_size = 3, #1,
        label_format = c("%s %02i", " (%i%%)"),
        percentVar = metadata(spe_pseudo)$PCA_var_explained
    )

    # Apply different manual color scale
    if (var == "sample_status") {
        p <- p + scale_color_manual("Sample Status", values = colors_sample_status, aesthetics = "colour")
    }

    print(p)
}
dev.off()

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
#spe_pseudo$BayesSpace <- as.factor(spe_pseudo$BayesSpace)

## Plot PCs with different colors
## Each point here is a sample

pdf(file = file.path(plot_dir, paste0("multiBatchPCA_plot_k",k_nice,".pdf")), width = 14, height = 14)
for (var in vars) {
    p <- plotPCA(
        spe_pseudo,
        dimred = "multiBatchPCA",
        colour_by = var,
        ncomponents = 6, #12
        point_size = 3, #1,
        label_format = c("%s %02i", " (%i%%)"),
        percentVar = metadata(spe_pseudo)$PCA_var_explained
    )
    if (var == "BayesSpace") {
        p <- p + scale_color_manual("BayesSpace", values = colors_bayesSpace)
    }
    if (var == "Visium_Reagent") {
        p <- p + scale_color_manual("Sample Status", values = colors_sample_status, aesthetics = "colour")
    }

    print(p)
}
dev.off()


## Obtain percent of variance explained at the gene level
## using scater::getVarianceExplained()
vars <- getVarianceExplained(spe_pseudo,
    variables = vars
)

## Now visualize the percent of variance explained across all genes
pdf(file = file.path(plot_dir, paste0("round_spe_pseudo_gene_explanatory_vars_k",k_nice,".pdf")))
plotExplanatoryVariables(vars)
dev.off()

reducedDimNames(spe_pseudo)

# pdf(here(plot_dir, "Bayesspace_PCA_07.pdf"))
# p <- plotPCA(spe_pseudo, colour_by = "BayesSpace") +
#      scale_color_manual("BayesSpace", values = colors_bayesSpace)
# print(p)
# dev.off()

# pca_sample <- plotReducedDim(spe_pseudo, dimred = "runPCA",
#     color_by = "BayesSpace") +
#     theme_bw()
# ggsave(pca_sample, filename = here(plot_dir, paste0("PCA_BayesSpace_k", k_nice, ".png")), width = 10)

# ====================================================================

# slurmjobs::job_single('04_explore_expr_variability', create_shell = TRUE, memory = '25G', command = "Rscript 04_explore_expr_variability.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
