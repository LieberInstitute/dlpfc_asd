## Code adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/tree/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/05_spe_correct_cluster/01_preprocess_spe.R
# Aug, 2024 - Louise Huuki-Myers
# Add logcounts, model gene variance, and add reduced dimesions to post-QC visium data

library("SpatialExperiment")
library("here")
library("sessioninfo")
library("scran")
library("scater")
library("harmony")
library("BiocParallel")
library("purrr")
library("scry")
library("HDF5Array")

plot_dir <- here("plots", "04_spe_correct_cluster", "01_preprocess_spe")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "02_build_spe")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

spe <- readRDS(here("processed-data", "02_build_spe", "04_QC_spe.rds"))
dim(spe)
#[1] 18514 47637

class(counts(spe))
# [1] "dgCMatrix"
# attr(,"package")
# [1] "Matrix"

#### log counts ####

## quick cluster
message(Sys.time(), " - Running quickCluster()")
set.seed(20241101)
spe$scran_quick_cluster <- quickCluster(
    spe,
    BPPARAM = MulticoreParam(4),
    block = spe$sample_id,
    block.BPPARAM = MulticoreParam(4)
)

table(spe$scran_quick_cluster)

## compute size factors
message(Sys.time(), " - Run computeSumFactors()")

spe <- computeSumFactors(spe,
                         clusters = spe$scran_quick_cluster ,
                         BPPARAM = MulticoreParam(4)
)

message("summary sizeFactors")
summary(sizeFactors(spe))

# plot deconvolution size factor for each cell compared to the equivalent size factor derived from the library size
lib.sf <- librarySizeFactors(spe)

pdf(here(plot_dir, "sizeFactor.pdf"))

hist(log10(lib.sf), xlab="Log10[Size factor]", col='grey80')

plot(lib.sf, sizeFactors(spe), xlab="Library size factor",
     ylab="Deconvolution size factor", log='xy', pch=16,
     col=as.integer(factor(spe$sizeFactor)))
abline(a=0, b=1, col="red")

dev.off()

## log normalize counts
spe <- logNormCounts(spe)

#### HVGs ####
message(Sys.time(), " - Running modelGeneVar()")
# fit mean-variance relationship
dec <- modelGeneVar(spe,
    block = spe$sample_id,
    BPPARAM = MulticoreParam(4)
)
# DataFrame with 18514 rows and 7 columns
#                       mean     total      tech          bio      p.value
#                  <numeric> <numeric> <numeric>    <numeric>    <numeric>
# ENSG00000186092 0.00526372 0.0208538 0.0208229  0.000030832  4.79388e-01
# ENSG00000187634 0.01660304 0.0269654 0.0199678  0.006997664  7.07809e-38
# ENSG00000188976 0.44119989 0.3646583 0.3655025 -0.000844185  8.62397e-01
# ENSG00000187961 0.12406922 0.1214437 0.1256645 -0.004220806  3.99268e-01
# ENSG00000187583 0.00348306 0.0106207 0.0104768  0.000143919  8.68025e-05
# ...                    ...       ...       ...          ...          ...
# ENSG00000212907    4.67136  1.051403  0.950729    0.1006740  6.96051e-37
# ENSG00000198886    6.18212  0.717091  0.592099    0.1249919  1.20197e-14
# ENSG00000198786    2.22589  0.950654  0.820113    0.1305407 7.92188e-275
# ENSG00000198695    2.43129  0.908369  0.934282   -0.0259127  6.29708e-03
# ENSG00000198727    5.30777  0.887807  0.714606    0.1732006  4.48167e-45
#                          FDR
#                    <numeric>
# ENSG00000186092  1.00000e+00
# ENSG00000187634  7.99047e-36
# ENSG00000188976  1.00000e+00
# ENSG00000187961  9.14857e-01
# ENSG00000187583  6.62979e-04
# ...                      ...
# ENSG00000212907  7.76307e-35
# ENSG00000198886  3.49344e-13
# ENSG00000198786 2.44443e-271
# ENSG00000198695  3.09653e-02
# ENSG00000198727  6.58521e-43
                              


# visualize mean-variance relationship
fit <- metadata(dec)

## save
save(dec, file = here(data_dir, "modelGeneVar_data.Rdata"))

# pdf(here(plot_dir, "spe_mean_var_curve.pdf"))
# plot(fit$mean, fit$var, 
#      xlab = "mean of log-expression", ylab = "variance of log-expression")
# curve(fit$trend(x), col = "dodgerblue", add = TRUE, lwd = 2)
# dev.off()

pdf(
    file.path(plot_dir, "spe_modelGeneVar.pdf"),
    useDingbats = FALSE
)
mapply(function(block, blockname) {
    plot(
        block$mean,
        block$total,
        xlab = "Mean log-expression",
        ylab = "Variance",
        main = blockname
    )
    curve(metadata(block)$trend(x),
        col = "blue",
        add = TRUE
    )
}, dec$per.block, names(dec$per.block))
dev.off()


## Select top 10% and 20% HVGs
top.hvgs <- map(c(p1 = 0.1, p2 = 0.2), ~getTopHVGs(dec, prop = .x))
#  lengths(top.hvgs)
#   p1   p2 
# 1109 2219 

(top.hvgs.length <- map_int(top.hvgs, length))
save(top.hvgs, file = here(data_dir, "top_hvgs.Rdata"))

#### Reduced Dims ####
num_reduced_dims <- 50

# compute PCA
message(Sys.time(), " - Compute PCA")

## Run PCA with selected set of HVGs
walk2(top.hvgs[1:2], names(top.hvgs[1:2]), function(hvgs, hvg_name){
    
    message(Sys.time(), " - PCA ", hvg_name)
    spe <<- runPCA(spe, 
                   subset_row = hvgs,
                   ncomponents = num_reduced_dims,
                   name = paste0("PCA_", hvg_name))
    
})

reducedDimNames(spe)
#[1] "10x_pca"  "10x_tsne" "10x_umap" "PCA_p1"   "PCA_p2"  

message(Sys.time(), " - PCA plots")
pca_sample <- plotReducedDim(spe, dimred = "PCA_p1",
                             color_by = "sample_id") +
    theme_bw()
ggsave(pca_sample, filename = here(plot_dir, "PCA_sample.png"), width = 10)

precent_var <- map_dfr(names(top.hvgs), ~data.frame(hvg = .x,
                                                         PC = seq(ncol(reducedDim(spe, paste0("PCA_", .x)))),
                                                         precentVar = attr(reducedDim(spe, paste0("PCA_", .x)), "percentVar")))

## plot PCA elbow
pca_elbow <- ggplot(precent_var, aes(PC, precentVar, color = hvg)) +
    geom_line() +
    theme_bw()

ggsave(pca_elbow, filename = here(plot_dir, "PCA_elbow.png"))

# percent.var <- attr(reducedDim(spe, "PCA"), "percentVar")
# chosen.elbow <- PCAtools::findElbowPoint(percent.var)
# message("PCA elbow: ", chosen.elbow)

## TSNE & UMAP
message(Sys.time(), " - TSNE")
spe <-
    runTSNE(spe,
            dimred = "PCA_p1",
            name = "TSNE"
    )
Sys.time()

message(Sys.time(), " - UMAP")
spe <- runUMAP(spe, 
               dimred = "PCA_p1")
colnames(reducedDim(spe, "UMAP")) <- c("UMAP1", "UMAP2")
Sys.time()

#### Harmony Batch Correction ####

## Harmony uses the PCA slot - use 10% HVG PCA
reducedDim(spe, "PCA") <- reducedDim(spe, "PCA_p1")

message(Sys.time(), " - Harmony")
spe <- RunHarmony(spe, "sample_id")

## ADD UMAP + TSNE
message(Sys.time(), " - Harmony UMAP")
spe <- runUMAP(spe, dimred = "HARMONY", name = "UMAP.HARMONY")

colnames(reducedDim(spe, "UMAP.HARMONY")) <- c("UMAP1", "UMAP2")

message(Sys.time(), " - HARMONY TSNE")
spe <- runTSNE(spe,
               dimred = "HARMONY",
               name = "TSNE.HARMONY")

## Remove redundant PCA
reducedDim(spe, "PCA") <- NULL

#### Save data ####
message(Sys.time(), " - Saving HDF5 SPE")
saveHDF5SummarizedExperiment(
    spe,
    dir = here("processed-data", "04_spe_correct_cluster", "spe_postQC"),
    replace = TRUE
)

# slurmjobs::job_single('01_preprocess_spe', create_shell = TRUE, memory = '25G', command = "Rscript 01_preprocess_spe.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()