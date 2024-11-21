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
#[1] 18514 47563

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

spe <- logNormCounts(spe)

#### HVGs ####
message(Sys.time(), " - Running modelGeneVar()")
# fit mean-variance relationship
dec <- modelGeneVar(spe,
    block = spe$sample_id,
    BPPARAM = MulticoreParam(4)
)
# DataFrame with 18514 rows and 6 columns
#                       mean      total       tech         bio      p.value
#                  <numeric>  <numeric>  <numeric>   <numeric>    <numeric>
# ENSG00000186092 0.00500740 0.01973508 0.00536594  0.01436914 4.52722e-107
# ENSG00000187634 0.01606862 0.02622956 0.01719146  0.00903810  8.20063e-06
# ENSG00000188976 0.41838310 0.38891512 0.41126540 -0.02235028  6.71992e-01
# ENSG00000187961 0.11725961 0.11651059 0.12343584 -0.00692525  6.77183e-01
# ENSG00000187583 0.00329492 0.00991857 0.00353172  0.00638685  5.27086e-50
# ...                    ...        ...        ...         ...          ...
# ENSG00000212907    4.48289    2.14799    2.59718   -0.449197  9.21842e-01
# ENSG00000198886    6.04141    2.77142    2.54698    0.224443  2.35069e-01
# ENSG00000198786    2.14923    4.35599    1.68263    2.673364  4.58239e-39
# ENSG00000198695    2.33134    3.46537    1.80795    1.657422  2.87298e-14
# ENSG00000198727    5.14315    2.89835    2.66662    0.231731  2.38155e-01
#                          FDR
#                    <numeric>
# ENSG00000186092 4.99803e-106
# ENSG00000187634  2.96247e-05
# ENSG00000188976  7.55500e-01
# ENSG00000187961  7.55500e-01
# ENSG00000187583  3.03246e-49
# ...                      ...
# ENSG00000212907  9.22938e-01
# ENSG00000198886  4.74275e-01
# ENSG00000198786  2.44985e-38
# ENSG00000198695  1.24074e-13
# ENSG00000198727  4.78653e-01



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
# 1261 2523 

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