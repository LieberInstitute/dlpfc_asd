## Code adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/tree/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/05_spe_correct_cluster/01_preprocess_spe.R

## Add round variable to the QC'd spe object

library("SpatialExperiment")
library("here")
library("sessioninfo")
library("dplyr")
library("scran")
library("scater")
library("harmony")
library("BiocParallel")
library("purrr")
library("scry")
library("HDF5Array")

plot_dir <- here("plots", "04_spe_correct_cluster", "01_preprocess_spe", "final_dataset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "02_build_spe")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

spe <- readRDS(here("processed-data", "02_build_spe", "04_QC_spe", "final_dataset", "04_QC_final_spe.rds"))
message("Dimension of QC'd final dataset spe object is : ")
dim(spe)
#[1] 18514 47637

message("\nAdding round variable for final dataset: \n")
round1_ids <- c("Br8218", "Br5572", "Br2701", "Br2239", "Br8580")
round2_ids <- c("Br1204", "Br6279", "Br8469", "Br2708", "Br8007")
round3_ids <- c("Br2371", "Br5311") ## from lot2
round4_ids <- c("Br6197", "Br5586", "Br5558", "Br8545") ## from lot2

col_data <- as.data.frame(colData(spe))

col_data <- col_data |>
    mutate(round = case_when(
        sample_id %in% round1_ids ~ "round1",
        sample_id %in% round2_ids ~ "round2",
        sample_id %in% round3_ids ~ "round3",
        sample_id %in% round4_ids ~ "round4",
        TRUE ~ NA_character_  # Assign NA to unmatched sample_ids
  ))

colData(spe) <- DataFrame(col_data)
colnames(colData(spe))


#### log counts ####

## quick cluster
message(Sys.time(), " - Running quickCluster()")
set.seed(20241101) ##testing 2025/03/06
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

# visualize mean-variance relationship
fit <- metadata(dec)

## save
# save(dec, file = here(data_dir, "modelGeneVar_data.Rdata"))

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
message("length of top hvgs:")
lengths(top.hvgs)


(top.hvgs.length <- map_int(top.hvgs, length))
save(
    top.hvgs,
    file = here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "top_hvgs_final_dataset.Rdata"
    )
)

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

precent_var <- map_dfr(names(top.hvgs),
    ~ data.frame(
        hvg = .x,
        PC = seq(ncol(reducedDim(
            spe, paste0("PCA_", .x)
        ))),
        precentVar = attr(reducedDim(spe, paste0("PCA_", .x)), "percentVar")
    ))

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
    dir = here("processed-data", "04_spe_correct_cluster", "final_dataset", "spe_postQC"),
    replace = TRUE
)


# slurmjobs::job_single('01_preprocess_spe', create_shell = TRUE, memory = '25G', command = "Rscript 01_preprocess_spe.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
