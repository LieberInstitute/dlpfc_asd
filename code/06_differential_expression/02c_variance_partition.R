#### Set Up ####
library("spatialLIBD")
library("SingleCellExperiment")
library("pheatmap")
library("scater")
library("edgeR")
library("tidyverse")
library("ggpubr")
library("ggrepel")
library("here")
library("sessioninfo")
library("variancePartition")
library("getopt")

input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
data_dir <- here("processed-data", "06_differential_expression", "02_covariate_analysis", "test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "test_probeset")


# Import command-line parameters
scec <- matrix(
    c("spd", "s", "1", "character", "Name of SpD to test"),
    ncol = 5, byrow = TRUE
)
opt <- getopt(scec)
print(opt)

#### Load the data ####
spe_pb <- readRDS(here(input_dir,"test_probeset_summed_k12.rds"))
stopifnot(opt$spd %in% levels(spe_pb$BayesSpace))

## subset
spe_pb <- spe_pb[,spe_pb$BayesSpace == opt$spd]
message(sprintf("Subset to %s - %i spots", opt$spd, nrow(spe_pb)))

# Extract phenotype data
pd <- as.data.frame(colData(spe_pb))

# Scale covariates in pd
pd$expr_chrM_ratio <- scale(pd$expr_chrM_ratio)
pd$nspots <- scale(pd$nspots)
pd$sum_umi <- scale(pd$sum_umi)
pd$age <- scale(pd$age)
pd$pmi <- scale(pd$pmi)

#### Assess correlation between variables formula####
form <- ~ diagnosis + Visium_Reagent + round + slide + nspots + expr_chrM_ratio + age + pmi + sum_umi + diagnosis * expr_chrM_ratio

CCA <- canCorPairs(form, pd)
CCA
pdf(here(plot_dir, sprintf("CCA_%s.pdf", opt$spd)))
pheatmap(
    CCA,
    color = hcl.colors(50, "YlOrRd", rev = TRUE),
    fontsize = 8,
    border_color = "black",
    cellwidth = 15,  # use numbers not unit()
    cellheight = 15,  # same
    main = opt$spd
)

dev.off()

assays(spe_pb)
message("add logcounts to prepare data for variance partition")
logcounts_pseudobulk <- cpm(calcNormFactors(spe_pb), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pb)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pb)$counts)
assays(spe_pb)$logcounts <- logcounts_pseudobulk


#### Variance Partition ####
# adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/f0e09193752848f869fb138cd7faf0d8ef2cd02e/code/09_pseudoBulkDGE_Visium/02_VariancePartition_Visium.R#L55-L82

my_forms <- list(
    covars = ~ (1 | diagnosis) + (1 | Visium_Reagent) + expr_chrM_ratio + (1 | slide) + (1 | round) + nspots + sum_umi + age + pmi,
    covars_i = ~ diagnosis * expr_chrM_ratio + Visium_Reagent + slide + round + nspots + sum_umi + age + pmi
    # covars_i = ~ (1 | diagnosis:expr_chrM_ratio) + (1 | Visium_Reagent) + (1 | slide) + (1 | round) + nspots + sum_umi + age + pmi #breaks because expr_chrM_ratio is continuous
    # variancePartition expects: all categorical variables → either as fixed effects or all as random effects.
)


varPart_summary <- map2_dfr(my_forms, names(my_forms), function(form, form_name){

    message(Sys.time(), " - VarPart: ", form_name)
    varPart <- fitExtractVarPartModel(logcounts(spe_pb), form, pd)

    varPart_summary <- as.data.frame(apply(varPart, 2, summary)) |>
        rownames_to_column("metric") |>
        pivot_longer(!metric) |>
        mutate(form = form_name)

    vp <- sortCols(varPart)

    ## violin plot
    vp_violin <- plotVarPart(vp) + labs(title = opt$spd, subtitle = form_name)
    ggsave(vp_violin, filename = here(plot_dir, sprintf("VarPartition_violin_%s_%s.png", form_name, opt$spd)))

    return(varPart_summary)
})

write_csv(varPart_summary, file = here(data_dir, sprintf("varPartition_summary_%s.csv", opt$spd)))


##### plotExplanatoryVariables ###########

# #### getVarianceExplained ####
# options(width = 400)
# as.data.frame(colData(spe_pb))
# pca <- prcomp(t(assays(spe_pb)$logcounts))
# message(Sys.time(), " % of variance explained for the top 20 PCs:")
# metadata(spe_pb)
# metadata(spe_pb) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca)[seq_len(20)])
# metadata(spe_pb)
# pca_pseudo <- pca$x[, seq_len(16)]
# colnames(spe_pb) <- paste0("PC", sprintf("%02d", seq_len(ncol(spe_pb))))
# reducedDims(spe_pb) <- list(PCA = spe_pb)
#
# vars <- c("sample_id", "Visium_Reagent", "slide", "diagnosis",
#     "round", "nspots", "expr_chrM_ratio", "age", "pmi", "sum_umi")

# ## Obtain percent of variance explained at the gene level
# ## using scater::getVarianceExplained()
# vars <- getVarianceExplained(spe_pb,
#     variables = vars
# )

# ## Now visualize the percent of variance explained across all genes
# pdf(file = file.path(plot_dir, paste0(opt$spd,"_test_probeset_spe_pseudo_gene_explanatory_vars.pdf")))
# plotExplanatoryVariables(vars)
# dev.off()

# slurmjobs::job_single('02_VariancePartition_Visium', create_shell = TRUE, memory = '25G', command = "Rscript 02_VariancePartition_Visium.R")

# slurmjobs::job_loop(loops = list(spd = levels(spe_pb$SpD_syn)),
#                     name = "02_VariancePartition_Visium",
#                     create_shell = TRUE,
#                     create_script = FALSE)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
