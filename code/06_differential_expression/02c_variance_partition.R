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
#library("lme4")
library("getopt")

input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "02_covariate_analysis", "post_drop")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "post_drop")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Import command-line parameters
scec <- matrix(
    c("spd", "s", "1", "character", "Name of SpD to test"),
    ncol = 5, byrow = TRUE
)
opt <- getopt(scec)
print(opt)

#### Load the data ####
spe_pb <- readRDS(here(input_dir,"QC_final_dataset_summed_k11.rds"))
colData(spe_pb)$BayesSpace <- as.character(colData(spe_pb)$BayesSpace)
colData(spe_pb)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe_pb)$BayesSpace))
stopifnot(opt$spd %in% levels(spe_pb$BayesSpace))
#opt <- list(spd = "Sp12D08")

spe_pb_full <- spe_pb
#spe_pb<- spe_pb_full
## subset
spe_pb <- spe_pb[,spe_pb$BayesSpace == opt$spd]
message(sprintf("Subset to %s - %i spots", opt$spd, nrow(spe_pb)))
# Create design matrix with interaction term
design <- model.matrix(
    ~ diagnosis * expr_chrM_ratio,
    data = as.data.frame(colData(spe_pb))
)
colData(spe_pb)$diagnosis_exprChrM_ratio <- with(colData(spe_pb),
    ifelse(diagnosis == "Autism", expr_chrM_ratio, 0)
)

# Scale covariates
spe_pb$expr_chrM_ratio <- scale(spe_pb$expr_chrM_ratio)
spe_pb$diagnosis_exprChrM_ratio <- scale(spe_pb$diagnosis_exprChrM_ratio)
# spe_pb$nspots <- scale(spe_pb$nspots)
spe_pb$sum_umi <- scale(spe_pb$sum_umi)
# spe_pb$age <- scale(spe_pb$age)
# spe_pb$pmi <- scale(spe_pb$pmi) ##scale all to avoid the rescaling error

# Extract phenotype data
pd <- as.data.frame(colData(spe_pb))

# Scale other numeric predictors
# pd$nspots <- scale(pd$nspots)
# pd$sum_umi <- scale(pd$sum_umi)
# pd$age <- scale(pd$age)
# pd$pmi <- scale(pd$pmi)
# pd$expr_chrM_ratio <- scale(pd$expr_chrM_ratio)
dim(spe_pb)
dim(pd)

# all(rownames(pd) %in% colnames(spe_pb))
# all(colnames(spe_pb) %in% rownames(pd))

### Assess correlation between variables formula####
message("Canonical Correlation domain-wise")
form <- ~ diagnosis * expr_chrM_ratio + sample_processing + nspots + age + RIN + sum_umi + slide + round

CCA <- canCorPairs(form, pd)
CCA

cca_dir <- here(plot_dir, "CCA_plots")
if (!dir.exists(cca_dir)) dir.create(cca_dir, recursive = TRUE)
pdf(here(cca_dir, sprintf("%s.pdf", opt$spd)))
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

message("Variance Partiton domain-wise")
assays(spe_pb)
message("add logcounts to prepare data for variance partition")
logcounts_pseudobulk <- cpm(calcNormFactors(spe_pb), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pb)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pb)$counts)
assays(spe_pb)$logcounts <- logcounts_pseudobulk

ncol(spe_pb) == nrow(pd) #[1] TRUE
colnames(spe_pb) <- rownames(pd)

#### Variance Partition ####
# adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/f0e09193752848f869fb138cd7faf0d8ef2cd02e/code/09_pseudoBulkDGE_Visium/02_VariancePartition_Visium.R#L55-L82
# pd$diagnosis <- factor(pd$diagnosis)

my_forms <- list(
    covars = ~ expr_chrM_ratio + (expr_chrM_ratio | diagnosis) + (1 | sample_processing)  + nspots +sum_umi,
    covars_i = ~ expr_chrM_ratio + (expr_chrM_ratio | diagnosis) + (1 | sample_processing) + nspots + age + RIN + sum_umi
)

args(variancePartition::fitExtractVarPartModel)
# lmer_model <- lmer((1|diagnosis) ~  expr_chrM_ratio + nspots + sum_umi + (1 | Visium_Reagent) + age + pmi, data = pd)
# summary(lmer_model)
# required_vars <- c("diagnosis", "expr_chrM_ratio", "Visium_Reagent", "slide", "round", "nspots", "age", "pmi", "sum_umi")
#
# # Create a clean version of the dataframe with only the needed columns
# pd_clean <- pd[, required_vars]
# sapply(pd_clean, class)
# spe_pb_clean <- spe_pb
# colData(spe_pb_clean) <- colData(spe_pb)[, required_vars]
# varPart <- fitExtractVarPartModel(exprObj = logcounts(spe_pb_clean), formula = covars, data = pd_clean)
# varPart_test <- fitExtractVarPartModel(logcounts(spe_pb), covars_i, pd)

vp_dir <- here(plot_dir, "variancePartition")
if (!dir.exists(vp_dir)) dir.create(vp_dir, recursive = TRUE)

outlier_dir <- here(data_dir, "varPart_outlier_genes")
if (!dir.exists(outlier_dir)) dir.create(outlier_dir, recursive = TRUE)
options(warnPartialMatchArgs = FALSE)
options(warn = 0)  # Show warnings normally, don't treat them as errors

target_covar <- "sample_processing" # for outlier genes
varPart_summary <- map2_dfr(my_forms, names(my_forms), function(formula, form_name){

    message(Sys.time(), " - VarPart: ", form_name)
    formula <- as.formula(formula)
    varPart <- fitExtractVarPartModel(logcounts(spe_pb), formula, pd)

    message("Extract outlier genes for target covariate")
    if (target_covar %in% colnames(varPart)) {
        x <- varPart[[target_covar]]
        stats <- boxplot.stats(x)
        outliers <- stats$out
        outlier_genes <- rownames(varPart)[x %in% outliers]

        outlier_df <- tibble(
            form = form_name,
            BayesSpace = opt$spd,
            covariate = target_covar,
            gene = outlier_genes,
            var_fraction = x[x %in% outliers]
        )

        outlier_file <- here(outlier_dir, sprintf("%s_%s_%s.csv",
                                               target_covar, form_name, opt$spd))
        write_csv(outlier_df, outlier_file)
    } else {
        message("Covariate ", target_covar, " not found in this model")
    }

    varPart_summary <- as.data.frame(apply(varPart, 2, summary)) |>
        rownames_to_column("metric") |>
        pivot_longer(!metric) |>
        mutate(form = form_name, BayesSpace = opt$spd)

    vp <- sortCols(varPart)

    # violin plot
    vp_violin <- plotVarPart(vp) + labs(title = opt$spd, subtitle = form_name)
    ggsave(vp_violin, filename = here(vp_dir, sprintf("violin_%s_%s.png", form_name, opt$spd)))

    return(varPart_summary)
})

write_csv(varPart_summary, file = here(data_dir, sprintf("varPartition_summary_%s.csv", opt$spd)))
errors <- attr(varPart_summary, "errors")
length(errors)
head(errors, 10)

##### plotExplanatoryVariables ###########
message("plot explanatory variables domain-wise") #also helpful for LA-LR models
#### getVarianceExplained ####
options(width = 400)
as.data.frame(colData(spe_pb))
pca <- prcomp(t(assays(spe_pb)$logcounts))
message(Sys.time(), " % of variance explained for the top 20 PCs:")
metadata(spe_pb)
metadata(spe_pb) <- list("PCA_var_explained" = jaffelab::getPcaVars(pca)[seq_len(16)])
metadata(spe_pb)
pca_pseudo <- pca$x[, seq_len(16)]
colnames(spe_pb) <- paste0("PC", sprintf("%02d", seq_len(ncol(spe_pb))))
reducedDims(spe_pb) <- list(PCA = pca_pseudo)

#
vars <- c("sample_id", "sample_processing", "diagnosis", "round", "slide",
    "nspots", "expr_chrM_ratio", "age", "RIN", "sum_umi", "diagnosis_exprChrM_ratio")
## Obtain percent of variance explained at the gene level
## using scater::getVarianceExplained()
vars <- getVarianceExplained(spe_pb,
    variables = vars
)

## Now visualize the percent of variance explained across all genes
plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability", "post_drop", "spe_pseudo_gene_explanatory_vars")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
pdf(file = file.path(plot_dir, paste0(opt$spd,".pdf")))
plotExplanatoryVariables(vars)
dev.off()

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

