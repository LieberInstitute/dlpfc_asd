library("spatialLIBD")
library("HDF5Array")
library("Matrix")
library("tidyverse")
library("here")
library("readxl")
library("sessioninfo")

## local data
#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))
message("Column names in spe:")
colnames(colData(spe))

ncol(spe)
dim(spe) # 18019 65631

## age single digit after decimal
#spe$age <- round(spe$age, 1) #"rounds to nearest even"
library(janitor)
spe$age <- round_half_up(spe$age, 1)


## add Ancestry
spe$Ancestry <- "EUA"

## Drop images we don't really use in the app
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),
]

lobstr::obj_size(spe) #180.98 MB

#### Convert Assays to sparseMatrix for portability ####
assayNames(spe)
message(Sys.time(), " - Convert Assays")
logcounts(spe) <- as(logcounts(spe), "sparseMatrix")
counts(spe) <- as(counts(spe), "sparseMatrix")

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$sample_processing <- ifelse(spe$sample_id %in% problematic_samples, "batch_2", "batch_1")

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

## add layer names
domain_to_layer <- c(
    "Sp09D09" = "Vasc",
    "Sp09D04" = "L1",
    "Sp09D03" = "L2",
    "Sp09D08" = "L3",
    "Sp09D07" = "L4",
    "Sp09D05" = "L5",
    "Sp09D02" = "L6",
    "Sp09D01" = "SWM",
    "Sp09D06" = "DWM"
)


spe$SpD <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k09)]

spe$SpD <- factor(spe$SpD,
    levels = c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM"))
levels(spe$SpD)
domain_levels <- c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM","DWM")

## add domain colors colum for the spatialLIBD app
SpD_colors <- c("#B00068", "#3283FE", "#5A5156", "#16FF32", "#FE00FA", "#FEAF16", "#E4E1E3", "#F6222E", "#1CFFCE")
names(SpD_colors) <- domain_levels

spe$SpD_colors <- SpD_colors[as.character(spe$SpD)]
table(spe$SpD, spe$SpD_colors)

# ## also, add laye_SpD annotation
# domain_labels <- c(
#   "Vasc~SpD04",
#  # "L1~SpD01",
#   "L1~SpD08",
#   "L2~SpD09",
#   "L3~SpD11",
#   "L4~SpD02",
#   "L5a~SpD07",
#   "L5b~SpD06",
#   "L6~SpD10",
#   "SWM~SpD05",
#   "DWM~SpD03"
# )
#
# spe$SpD_anno <-
#     factor(spe$SpD, #levels = domain_order,
#         labels = domain_labels)
# levels(spe$SpD_anno)

## keep 10x UMAP **check
# reducedDimNames(spe)
# # [1] "10x_pca"  "10x_tsne" "10x_umap" "PCA_p1"   "PCA_p2"   "TSNE"     "UMAP"     "HARMONY"
# reducedDims(spe)$`10x_pca` <- NULL
# reducedDims(spe)$`10x_tsne` <- NULL
# reducedDims(spe)$`10x_umap` <- NULL


nuc_count_fn <- list.files(here("processed-data","08_nuclear_counts"), pattern = ".csv.gz", full.names = TRUE)

nuc_count <- map_dfr(nuc_count_fn, ~read.csv(gzfile(.x), row.names = 1))
dim(nuc_count)
head(nuc_count)

# match key
# spe$key2 <- sub("_Br[0-9]+$", paste0("_", spe$spaceranger_id), spe$key)
spe$key2 <- mapply(
    function(key, sid) {
        sub("_Br[0-9]+$", paste0("_", sid), key)
    },
    spe$key,
    spe$spaceranger_id,
    USE.NAMES = FALSE
)
table(spe$key2 %in% rownames(nuc_count))

spe$num_nuclei_within <- nuc_count[spe$key2, "num_nuclei_within"]
spe$num_nuclei_intersect <- nuc_count[spe$key2, "num_nuclei_intersect"]
spe$num_nuclei_centroid_within <- nuc_count[spe$key2, "num_nuclei_centroid_within"]


spe

saveRDS(spe, here("processed-data", "05_postQC_spatialLIBD_app", "spe_ASD_postQC_app_final.rds"))
lobstr::obj_size(spe) #7.54 GB

spe_shiny <- spe
assays(spe_shiny) <- assays(spe_shiny)["logcounts"]
lobstr::obj_size(spe_shiny) #3.84GB
saveRDS(spe_shiny, here("processed-data", "05_postQC_spatialLIBD_app","spe_shiny.rds"))

#### Extract sig genes #####
## use the below code for k=16 also
message("Make modeling and pseudobulked results from registartion_wrapper() post drop")

modeling_results <- registration_wrapper(
    sce = spe,
    var_registration = "SpD",
    var_sample_id = "sample_id",
    covars = c("age", "diagnosis"),
    ## cannot apply covars to sex and race it has only 1 level run into contrast matrix error
    gene_ensembl = "gene_id",
    gene_name = "gene_name",
    # suffix = k_nice,
    min_ncells = 10,
    pseudobulk_rds_file = here("processed-data", "05_postQC_spatialLIBD_app", "spe_pseudobulk-SpD.rds")
)

saveRDS(modeling_results, file = here("processed-data", "05_postQC_spatialLIBD_app","modeling_results-SpD.rds"))

message("reading modeling results post-drop")
modeling_results_k09 <- readRDS(
    here(
        "processed-data",
        "05_postQC_spatialLIBD_app",
        "modeling_results-SpD.rds"
    )
)

spe_pb_k09 <- readRDS(
    here(
        "processed-data",
        "05_postQC_spatialLIBD_app",
        "spe_pseudobulk-SpD.rds"
    )
)

#spe_pb_k09$BayesSpace_color <- BayesSpace_colors[as.character(spe_pb_k09$SpD)]
table(spe_pb_k09$SpD, spe_pb_k09$SpD_colors)
names(spe_pb_k09$SpD_colors) <- spe_pb_k09$SpD

##define cluster col - needs better documentation in spatialLIBD::sig_genes_extract_all
spe_pb_k09$spatialLIBD <- spe_pb_k09$SpD

tests <- lapply(modeling_results_k09, function(x) {
    colnames(x)[grep("stat", colnames(x))]
})

k=9
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))

sig_genes_k09 <- sig_genes_extract_all(
    modeling_results = modeling_results_k09,
    sce_layer = spe_pb_k09,
    n = nrow(spe_pb_k09)
)

message("nrow significant genes:")
nrow(sig_genes_k09)

message("save significant genes object at k=09 post-drop")
saveRDS(sig_genes_k09, file = here("processed-data",
        "05_postQC_spatialLIBD_app", "sig_genes_SpD.rds"))

## drop columns not rquired for the spatialLIBD postQC app
vars <- colnames(colData(spe_pb_k09))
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

colData(spe_pb_k09) <- colData(spe_pb_k09)[, !colnames(colData(spe_pb_k09)) %in% drop_vars]

# Rename ncells to nspots
colData(spe_pb_k09)$nspots <- colData(spe_pb_k09)$ncells
colData(spe_pb_k09)$ncells <- NULL  # Remove the old column

# Rename BayesSpace_PCA_Harmony_k09 to BayesSpace
colData(spe_pb_k09)$BayesSpace <- colData(spe_pb_k09)$BayesSpace_PCA_Harmony_k09
colData(spe_pb_k09)$BayesSpace_PCA_Harmony_k09 <- NULL  # Remove the old column

# Compute mitochondrial expression ratio
is_mito <- which(seqnames(spe_pb_k09) == "chrM")
spe_pb_k09$expr_chrM <- colSums(counts(spe_pb_k09)[is_mito, , drop = FALSE])
spe_pb_k09$sum_umi <- colSums(counts(spe_pb_k09)) ## there is also a column
## pseudo_sum_umi from spatialLIBD::regiatrartion_pseudobulk()
spe_pb_k09$expr_chrM_ratio <- spe_pb_k09$expr_chrM / spe_pb_k09$sum_umi

## save update pseudobulked object
saveRDS(spe_pb_k09, file = here("processed-data", "05_postQC_spatialLIBD_app","spe_pseudobulk-SpD.rds"))

#########################################
######## prep-data for fetch_data #######
#########################################

## pseudobulked object from scran::aggregateAcrossCells() used for DE analysis
## LSIM 
spe_pseudo_LSIM <- readRDS(here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset", "offset_summed_k09.rds"))
vars <- colnames(colData(spe_pseudo_LSIM))
colData(spe_pseudo_LSIM) <- colData(spe_pseudo_LSIM)[, !colnames(colData(spe_pseudo_LSIM)) %in% drop_vars]

## add Ancestry
colnames(colData(spe_pseudo_LSIM))[colnames(colData(spe_pseudo_LSIM)) == "race"] <- "Ancestry"
spe_pseudo_LSIM$Ancestry <- "EUA"

saveRDS(spe_pseudo_LSIM, file = here("processed-data", "06_differential_expression", "03d_voomLmFit", "offset","spe_pseudobulk_LSIM.rds"))

## Layer-adjusted model (LAM)
## saved at "/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/processed-data/06_differential_expression/03i_layer_adjusted_vmf_covars/offset/spe_pseudobulk_LAM.rds"

#### postQC object
spe_final_app <- readRDS(here("processed-data", "05_postQC_spatialLIBD_app", "spe_ASD_postQC_app_final.rds"))

assays(spe_final_app)
vars <- colnames(colData(spe_final_app))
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
    #vars[grep("^array_", vars)],# keep the array_row and array_col
    paste0("BayesSpace_PCA_Harmony_k", sprintf("%02d", 2:28)[
        sprintf("%02d", 2:28) != "09"
    ])
)

colData(spe_final_app) <- colData(spe_final_app)[, !colnames(colData(spe_final_app)) %in% drop_vars]

saveRDS(spe_final_app, file = here("processed-data", "05_postQC_spatialLIBD_app","spe_postQC.rds"))
lobstr::obj_size(spe_final_app) ## 7.36 GB

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
