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
spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe_original))


#make a cope of original spe.
spe <- spe_original
spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
ncol(spe_original)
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

spe$SpD <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k11)]

spe$SpD <- factor(spe$SpD,
    levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM"))
levels(spe$SpD)
domain_levels <- c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM","DWM")

## add domain colors colum for the spatialLIBD app
BayesSpace_colors <- c("#FE00FA", "#1CFFCE", "#B00068", "#2ED9FF", "#E4E1E3", "#FEAF16", "#3283FE", "#90AD1C", "#F6222E", "#16FF32")
names(BayesSpace_colors) <- domain_levels

spe$BayesSpace_colors <- BayesSpace_colors[as.character(spe$SpD)]
table(spe$SpD, spe$BayesSpace_colors)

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
spe$centroid_within <- nuc_count[spe$key2, "centroid_within"]


spe

saveRDS(spe, here("processed-data", "05_spatialLIBD_app", "spe_ASD_postQC_app_final.rds"))
lobstr::obj_size(spe) #7.54 GB

spe_shiny <- spe
assays(spe_shiny) <- assays(spe_shiny)["logcounts"]
lobstr::obj_size(spe_shiny) #3.84GB
saveRDS(spe_shiny, here("processed-data", "05_spatialLIBD_app","spe_shiny.rds"))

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
    pseudobulk_rds_file = here("processed-data", "05_spatialLIBD_app", "spe_pseudobulk-SpD.rds")
)

saveRDS(modeling_results, file = here("processed-data", "05_spatialLIBD_app","modeling_results-SpD.rds"))

message("reading modeling results post-drop")
modeling_results_k11 <- readRDS(
    here(
        "processed-data",
        "05_spatialLIBD_app",
        "modeling_results-SpD.rds"
    )
)

spe_pb_k11 <- readRDS(
    here(
        "processed-data",
        "05_spatialLIBD_app",
        "spe_pseudobulk-SpD.rds"
    )
)

#spe_pb_k11$BayesSpace_color <- BayesSpace_colors[as.character(spe_pb_k11$SpD)]
table(spe_pb_k11$SpD, spe_pb_k11$BayesSpace_colors)

# #### Re-create the model and block correlation (like registration_wrapper())
# message("Add Anova results to modeling_results")
# registration_mod <- registration_model(spe_pb_k12, covars = c("age", "diagnosis"))
# block_cor <- registration_block_cor(spe_pb_k12, registration_model = registration_mod)
#
# # Compute ANOVA results
# results_anova <- registration_stats_anova(
#     spe_pb_k12,
#     block_cor = block_cor,
#     covars = c("age", "diagnosis"),
#     gene_ensembl = "gene_id",
#     gene_name = "gene_name",
#     suffix = "k12" # optional but useful if saving more than 1 results
# )
# # Add or overwrite the anova component
# modeling_results_k12$anova <- results_anova
#
# # save fixed modeling_results
# saveRDS(modeling_results_k12, file = here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony", "modeling_results_with_anova_k12.rds"))

##define cluster col - needs better documentation in spatialLIBD::sig_genes_extract_all
spe_pb_k11$spatialLIBD <- spe_pb_k11$SpD

tests <- lapply(modeling_results_k11, function(x) {
    colnames(x)[grep("stat", colnames(x))]
})

k=10
stopifnot(length(tests$anova) == 1) ## assuming only "all"
stopifnot(length(tests$enrichment) == k)
stopifnot(length(tests$pairwise) == choose(k, 2))

sig_genes_k11 <- sig_genes_extract_all(
    modeling_results = modeling_results_k11,
    sce_layer = spe_pb_k11,
    n = nrow(spe_pb_k11)
)

message("nrow significant genes:")
nrow(sig_genes_k11)

message("save significant genes object at k=11 post-drop")
saveRDS(sig_genes_k11, file = here("processed-data",
        "05_spatialLIBD_app", "sig_genes_SpD.rds"))

# slurmjobs::job_single('01_prep_data', create_shell = TRUE, memory = '50G', command = "Rscript 01_prep_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()
