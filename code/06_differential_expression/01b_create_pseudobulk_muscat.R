library("spatialLIBD")
library("HDF5Array")
library("muscat")
library("scater")
library("compositions")
library("tidyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
#spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe))

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$Visium_Reagent <- ifelse(spe$sample_id %in% problematic_samples, "lot_2", "lot_1")
spe$Visium_Reagent <- as.factor(spe$Visium_Reagent)

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL
# Convert relevant variables
spe$diagnosis <- factor(spe$diagnosis, levels = c("Control", "Autism"))
spe$age <- as.numeric(spe$age)
spe$pmi <- as.numeric(spe$pmi)
cluster_var <- 'BayesSpace_PCA_Harmony_k12'
colData(spe)$cluster_id <- colData(spe)[[cluster_var]]
colData(spe)$sample_id <- as.factor(colData(spe)$sample_id)  # ensure it's factor
colData(spe)$group_id <- as.factor(colData(spe)$diagnosis)

#### Prep for mucat pseudobulk ####
# After aggregation with muscat::aggregateData(), spe_pseudo_muscat loses the seqnames() / genomic ranges information — it is no longer a SpatialExperiment or SummarizedExperiment with rowRanges
# Assuming spe is still a SpatialExperiment with GRanges
rowData(spe)$is_mito <- seqnames(spe) == "chrM"

stopifnot("cluster_id" %in% colnames(colData(spe)))
stopifnot('sample_id' %in% colnames(colData(spe)))
sce_muscat <- prepSCE(
  spe,
  kid = "cluster_id",   # cluster IDs
  gid = "group_id",     # group labels (diagnosis)
  sid = "sample_id"     # sample IDs
)

# table(spe[[cluster_var]])

# Br1204 Br2239 Br2371 Br2701 Br2708 Br5311 Br5558 Br5572 Br5586 Br6197 Br6279
#   4171   3954   4731   3840   3808   4219   4060   4627   4639   4363   4633
# Br8007 Br8218 Br8469 Br8545 Br8580
#   3845   3496   4371   4494   4570

# t(table(spe$BayesSpace_PCA_Harmony_k12, spe$sample_id))

#### pseudobulk ####
message(Sys.time(), " make pseudobulk object on ", cluster_var)
class(spe)

spe_pseudo_muscat <- aggregateData(
    sce_muscat,
    assay = "counts",fun="num.detected",
    by = c("cluster_id", "sample_id")
)
names(metadata(spe_pseudo_muscat))  # includes experiment_info and agg_pars. missing n_cells
int_colData(spe_pseudo_muscat)$n_cells ## stored here

message(sprintf("pseudobulk dims: %d row, %d col", nrow(spe_pseudo_muscat), ncol(spe_pseudo_muscat)))
colData(spe_pseudo_muscat)
colnames(colData(spe_pseudo_muscat))
# > metadata(spe_pseudo_muscat)
# $experiment_info
#    sample_id group_id n_cells
# 1     Br1204  Control    4171
# 2     Br2239   Autism    3954
# 3     Br2371  Control    4731
# 4     Br2701  Control    3840
# 5     Br2708   Autism    3808
# 6     Br5311   Autism    4219
# 7     Br5558  Control    4060
# 8     Br5572  Control    4627
# 9     Br5586   Autism    4639
# 10    Br6197  Control    4363
# 11    Br6279  Control    4633
# 12    Br8007   Autism    3845
# 13    Br8218  Control    3496
# 14    Br8469   Autism    4371
# 15    Br8545   Autism    4494
# 16    Br8580   Autism    4570
#
# $agg_pars
# $agg_pars$assay
# [1] "counts"
#
# $agg_pars$by
# [1] "cluster_id" "sample_id"
#
# $agg_pars$fun
# [1] "sum"
#
# $agg_pars$scale
# [1] FALSE
colData(spe_pseudo_muscat)$n_cells <- metadata(spe_pseudo_muscat)$experiment_info$n_cells
assays(spe_pseudo_muscat)
# List of length 12
# names(12): Sp12D01 Sp12D02 Sp12D03 Sp12D04 ... Sp12D09 Sp12D10 Sp12D11 Sp12D12

t(head(assay(spe_pseudo_muscat)))

# Compute mitochondrial expression ratio
is_mito <- as.logical(rowData(spe_pseudo_muscat)$is_mito)
assay_data <- assay(spe_pseudo_muscat)  # merged matrix

spe_pseudo_muscat$expr_chrM <- colSums(assay_data[is_mito, , drop = FALSE])
spe_pseudo_muscat$sum_umi <- colSums(assay_data)
spe_pseudo_muscat$expr_chrM_ratio <- spe_pseudo_muscat$expr_chrM / spe_pseudo_muscat$sum_umi


message(Sys.time(), " - save data")
saveRDS(spe_pseudo_muscat, file = here(data_dir, sprintf("spe_muscat_det.rds"))) #k=12


design1 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
                       data = colData(spe_pseudo_muscat))
design2 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + n_cells,
                       data = colData(spe_pseudo_muscat))
coef <- 2 #should be numeric not string like "diagnosisAutism"

##### run DD analysis #######
#spe_sub <- spe_pseudo_muscat[, spe_pseudo_muscat$group_id %in% c("Sp12D05", "Sp12D07","Sp12D08")]
res_DD <- pbDD(spe_pseudo_muscat, design = design1, coef = 2, min_cells=0, filter="none")#default min_ncells=10
str(res_DD, max.level = 2)
tbl <- res_DD$table[[1]]  # check the First comparison
names(tbl)
 # [1] "Sp12D01" "Sp12D02" "Sp12D03" "Sp12D04" "Sp12D05" "Sp12D06" "Sp12D07"
 # [8] "Sp12D08" "Sp12D09" "Sp12D10" "Sp12D11" "Sp12D12"
head(tbl$Sp12D08)         # View top rows of one spatial domain/cluster
tbl$Sp12D08[tbl$Sp12D08$p_adj.loc < 0.2, ]
#                  gene cluster_id     logFC   logCPM        F        p_val
# 1386  ENSG00000162772    Sp12D08  7.902856 3.905204 24.27585 3.933304e-05
# 5924  ENSG00000106366    Sp12D08 10.750387 3.091020 21.12900 7.539507e-05
# 8467  ENSG00000175592    Sp12D08 17.660978 1.876726 26.66637 4.561521e-05
# 12005 ENSG00000108342    Sp12D08 71.656743 2.736897 51.61385 1.981042e-06
# 12479 ENSG00000079101    Sp12D08  2.886644 5.441318 22.24578 6.965141e-05
# 12655 ENSG00000141682    Sp12D08  5.760993 3.628918 22.13159 6.173639e-05
#        p_adj.loc p_adj.glb            coef
# 1386  0.19255901 0.2351385 diagnosisAutism
# 5924  0.19255901 0.2601841 diagnosisAutism
# 8467  0.19255901 0.2351385 diagnosisAutism
# 12005 0.03035749 0.0517618 diagnosisAutism
# 12479 0.19255901 0.2449854 diagnosisAutism
# 12655 0.19255901 0.2351385 diagnosisAutism

res_DD2 <- pbDD(spe_pseudo_muscat, design = design2, coef = 2, min_cells=0, filter="none")#default min_ncells=10
str(res_DD, max.level = 2)
tbl2 <- res_DD2$table[[1]]  # check the First comparison
names(tbl2)
 # [1] "Sp12D01" "Sp12D02" "Sp12D03" "Sp12D04" "Sp12D05" "Sp12D06" "Sp12D07"
 # [8] "Sp12D08" "Sp12D09" "Sp12D10" "Sp12D11" "Sp12D12"
head(tbl2$Sp12D08)         # View top rows of one spatial domain/cluster
tbl2$Sp12D08[tbl2$Sp12D08$p_adj.loc < 0.2, ]

res_DD_i <- pbDD(spe_pseudo_muscat, design = design1, coef = 6, min_cells=0, filter="none")#default min_ncells=10
str(res_DD_i, max.level = 2)
tbl_i <- res_DD_i$table[[1]]  # check the First comparison
names(tbl_i)
 # [1] "Sp12D01" "Sp12D02" "Sp12D03" "Sp12D04" "Sp12D05" "Sp12D06" "Sp12D07"
 # [8] "Sp12D08" "Sp12D09" "Sp12D10" "Sp12D11" "Sp12D12"
head(tbl_i$Sp12D08)         # View top rows of one spatial domain/cluster
tbl_i$Sp12D08[tbl_i$Sp12D08$p_adj.loc < 0.2, ]

#all(rownames(design1) == colnames(spe_pseudo_muscat)) #TRUE

# ###### run DS analysis ########
# res <- pbDS(spe_pseudo_muscat, design = design1, coef = coef, method = "edgeR")
# str(res, max.level = 2)
#
# # access results table for 1st comparison
# tbl <- res$table[[1]]
# # one data.frame per cluster
# names(tbl)
# head(tbl$Sp12D08)
# tbl$Sp12D08[tbl$Sp12D08$p_adj.glb < 0.05, ]
# tbl$Sp12D08[tbl$Sp12D08$p_adj.loc < 0.05, ]
#
# res2 <- pbDS(spe_pseudo_muscat, design = design1, coef = 2, method = "edgeR")
# # access results table for 1st comparison
# tbl2 <- res2$table[[1]]
# # one data.frame per cluster
# names(tbl2)
# head(tbl2$Sp12D08)
# nrow(tbl2$Sp12D08[tbl2$Sp12D08$p_adj.glb < 0.2, ]) #0
# nrow(tbl2$Sp12D08[tbl2$Sp12D08$p_adj.loc < 0.2, ]) #1
#
# res3 <- pbDS(spe_pseudo_muscat, design = design1, coef = 6, method = "edgeR")
# # access results table for 1st comparison
# tbl3 <- res3$table[[1]]
# # one data.frame per cluster
# names(tbl3)
# head(tbl3$Sp12D08)
# nrow(tbl3$Sp12D08[tbl3$Sp12D08$p_adj.glb < 0.2, ]) #0
# nrow(tbl3$Sp12D08[tbl3$Sp12D08$p_adj.loc < 0.2, ]) #1



##run
# slurmjobs::job_single('01_create_pseudobulk_data', create_shell = TRUE, memory = '25G', command = "Rscript 01_create_pseudobulk_data.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
