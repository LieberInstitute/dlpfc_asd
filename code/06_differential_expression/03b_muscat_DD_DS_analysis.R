library("muscat")
library("stageR")
library("scater")
library("compositions")
library("tidyverse")
library("UpSetR")
library("here")
library("sessioninfo")


#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
plot_dir <- here("plots", "06_differential_expression", "03b_muscat")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
pb_det <- readRDS(pb_det, file = here(data_dir,"spe_muscat_det.rds")) #k=12

## define design models
design1 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
                       data = colData(pb_det))
design2 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + n_cells,
                       data = colData(pb_det))
coef <- 2 #should be numeric not string like "diagnosisAutism"


##### run DD analysis #######
# design1
res_DD <- pbDD(pb_det, design = design1, coef = coef, min_cells=0, filter="none")#default min_cells=10
str(res_DD, max.level = 2)
tbl <- res_DD$table[[1]]  # check the First comparison
names(tbl) # one dataframe per cluster
 # [1] "Sp12D01" "Sp12D02" "Sp12D03" "Sp12D04" "Sp12D05" "Sp12D06" "Sp12D07"
 # [8] "Sp12D08" "Sp12D09" "Sp12D10" "Sp12D11" "Sp12D12"
head(tbl$Sp12D08)         # View top rows of one spatial domain/cluster
tbl$Sp12D08[tbl$Sp12D08$p_adj.loc < 0.2, ]

# design2
res_DD2 <- pbDD(pb_det, design = design2, coef = coef, min_cells=0, filter="none")
str(res_DD, max.level = 2)
tbl2 <- res_DD2$table[[1]]  # check the First comparison
tbl2$Sp12D08[tbl2$Sp12D08$p_adj.loc < 0.2, ]

# design1 interaction coef
res_DD_i <- pbDD(pb_det, design = design1, coef = 6, min_cells=0, filter="none")#default min_cells=10
str(res_DD_i, max.level = 2)
tbl_i <- res_DD_i$table[[1]]  # check the First comparison
tbl_i$Sp12D08[tbl_i$Sp12D08$p_adj.loc < 0.2, ]

# design2 interaction coef
res_DD2_i <- pbDD(pb_det, design = design1, coef = 7, min_cells=0, filter="none")
str(res_DD_i, max.level = 2)
tbl_i <- res_DD_i$table[[1]]  # check the First comparison
tbl_i$Sp12D08[tbl_i$Sp12D08$p_adj.loc < 0.2, ]

# Extract gene ID to gene_name mapping from rowData
gene_info <- rowData(pb_det)
gene_map <- data.frame(
  gene = rownames(gene_info),
  gene_name = gene_info$gene_name,
  stringsAsFactors = FALSE
)

# Apply gene_name merge to each cluster's result table
tbl2_named <- lapply(tbl2, function(df) {
  merge(df, gene_map, by = "gene", all.x = TRUE)
})

## explore DD results
k1 <- tbl2_named[[1]]
head(format(k1, digits = 2))
# filter FDR < 5%, |logFC| > 1 & sort by adj. p-value
tbl2_fil <- lapply(tbl2_named, \(u)
    filter(u,
        p_adj.loc < 0.2,
        abs(logFC) > 1) |>
        arrange(p_adj.loc))

# nb. of DS genes & % of total by cluster
n_de <- vapply(tbl2_fil, nrow, numeric(1))
p_de <- format(n_de / nrow(pb_det) * 100, digits = 3)
data.frame("#DD" = n_de, "%DD" = p_de, check.names = FALSE)

de_gs_by_k <- map(tbl2_fil, "gene_name")
pdf(here(plot_dir, "de_gs_by_k12.pdf"), width = 8, height = 8)
upset(fromList(de_gs_by_k))
dev.off()


## Stagewise analysis
design1_sum <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
                       data = colData(pb_sum))
design2_sum <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + n_cells,
                       data = colData(pb_sum))
# Step1: The null hypothesis for this test is that the gene is neither DD, nor DE.
res_DS <- pbDS(pb_sum, design = design2, coef = coef, min_cells=0, filter="none", verbose=FALSE)
str(res_DS, max.level = 2)

# Step2:post-hoc tests on the differential genes from step1 to unravel whether they are DD, DE or both
res <- stagewise_DS_DD(res_DS, res_DD, verbose=FALSE)
head(res[[1]][[10]])

res_filtered <- res[[1]][[2]][
  !is.na(res[[1]][[2]]$p_val.DS) & !is.na(res[[1]][[2]]$p_val.DD),
]
head(res_filtered)
# DataFrame with 6 rows and 8 columns
#              gene     p_adj  p_val.DS    p_val.DD  cluster_id        contrast
#       <character> <numeric> <numeric>   <numeric> <character>     <character>
# 1 ENSG00000135821 0.0156777  1.000000 0.004464665     Sp12D02 diagnosisAutism
# 2 ENSG00000119508 0.0156777  0.130646 0.006876190     Sp12D02 diagnosisAutism
# 3 ENSG00000148604 0.0156777  0.127129 0.006403950     Sp12D02 diagnosisAutism
# 4 ENSG00000026508 0.0156777  1.000000 0.006379718     Sp12D02 diagnosisAutism
# 5 ENSG00000134817 0.0012028  1.000000 0.000100239     Sp12D02 diagnosisAutism
# 6 ENSG00000123416 0.0312160  0.274288 0.016549731     Sp12D02 diagnosisAutism
#                                 res_DS                               res_DD
#                           <data.frame>                         <data.frame>
# 1 ENSG00000135821:Sp12D02:-2.39272:... ENSG00000135821:Sp12D02:-2.53604:...
# 2 ENSG00000119508:Sp12D02: 9.61464:... ENSG00000119508:Sp12D02: 6.51759:...
# 3 ENSG00000148604:Sp12D02:-5.67725:... ENSG00000148604:Sp12D02:-5.78107:...
# 4 ENSG00000026508:Sp12D02:-3.60018:... ENSG00000026508:Sp12D02:-3.83307:...
# 5 ENSG00000134817:Sp12D02:-3.93738:... ENSG00000134817:Sp12D02:-3.99878:...
# 6 ENSG00000123416:Sp12D02: 4.23693:... ENSG00000123416:Sp12D02: 5.95281:...

