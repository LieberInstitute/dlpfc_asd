library("muscat")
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

