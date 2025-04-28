library("variancePartition")
library("pheatmap")
library("here")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "test_probeset")

#### load data ####
pb_data <- readRDS(here(data_dir,"test_probeset_summed_k12.rds"))
colData(pb_data)

## Plot heatmap of correlations
## Define all variables to examine; remove those with single values
formula <- ~ diagnosis + Visium_Reagent + round + nspots + expr_chrM_ratio + age + pmi + sum_umi + diagnosis * expr_chrM_ratio

## Measure correlations
CCA <- canCorPairs(formula, colData(pb_data))

CCA
#                              diagnosis Visium_Reagent      round       nspots
# diagnosis                 1.0000000000    0.000000000 0.13944334 0.0005561154
# Visium_Reagent            0.0000000000    1.000000000 0.63828474 0.0587002989
# round                     0.1394433378    0.638284739 1.00000000 0.0395810760
# nspots                    0.0005561154    0.058700299 0.03958108 1.0000000000
# expr_chrM_ratio           0.2925688029    0.426829605 0.33516822 0.3870500859
# age                       0.2940297470    0.033543429 0.40615434 0.0093222400
# pmi                       0.0820095952    0.002761929 0.50698899 0.0131382522
# sum_umi                   0.0726412996    0.243615891 0.27534772 0.6651582599
# diagnosis:expr_chrM_ratio 0.8886291040    0.157929336 0.27073708 0.1506402466
#                           expr_chrM_ratio        age         pmi     sum_umi
# diagnosis                      0.29256880 0.29402975 0.082009595 0.072641300
# Visium_Reagent                 0.42682960 0.03354343 0.002761929 0.243615891
# round                          0.33516822 0.40615434 0.506988992 0.275347721
# nspots                         0.38705009 0.00932224 0.013138252 0.665158260
# expr_chrM_ratio                1.00000000 0.26550982 0.340095886 0.240444856
# age                            0.26550982 1.00000000 0.715976623 0.089723795
# pmi                            0.34009589 0.71597662 1.000000000 0.003959146
# sum_umi                        0.24044486 0.08972380 0.003959146 1.000000000
# diagnosis:expr_chrM_ratio      0.01747653 0.35896662 0.068659604 0.004299245
#                           diagnosis:expr_chrM_ratio
# diagnosis                               0.888629104
# Visium_Reagent                          0.157929336
# round                                   0.270737076
# nspots                                  0.150640247
# expr_chrM_ratio                         0.017476532
# age                                     0.358966620
# pmi                                     0.068659604
# sum_umi                                 0.004299245
# diagnosis:expr_chrM_ratio               1.000000000

## Heatmap
png(filename = here(plot_dir, "CCA_k12.png"), width = 12, height = 8, units = "in", res = 300)
pheatmap(
    CCA,
    color = hcl.colors(50, "YlOrRd", rev = TRUE),
    fontsize = 8,
    border_color = "black",
    cellwidth = 15,  # use numbers not unit()
    cellheight = 15  # same
)
dev.off()
