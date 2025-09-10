# Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/781985f587f3e95f2afed97e5e9f61615b21bc32/code/05_spe_correct_cluster/30_SpD_dotplot.R#L23-L50

library("here")
library("sessioninfo")
library("SingleCellExperiment")
library("HDF5Array")
library("scDotPlot")
library("tidyverse")

plot_dir <- here("plots", "04_spe_correct_cluster", "13_SpD_dotplot")
if(!dir.exists(plot_dir)) dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

#### Load data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))
spe

rownames(spe) <- rowData(spe)$gene_name

#### Sex gene dot plot ####
sex_check <- list(male = c("SRY", "RPS4Y1", "RPS4Y2", "DDX3Y", "KDM5D", "UTY", "ZFY", "EIF1AY", "USP9Y", "TSPY1"),
                  female = c("XIST", "TSIX", "KDM6A", "EIF2S3X", "RPS4X"))

sex_check <- map(sex_check, ~.x[.x %in% rownames(spe)])

sex_check_tb <- tibble(gene = unlist(sex_check),
                       sex_check = unlist(map2(names(sex_check), sex_check, ~rep(.x, length(.y)))))

# Autosomal, Hormone-Responsive
# "FOXP3", "ESR1", "AR", "TSHR", "PRLR"

rowData(spe)$sex_check <- sex_check_tb$sex_check[match(rownames(spe), sex_check_tb$gene)]
table(rowData(spe)$sex_check)

sex_colors <- c(M = "blue", F = "red")
pdf(here(plot_dir, sprintf("Cytassist_sample_dotplot_sex_genes.pdf")))
spe |>
    scDotPlot(features = unlist(sex_check), # uses the rowData
              group = "sample_id", # uses the colData
              groupAnno = "sex",
              featureAnno = "sex_check",
              #scale = TRUE, # for z-score scaled expression
              annoColors = list("sex" = sex_colors),
              clusterRows = FALSE,
              groupLegends = FALSE
              )
dev.off()

##=======================================##
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
