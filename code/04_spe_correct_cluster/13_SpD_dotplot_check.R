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
spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe_original))

## drop image data for pseudobulked objects
spatialCoords(spe_original) <- NULL
imgData(spe_original) <- NULL

#make a cope of original spe.
spe <- spe_original
spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
ncol(spe_original)
ncol(spe)
dim(spe)
spe

rownames(spe) <- rowData(spe)$gene_name


## add lookup table
bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)

#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])
colData(spe)$SpD_11 <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe)$SpD_11))

spe$SpD_11
levels(spe$SpD_11) <- gsub("Sp11D", "SpD", levels(spe$SpD_11))
levels(spe$SpD_11)

### domain check dotplot
library("scater")
library("purrr")

#  Define domain gene sets
domain_check <- list(
    vasc = c("CLDN5", "COL1A2","ICAM2"),
    L1   = c("AQP4", "FABP7", "RELN"),
    L2   = c("HPCAL1", "PCDH8", "ENC1", "CUX2"),
    L3   = c("ADCYAP1", "COL5A2", "GPX3"),
    L4   = c("RORB", "FREM3", "PVALB", "GAL", "VIPR2"),
    L5a  = c("CDH9", "ITM2C", "TAGLN3", "SATB2", "VAT1L", "ETV1"),
    L5b  = c("NEFL", "PCP4", "BAALC", "ESRRG", "PREX2", "BCL11B", "POU3F1", "TRABD2A"),
    L6   = c("SEMA3D", "NR4A2", "SMIM32", "CUX1", "CCK"),
    WM   = c("MOBP", "MBP", "FEZ1")
)

# Keep only genes present in spe
domain_check <- map(domain_check, ~ .x[.x %in% rownames(spe)])

# Create rowData mapping for feature annotations
domain_check_tb <- tibble(gene = unlist(domain_check),
    domain_check = unlist(map2(
        names(domain_check), domain_check, ~ rep(.x, length(.y))
    )))
rowData(spe)$domain_check <- domain_check_tb$domain_check[match(rownames(spe), domain_check_tb$gene)]
table(rowData(spe)$domain_check)
  # L1   L2   L3   L4  L5a  L5b   L6 vasc   WM
  #  3    4    3    5    6    8    5    3    3

library("Polychrome")
# Full set of domains (including the dropped one)
## define color palette
all_domains <- paste0("SpD", sprintf("%02d", 1:11))

cols_all <- palette36.colors(length(all_domains))
names(cols_all) <- all_domains
bad_domain <- "SpD01"
colors_spd <- cols_all[names(cols_all) != bad_domain]

levels_spd <- levels(spe$SpD_11)
spd_ids <- sub(".*~", "", levels_spd)
col_spd <- colors_spd[spd_ids]
names(col_spd) <- levels_spd

# Keep only genes that exist in spe_dom
plot_genes <- unlist(domain_check)
plot_genes <- plot_genes[plot_genes %in% rownames(spe)]
if (length(plot_genes) == 0)
    stop("No domain_check genes found in spe_dom!")

#  Generate the dotplot
pdf(here(plot_dir, "full_dotplot_domain_genes.pdf"), height = 12, width = 8)

scDotPlot(
    spe,
    features = plot_genes,
    group = "SpD_11",# x-axis grouping
    featureAnno = "domain_check",# row annotation for genes
    groupAnno = "SpD_11", # top color bar
    annoColors = list(SpD_11 = col_spd),
    scale = TRUE, # centers and scales logcounts- relative gene expr across SpDs
    clusterRows = TRUE,
    clusterColumns = FALSE,
    groupLegends = FALSE
)

dev.off()
#################################
domain_check <- list(
    L4   = c("RORB", "TRABD2A", "FREM3"),
    L5a  = c("RELN", "CDH9", "ITM2C", "TAGLN3", "SATB2", "BCL11B"),
    L5b  = c("NEFL", "PCP4", "BAALC", "ESRRG", "PREX2", "ETV1")
)
# Keep only genes present in spe
domain_check <- map(domain_check, ~ .x[.x %in% rownames(spe)])

# Create rowData mapping for feature annotations
domain_check_tb <- tibble(gene = unlist(domain_check),
    domain_check = unlist(map2(
        names(domain_check), domain_check, ~ rep(.x, length(.y))
    )))
rowData(spe)$domain_check <- domain_check_tb$domain_check[match(rownames(spe), domain_check_tb$gene)]

#  Filter SCE to domains of interest
domains_of_interest <- c("L4~SpD02", "L5_4~SpD07", "L5~SpD06")
spe_dom <- spe[, colData(spe)$SpD_11 %in% domains_of_interest]

# Make domain_plot a factor to control x-axis order
colData(spe_dom)$domain_plot <- factor(colData(spe_dom)$SpD_11, levels = domains_of_interest)

library("Polychrome")

# Define domain colors
domain_colors <- c(
    "L4~SpD02"   = "lightgrey",
    "L5_4~SpD07" = "darkgoldenrod2",
    "L5~SpD06"   = "blue"
)

# Keep only genes that exist in spe_dom
plot_genes <- unlist(domain_check)
plot_genes <- plot_genes[plot_genes %in% rownames(spe_dom)]
if (length(plot_genes) == 0)
    stop("No domain_check genes found in spe_dom!")

#  Generate the dotplot
pdf(here(plot_dir, "postdrop_dotplot_domain_genes.pdf"))

scDotPlot(
    spe_dom,
    features = plot_genes,
    group = "domain_plot",# x-axis grouping
    featureAnno = "domain_check",# row annotation for genes
    groupAnno = "domain_plot", # top color bar
    annoColors = list(domain_plot = domain_colors),
    scale = TRUE, # centers and scales logcounts- relative gene expr across SpDs
    clusterRows = TRUE,
    groupLegends = FALSE
)

dev.off()


# #### Sex gene dot plot ####
# sex_check <- list(male = c("SRY", "RPS4Y1", "RPS4Y2", "DDX3Y", "KDM5D", "UTY", "ZFY", "EIF1AY", "USP9Y", "TSPY1"),
#                   female = c("XIST", "TSIX", "KDM6A", "EIF2S3X", "RPS4X"))
#
# sex_check <- map(sex_check, ~.x[.x %in% rownames(spe)])
#
# sex_check_tb <- tibble(gene = unlist(sex_check),
#                        sex_check = unlist(map2(names(sex_check), sex_check, ~rep(.x, length(.y)))))
#
# # Autosomal, Hormone-Responsive
# # "FOXP3", "ESR1", "AR", "TSHR", "PRLR"
#
# rowData(spe)$sex_check <- sex_check_tb$sex_check[match(rownames(spe), sex_check_tb$gene)]
# table(rowData(spe)$sex_check)
#
# sex_colors <- c(M = "blue", F = "red")
# pdf(here(plot_dir, sprintf("Cytassist_sample_dotplot_sex_genes.pdf")))
# spe |>
#     scDotPlot(features = unlist(sex_check), # uses the rowData
#               group = "sample_id", # uses the colData
#               groupAnno = "sex",
#               featureAnno = "sex_check",
#               #scale = TRUE, # for z-score scaled expression
#               annoColors = list("sex" = sex_colors),
#               clusterRows = FALSE,
#               groupLegends = FALSE
#               )
# dev.off()

##=======================================##
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
