# Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/781985f587f3e95f2afed97e5e9f61615b21bc32/code/05_spe_correct_cluster/30_SpD_dotplot.R#L23-L50

library("here")
library("sessioninfo")
library("SingleCellExperiment")
library("HDF5Array")
library("scDotPlot")
library("tidyverse")

plot_dir <- here("plots", "04_spe_correct_cluster", "13_SpD_dotplot_offset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

#### Load data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))
message("Column names in spe:")
colnames(colData(spe))

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL

ncol(spe)
dim(spe)
spe

rownames(spe) <- rowData(spe)$gene_name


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
spe$layer <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k09)]

spe$layer <- factor(spe$layer,
levels = c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM"))
levels(spe$layer)

### domain check dotplot
library("scater")
library("purrr")

#  Define domain gene sets
domain_check <- list(
    Vasc = c("CLDN5", "ICAM2"),
    L1   = c("AQP4", "RELN"),
    L2   = c("HPCAL1", "CDH9"),
    L3   = c("ADCYAP1", "FREM3"),
    L4   = c("GPX3", "COL5A2"),
    L5a  = c("ETV1", "VAT1L", "TSHZ2"),
    L5b  = c("PCP4", "TRABD2A"),
    L6   = c("SMIM32", "PTPRU"),
    SWM   = c("FOXO6", "NXPH3"),
    DWM   = c("MOBP", "MBP")
)

# Keep only genes present in spe
domain_check <- map(domain_check, ~ .x[.x %in% rownames(spe)])

# Create rowData mapping for feature annotations
domain_check_tb <- tibble(gene = unlist(domain_check),
    domain_check = unlist(map2(
        names(domain_check), domain_check, ~ rep(.x, length(.y))
    )))
rowData(spe)$domain_check <- domain_check_tb$domain_check[match(rownames(spe), domain_check_tb$gene)]

domain_levels <- c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM","DWM")
col_domain <- c("#FE00FA", "#1CFFCE", "#B00068", "#2ED9FF", "#E4E1E3", "#FEAF16", "#3283FE", "#90AD1C", "#F6222E", "#16FF32")
names(col_domain) <- domain_levels

# Reassign domain_check as factor with these levels but reverse it for plotting
rowData(spe)$domain_check <- factor(rowData(spe)$domain_check,
                                    levels =  domain_levels)
table(rowData(spe)$domain_check)
# Vasc   L1   L2   L3   L4  L5a  L5b  L6  SWM  DWM
#    2    2    2    2    2    3    2    2   2    2
# cluster_var <- "BayesSpace_PCA_Harmony_k09"
library("Polychrome")
# # Full set of domains (including the dropped one)
# ## define color palette
# levels_var <- levels(colData(spe)[[cluster_var]])
colors_spd <- c(
    Sp09D01 = "#F6222E",  # red
    Sp09D02 = "#E4E1E3",  # white
    Sp09D03 = "#5A5156",  # grey
    Sp09D04 = "#3283FE",  # blue
    Sp09D05 = "#FEAF16",  # orange
    Sp09D06 = "#1CFFCE",  # cyan/teal
    Sp09D07 = "#FE00FA",  # pick
    Sp09D08 = "#16FF32",  # green
    Sp09D09 = "#B00068"   # maroon
)
colors_spd <- colors_spd[names(domain_to_layer)]
names(colors_spd) <- unname(domain_to_layer)
# names(colors_spd) <- domain_to_layer


# Keep only genes that exist in spe
plot_genes <- unlist(domain_check)
plot_genes <- plot_genes[plot_genes %in% rownames(spe)]
# Order genes by domain_check factor (so domain blocks are contiguous)
plot_genes <- plot_genes[order(factor(rowData(spe)$domain_check[match(plot_genes, rownames(spe))], levels = rev(domain_levels)))]
if (length(plot_genes) == 0)
    stop("No domain_check genes found in spe!")


#  Generate the dotplot
pdf(here(plot_dir, "simplified_dotplot_domain_genes.pdf"), height = 12, width = 8)

p <- scDotPlot(
    spe,
    features = plot_genes,
    group = "layer",# x-axis grouping
    featureAnno = "domain_check",# row annotation for genes
    groupAnno = "layer", # top color bar, default FALSE
    annoColors = list(domain_check = col_domain, layer = colors_spd),
    scale = TRUE, # centers and scales logcounts- relative gene expr across SpDs
    clusterRows = FALSE,
    clusterColumns = FALSE,
    groupLegends = FALSE,
    fontSize = 20#
)

p[[1]]<- p[[1]]+theme(
    text = element_text(size = 18),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    axis.text.x = element_text(size = 18, color = "black"),
    axis.text.y.right = element_text(size = 18, color = "black")
)+
  scale_size(range = c(2, 10)) +
  scale_y_discrete(expand = expansion(mult = c(0.05,0.05)), position = "right") +
  scale_x_discrete(expand = expansion(mult = c(0.05,0.05)))
print(p)
dev.off()

#################################
# domain_check <- list(
#     L4   = c("RORB", "TRABD2A", "FREM3"),
#     L5a  = c("RELN", "CDH9", "ITM2C", "TAGLN3", "SATB2", "BCL11B"),
#     L5b  = c("NEFL", "PCP4", "BAALC", "ESRRG", "PREX2", "ETV1")
# )
# # Keep only genes present in spe
# domain_check <- map(domain_check, ~ .x[.x %in% rownames(spe)])
# 
# # Create rowData mapping for feature annotations
# domain_check_tb <- tibble(gene = unlist(domain_check),
#     domain_check = unlist(map2(
#         names(domain_check), domain_check, ~ rep(.x, length(.y))
#     )))
# rowData(spe)$domain_check <- domain_check_tb$domain_check[match(rownames(spe), domain_check_tb$gene)]
# 
# #  Filter SCE to domains of interest
# domains_of_interest <- c("L4~SpD02", "L5_4~SpD07", "L5~SpD06")
# spe_dom <- spe[, colData(spe)$SpD_11 %in% domains_of_interest]
# 
# # Make domain_plot a factor to control x-axis order
# colData(spe_dom)$domain_plot <- factor(colData(spe_dom)$SpD_11, levels = domains_of_interest)
# 
# library("Polychrome")
# 
# # Define domain colors
# domain_colors <- c(
#     "L4~SpD02"   = "lightgrey",
#     "L5_4~SpD07" = "darkgoldenrod2",
#     "L5~SpD06"   = "blue"
# )
# 
# # Keep only genes that exist in spe_dom
# plot_genes <- unlist(domain_check)
# plot_genes <- plot_genes[plot_genes %in% rownames(spe_dom)]
# if (length(plot_genes) == 0)
#     stop("No domain_check genes found in spe_dom!")
# 
# #  Generate the dotplot
# pdf(here(plot_dir, "postdrop_dotplot_domain_genes.pdf"))
# 
# scDotPlot(
#     spe_dom,
#     features = plot_genes,
#     group = "domain_plot",# x-axis grouping
#     featureAnno = "domain_check",# row annotation for genes
#     groupAnno = "domain_plot", # top color bar
#     annoColors = list(domain_plot = domain_colors),
#     scale = TRUE, # centers and scales logcounts- relative gene expr across SpDs
#     clusterRows = TRUE,
#     groupLegends = FALSE
# )
# 
# dev.off()
# 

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
