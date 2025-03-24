## script for comaing different ASD datasets: Satterstrom, SFARI, Mol Cascades along with significant genes from HumanPilot and spatialDLPFC datasets.
## Also checking with exluded  genes and  other genes with excluded probes from 10X

library("spatialLIBD")
library("readxl")
library("UpSetR")
library("ggplot2")
library("grid")
library("dplyr")
library("here")
library("sessioninfo")

dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"
#if (!dir.exists(input_dir)) dir.create(input_dir, recursive = TRUE)

data_dir <- here("processed-data", "06_differential_expression", "08_UpSet")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "08_UpSet")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#################################
### Top 100 significant genes ###
#################################

## Human Pilot ##
modeling_results <- fetch_data(type = "modeling_results")
names(modeling_results)
# [1] "anova"      "enrichment" "pairwise"

sig_genes <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results,
    model_type = names(modeling_results)[2],  ## using enrichment t-statistics
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)


## spatialDLPFC ##
modeling_results_spatialDLPFC <- fetch_data(type = "spatialDLPFC_Visium_modeling_results")
sig_genes_spatialDLPFC <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_spatialDLPFC,
    model_type = names(modeling_results)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)

## DLPFC ASD ##
# load asd data at k =16
modeling_results_asd <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "modeling_results-BayesSpace_PCA_Harmony_k16.rds"
    ))
# modeling_results_asd
names(modeling_results_asd)

sig_genes_asd_k16 <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_asd,
    model_type = names(modeling_results)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)
head(sig_genes_asd_k16$gene)
head(sig_genes_asd_k16$ensembl)


## Adapted from https://github.com/LieberInstitute/spatialDLPFC/blob/53fcbf53ec3e03ac41083812695d62b678ea57e4/code/analysis/10_clinical_gene_set_enrichment/01_gene_sets_HumanPilot.R#L25-L74

##################################
## Satterstrom et al, Cell 2020 ##
##################################
asd_exome <- read_excel(file.path(dir_pilot, "/gene_sets/1-s2.0-S0092867419313984-mmc2.xlsx"),
    sheet = 2
)
asd_exome <- as.data.frame(asd_exome)
colnames(asd_exome)
## get ensembl IDs
asd_exome_geneList <- apply(
    asd_exome[
        ,
        c(
            "ASC33_2014",
            "SSC27_2014",
            "ASC65_2015",
            "ASC102_2018",
            "ASD53",
            "DDID49"
        )
    ], 2,
    function(x) {
        asd_exome$ensembl_gene_id[x == 1]
    }
)
names(asd_exome_geneList) <- gsub("_", ".", names(asd_exome_geneList))
names(asd_exome_geneList) <- paste0(
    "Gene_Satterstrom_",
    names(asd_exome_geneList)
)

###############
### SFARI #####
###############

asd_sfari <- read.csv(
    file.path(
        dir_pilot,
        "gene_sets/SFARI-Gene_genes_01-03-2020release_02-04-2020export.csv"
    ),
    as.is = TRUE
)
colnames(asd_sfari)
## get gene names
asd_sfari_geneList <- list(
    Gene_SFARI_all = asd_sfari$ensembl.id,
    Gene_SFARI_high = asd_sfari$ensembl.id[asd_sfari$gene.score < 3],
    Gene_SFARI_syndromic = asd_sfari$ensembl.id[asd_sfari$syndromic == 1]
)

###############################
### files from 10x Genomics ###
###############################

## excluded genes: 1206 ##
file_path <- here(data_dir, "Excluded Genes.txt")
excluded_genes_df <- read.table(file_path, sep = "|", header = FALSE, stringsAsFactors = FALSE)
colnames(excluded_genes_df) <- c("ensemble_ID", "gene_name")
excluded_gene_ensembl_list <- excluded_genes_df$ensemble_ID

## Other genes with excluded probes: 5267  ##
file_path <- here(data_dir, "Other Genes With Excluded Probes.txt")
other_genes_df <- read.table(file_path, sep = "|", header = FALSE, stringsAsFactors = FALSE)
colnames(other_genes_df) <- c("ensemble_ID", "gene_name")
other_gene_ensembl_list <- other_genes_df$ensemble_ID


# Function to remove NA values from each list
remove_na <- function(gene_list) {
  return(na.omit(gene_list))  # Removes NA values
}

# Convert all lists into a named list for UpSetR
gene_sets <- list(
    "Significant Genes HumanPliot" = sig_genes$ensembl,
    "Significant Genes spatialDLPFC" = sig_genes_spatialDLPFC$ensembl,
    "Significant Genes DLPFC_ASD k16" = sig_genes_asd_k16$ensembl,
    "Gene_Satterstrom_ASC33.2014" = asd_exome_geneList$Gene_Satterstrom_ASC33.2014,
    "Gene_Satterstrom_SSC27.2014" = asd_exome_geneList$Gene_Satterstrom_SSC27.2014,
    "Gene_Satterstrom_ASC65.2015" = asd_exome_geneList$Gene_Satterstrom_ASC65.2015,
    "Gene_Satterstrom_ASC102.2018" = asd_exome_geneList$Gene_Satterstrom_ASC102.2018,
    "Gene_Satterstrom_ASD53" = asd_exome_geneList$Gene_Satterstrom_ASD53,
    "Gene_Satterstrom_DDID49" = asd_exome_geneList$Gene_Satterstrom_DDID49,
    "Gene_SFARI_all" = asd_sfari_geneList$Gene_SFARI_all,
    "Gene_SFARI_high" = remove_na(asd_sfari_geneList$Gene_SFARI_high),
    "Gene_SFARI_syndromic" = asd_sfari_geneList$Gene_SFARI_syndromic,
    "Excluded Genes" = excluded_gene_ensembl_list,
    "Other Genes With Excluded Probes" = other_gene_ensembl_list
)

# Create a binary presence-absence matrix
upset_data <- fromList(gene_sets)

p <- file.path(plot_dir, "UpSet_Plot.pdf")

# Open the PDF device
pdf(p, width = 15, height = 10)

# Create the UpSet plot
upset(upset_data,
      sets = names(gene_sets),
      order.by = "freq",
      sets.bar.color = "steelblue",
      text.scale = 1.2)

# Close the PDF device
dev.off()


