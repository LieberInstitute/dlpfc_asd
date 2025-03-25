## script for comaing different ASD datasets: Satterstrom, SFARI, Mol Cascades along with significant genes from HumanPilot and spatialDLPFC datasets.
## Also checking with exluded  genes and  other genes with excluded probes from 10X

library("spatialLIBD")
library("HDF5Array")
library("readxl")
library("UpSetR")
library("ggplot2")
library("grid")
library("dplyr")
library("scran")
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


## spatialDLPFC k=09 ##
modeling_results_spatialDLPFC <- fetch_data(type = "spatialDLPFC_Visium_modeling_results")
sig_genes_spatialDLPFC <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_spatialDLPFC,
    model_type = names(modeling_results)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)

## spatialDLPFC k=16 ##
file_path <- "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe/07_layer_differential_expression/"
load(here(file_path,"modeling_results_BayesSpace_k16.Rdata"))
modeling_results_spatialDLPFC_k16 <- modeling_results
# modeling_results_asd
names(modeling_results_spatialDLPFC_k16)

sig_genes_spatialDLPFC_k16 <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_spatialDLPFC_k16,
    model_type = names(modeling_results_spatialDLPFC_k16)[2],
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

# Combine all gene lists into one
all_Satterstrom_genes <- unique(unlist(asd_exome_geneList))

# Check the number of unique genes
length(all_Satterstrom_genes)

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

# Combine all gene lists into one
all_SFARI_genes <- unique(unlist(asd_sfari_geneList))

# Check the number of unique genes
length(all_SFARI_genes)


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


##########################################
### DEGs from Molecular Cascades paper ###
##########################################
file_path <- here("processed-data", "06_differential_expression", "05_qvalue")
df_cluster_marker <- read_excel(here(file_path,"Data_S1_CELLTYPE-SPECIFIC_RAW_DEG.xlsx"), skip =1)
# correct column names
df_cluster_marker <- df_cluster_marker |> rename(gene_name = gene)
df_cluster_marker <- df_cluster_marker |> rename(cell_type = "CELL TYPE")
df_de_genes <- df_cluster_marker |>
    filter(FDR_pVal_ASD_vs_CTL < 0.05 & abs(logFC_ASD_vs_CTL) >= 0.2) |>
    distinct(gene_name, .keep_all = TRUE)

spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "99_round_effect_test", "spe_ASD"))

rowdata_df <- as.data.frame(rowData(spe))

# Match gene names and get corresponding gene IDs
df_de_genes_matched <- df_de_genes |>
    left_join(rowdata_df[, c("gene_name", "gene_id")], by = "gene_name")

# df_de_genes <- df_de_genes |>
#     filter(!grepl("^[0-9/]+$", gene_name)) # Remove invalid gene names (dates, numbers)
# remove isoforms
# df_de_genes$gene_name <- gsub("\\..*", "", df_de_genes$gene_name)
# df_de_genes <- df_de_genes |>
#     distinct(gene_name, .keep_all = TRUE)


####################################
### DEGs from ASD k=12, FDR =0.2 ###
####################################
input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE")
de_results_5_k12 <- readRDS(file.path(input_dir, "de_results_5_k12.rds"))
de_results_7_k12 <- readRDS(file.path(input_dir, "de_results_7_k12.rds"))

# Function to extract differentially expressed genes
get_de_genes <- function(de_results, threshold, label) {
    is_de <- decideTestsPerLabel(de_results, threshold = threshold)
    genes_up <- na.omit(rownames(is_de)[is_de[, label] == 1])
    genes_down <- na.omit(rownames(is_de)[is_de[, label] == -1])
    c(de_results[[label]][genes_up, "gene_id"], de_results[[label]][genes_down, "gene_id"])
}

# Get genes for both models
genes_model5_k12 <- get_de_genes(de_results_5_k12, 0.2, "Sp12D04") #281
genes_model7_k12 <- get_de_genes(de_results_7_k12, 0.2, "Sp12D04") #461

# Function to remove NA values from each list
# remove_na <- function(gene_list) {
#   return(na.omit(gene_list))  # Removes NA values
# }

# Convert all lists into a named list for UpSetR
gene_sets <- list(
    "Significant Genes HumanPilot" = sig_genes$ensembl,
    "Significant Genes spatialDLPFC k09" = sig_genes_spatialDLPFC$ensembl,
    "Significant Genes spatialDLPFC k16" = sig_genes_spatialDLPFC_k16$ensembl,
    "Significant Genes DLPFC_ASD k16" = sig_genes_asd_k16$ensembl,
    "DLPFC_ASD DEGs Model 5 k12" = genes_model5_k12,
    "DLPFC_ASD DEGs Model 7 k12" = genes_model7_k12,
    "Gene_Satterstrom_all" = all_Satterstrom_genes,
    "Gene_SFARI_all" = na.omit(all_SFARI_genes),
    "Molecular Cascades paper" = na.omit(df_de_genes_matched$gene_id),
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


