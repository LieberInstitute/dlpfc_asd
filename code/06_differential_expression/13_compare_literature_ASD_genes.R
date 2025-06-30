## script for comparing different ASD datasets: Satterstrom, SFARI, Mol Cascades

library("ggplot2")
library("readxl")
library("tidyverse")
library("tibble")
library("ggvenn")
library("here")
library("sessioninfo")


# load directories with our DEGs csv
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"
plot_dir <- here("plots", "06_differential_expression", "08_UpSet")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# read ASD DEGs at FDR 10%
deg_model4 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model4_k12_fdr1.csv"), stringsAsFactors = FALSE)
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr1.csv"), stringsAsFactors = FALSE)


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




#############
##########################################
### TWAS ASD set ###
##########################################
# twas_asd <- as.data.frame(read_excel(
#     file.path(dir_pilot, "gene_sets/aat8127_Table_S4.xlsx"),
#     sheet = "ASD.TWAS"
# ))
# twas_asd$TWAS.FDR <- p.adjust(twas_asd$TWAS.P, "fdr")
