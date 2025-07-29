#Adapted from https://github.com/LieberInstitute/fentanyl_rat_hb_amy/blob/ee08aa4967030cfbec11542031d679d097776ee2/code/07_MAGMA/02_Input_Gene_Sets_prep.R
##Data prep file

library("spatialLIBD")
library("readxl")
library("SummarizedExperiment")
library("biomaRt")
library("here")
library("sessioninfo")

##########################################
### Sham vs ECS: Erik Nelson paper ###
##########################################
# these are mouse ensembl ids
file_path <- here("processed-data", "06_differential_expression")
df_sham_ecs <- read_excel(here(file_path,"hipo23548-sup-0010-tables2.xlsx"))
names(df_sham_ecs)[1] <- "gene_symbol"

## Set up marts for mouse and human

## Function to get orthologs genes of rat genes in human
human_orthologs <- function(de_genes_list){

    ## Mart
    mart <- useMart('ENSEMBL_MART_ENSEMBL', dataset='mmusculus_gene_ensembl') #rnorvegicus_gene_ensembl
    human_mouse_ids <- getBM(values  = de_genes_list,
                           mart = mart,
                           attributes = c("ensembl_gene_id", "hsapiens_homolog_ensembl_gene", "hsapiens_homolog_associated_gene_name"),
                           filters = "ensembl_gene_id", )
    return(human_mouse_ids)
}

## Confirm rat genome version used
ensembl <- useMart("ensembl")
subset(listDatasets(ensembl), dataset=="mmusculus_gene_ensembl")
#                    dataset          description version
# 107 mmusculus_gene_ensembl Mouse genes (GRCm39)  GRCm39

## Get human orthologs of mouse DEGs:
df_sham_ecs_human_orthologs <- human_orthologs(de_genes_list = df_sham_ecs$ID)[,'hsapiens_homolog_ensembl_gene']
df_sham_ecs_human_orthologs <- df_sham_ecs_human_orthologs[df_sham_ecs_human_orthologs!='']
which(duplicated(df_sham_ecs_human_orthologs))
#integer(0)

######### check logical(0)  ## previously it was rat dataset

### save data
vec <- df_sham_ecs_human_orthologs  # character vector

# Convert to a data.frame with column name
df <- data.frame(Human_Ensembl_ID = vec) ### 724
#colnames(df_sham_ecs_human_orthologs) <- "Human_Ensembl_ID"
write.csv(df_sham_ecs_human_orthologs, here(file_path,"df_sham_ecs_human_orthologs.csv"), row.names = FALSE)



##########################################
### ARG list from Tyssowki et al 2018 ###
##########################################
df_arg_tyssowki <- read_excel(here(file_path,"mmc4.xlsx"), sheet = 3)
head(df_arg_tyssowki)
# # A tibble: 6 × 2
#   `Gene Name` `Probe number`
#   <chr>       <chr>
# 1 Grasp       Mm00517139_m1
# 2 Alpk1       Mm01319946_m1
# 3 Cort        Mm00432631_m1
# 4 Rab39       Mm00616162_m1
# 5 Trpc6       Mm01176083_m1
# 6 Nptx2       Mm00479438_m1 ## need ensembl ids
# nrow(df_arg_tyssowki)
# [1] 82

# Extract gene symbols
gene_symbols <- unique(df_arg_tyssowki$`Gene Name`) #82

# Connect to mouse mart
mouse_mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

# Map gene symbols to Ensembl IDs
gene_symbol_to_ensembl <- getBM(
    attributes = c("external_gene_name", "ensembl_gene_id"),
    filters = "external_gene_name",
    values = gene_symbols,
    mart = mouse_mart
)

# Just the unique Ensembl IDs
mouse_ensembl_ids <- unique(gene_symbol_to_ensembl$ensembl_gene_id) ## 78

# human orthologs
## Get human orthologs of Tyssowki ARGs:
df_tyssowki_human_orthologs <- human_orthologs(de_genes_list = mouse_ensembl_ids)[,'hsapiens_homolog_ensembl_gene']
df_tyssowki_human_orthologs <- df_tyssowki_human_orthologs[df_tyssowki_human_orthologs!='']
which(duplicated(df_tyssowki_human_orthologs))
#integer(0)

### save data
vec <- df_tyssowki_human_orthologs  # character vector

# Convert to a data.frame with column name
df <- data.frame(Human_Ensembl_ID = vec) ### 724
#colnames(df_sham_ecs_human_orthologs) <- "Human_Ensembl_ID"
write.csv(df_tyssowki_human_orthologs, here(file_path,"df_tyssowki_human_orthologs.csv"), row.names = FALSE)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()




