#Adapted from https://github.com/LieberInstitute/fentanyl_rat_hb_amy/blob/ee08aa4967030cfbec11542031d679d097776ee2/code/07_MAGMA/02_Input_Gene_Sets_prep.R
##Data prep file

library("spatialLIBD")
library("readxl")
library("SummarizedExperiment")
library("biomaRt")
library("here")
library("sessioninfo")

# erik nelson: mouse reference transcriptome mm10 version 3.0.0: nov 2018 cellranger
# tysswowski: nanostring 2018 -> probe based annotated data

listEnsemblArchives()
# 12    Ensembl 105 Dec 2021 https://dec2021.archive.ensembl.org     105
# 13    Ensembl 104 May 2021 https://may2021.archive.ensembl.org     104 #works
# 14    Ensembl 103 Feb 2021 https://feb2021.archive.ensembl.org     103 #timeout
# 15    Ensembl 102 Nov 2020 https://nov2020.archive.ensembl.org     102 #worked once
# 16    Ensembl 101 Aug 2020 https://aug2020.archive.ensembl.org     101 #timeout
# 17    Ensembl 100 Apr 2020 https://apr2020.archive.ensembl.org     100 #timeout #first preference
# 18     Ensembl 80 May 2015 https://may2015.archive.ensembl.org      80
# 19     Ensembl 77 Oct 2014 https://oct2014.archive.ensembl.org      77

file_path <- here("processed-data", "06_differential_expression", "literature_files")

# #############################################
# ### Set up marts (Ensembl 100, Apr 2020) ### #timeout issues
# ############################################
# mouse_mart <- useEnsembl(
#     biomart = "ensembl",
#     dataset = "mmusculus_gene_ensembl", ## mouse data
#     host = "https://apr2020.archive.ensembl.org",
#     #version = 100,
#     #mirror = "useast" # cannot be used with version
# )
# 
# human_mart <- useEnsembl(
#     biomart = "ensembl",
#     dataset = "hsapiens_gene_ensembl",
#     host = "https://apr2020.archive.ensembl.org"
#     #version = 100
# )


##########################################
### Helper Function: Human ortholog lookup
##########################################
human_orthologs <- function(mouse_ids,
                            host = "https://apr2020.archive.ensembl.org") {
    # Mouse mart
    mouse_mart <- useMart(
        "ENSEMBL_MART_ENSEMBL",
        dataset = "mmusculus_gene_ensembl",
        host = host
    )

    # Query orthologs
    human_mouse_ids <- getBM(
        attributes = c(
            "ensembl_gene_id",
            "hsapiens_homolog_ensembl_gene",
            "hsapiens_homolog_associated_gene_name"
        ),
        filters = "ensembl_gene_id",
        values = mouse_ids,
        mart = mouse_mart
    )

    # Keep only mapped rows
    human_mouse_ids <- subset(human_mouse_ids,
                              hsapiens_homolog_ensembl_gene != "")

    return(human_mouse_ids)
}

# add path to reference files
file_path <- here("processed-data", "06_differential_expression", "literature_files")

##########################################
### Sham vs ECS: Nelson et al. 2023
##########################################
df_sham_ecs <- read_excel(here(file_path, "hipo23548-sup-0010-tables2.xlsx"))

names(df_sham_ecs)[1] <- "gene_symbol"

# directly use Ensembl IDs from the file
df_sham_ecs_human <- human_orthologs(df_sham_ecs$ID)

write.csv(
    df_sham_ecs_human,
    here(file_path, "df_sham_ecs_human_orthologs_v100.csv"),
    row.names = FALSE
)


##########################################
### ARG list: Tyssowski et al. 2018
##########################################
df_arg_tyssowki <- read_excel(here(file_path, "mmc4.xlsx"), sheet = 3)
gene_symbols <- unique(df_arg_tyssowki$`Gene Name`)

# Map symbols to Ensembl IDs
mouse_mart <- useMart(
    "ENSEMBL_MART_ENSEMBL",
    dataset = "mmusculus_gene_ensembl",
    host = "https://apr2020.archive.ensembl.org"
)

gene_symbol_to_ensembl <- getBM(
    attributes = c("external_gene_name", "ensembl_gene_id"),
    filters = "external_gene_name",
    values = gene_symbols,
    mart = mouse_mart
)

mouse_ensembl_ids <- unique(gene_symbol_to_ensembl$ensembl_gene_id)

# use the same function
df_tyssowki_human <- human_orthologs(mouse_ensembl_ids)

write.csv(
    df_tyssowki_human,
    here(file_path, "df_tyssowki_human_orthologs_v100.csv"),
    row.names = FALSE
)
#======================================================
# 
# ##########################################
# ### Sham vs ECS: Erik Nelson paper ###
# ##########################################
# df_sham_ecs <- read_excel(here(file_path, "hipo23548-sup-0010-tables2.xlsx"))
# names(df_sham_ecs)[1] <- "gene_symbol"   # keep for reference
# # This has a column with Mouse ensembl ids
# mouse_ids_nelson <- df_sham_ecs$ID # Ensembl IDs are in the "ID" column
# 
# # Map directly to human orthologs
# nelson_human <- human_orthologs(mouse_ids_nelson, mouse_mart, human_mart)
# 
# # Save
# write.csv(
#     nelson_human,
#     here(file_path, "df_sham_ecs_human_orthologs_v100.csv"),
#     row.names = FALSE
# )
# 
# ##########################################
# ### ARG list from Tyssowki et al 2018 ###
# ##########################################
# df_arg_tyssowki <- read_excel(here(file_path, "mmc4.xlsx"), sheet = 3)
# gene_symbols <- unique(df_arg_tyssowki$`Gene Name`)
# 
# # First map symbols to mouse Ensembl IDs
# gene_symbol_to_ensembl <- getBM(
#     attributes = c("external_gene_name", "ensembl_gene_id"),
#     filters = "external_gene_name",
#     values = gene_symbols,
#     mart = mouse_mart
# )
# mouse_ids_tyssowki <- unique(gene_symbol_to_ensembl$ensembl_gene_id)
# 
# # Map to human orthologs
# tyssowki_human <- human_orthologs(mouse_ids_tyssowki, mouse_mart, human_mart)
# 
# # Save
# write.csv(
#     tyssowki_human,
#     here(file_path, "df_tyssowki_human_orthologs_v100.csv"),
#     row.names = FALSE
# )


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(widt