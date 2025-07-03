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
plot_dir <- here("plots", "06_differential_expression", "13_lit_ASD_genes")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset", "redefine_models")

#########################################################
## read pseudoBulkDGE results for all genes in Sp12D08 ##
#########################################################
## layer information
bayes_layers_test_probeset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "test_probeset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
hp_k12 <- bayes_layers_test_probeset$BayesSpace_PCA_Harmony_k12$layer_anno_1$HumanPilot
#hp_k12 <- bayes_layers_test_probeset$BayesSpace_PCA_Harmony_k12$layer_anno_25$HumanPilot #gives L2/3
hp_k12 <- hp_k12 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
# > hp_k12
#    cluster layer_confidence   layer_label layer_label_simple  layer_combo
# 1  Sp12D02             good        Layer1                 L1   L1~Sp12D02
# 2  Sp12D10             good        Layer1                 L1   L1~Sp12D10
# 3  Sp12D11             good        Layer1                 L1   L1~Sp12D11
# 4  Sp12D01             good        Layer2                 L2   L2~Sp12D01
# 5  Sp12D06             good        Layer2                 L2   L2~Sp12D06
# 6  Sp12D03             good        Layer3                 L3   L3~Sp12D03
# 7  Sp12D05             good        Layer4                 L4   L4~Sp12D05
# 8  Sp12D08             good Layer5/Layer4               L5/4 L5/4~Sp12D08
# 9  Sp12D07             good        Layer5                 L5   L5~Sp12D07
# 10 Sp12D04             good        Layer6                 L6   L6~Sp12D04
# 11 Sp12D09             good            WM                 WM   WM~Sp12D09
# 12 Sp12D12             good            WM                 WM   WM~Sp12D12

## gene universe
de_results_4_k12 <- readRDS( file.path(input_dir, paste0("de_results_4_k12.rds")))
de_results_6_k12 <- readRDS( file.path(input_dir, paste0("de_results_6_k12.rds")))
de_results_4_k12_D08 <- de_results_4_k12$Sp12D08
de_results_6_k12_D08 <- de_results_6_k12$Sp12D08
gene_universe_4_k12_D08 <- de_results_4_k12_D08[!is.na(de_results_4_k12_D08$PValue), ]$gene_id
gene_universe_6_k12_D08 <- de_results_6_k12_D08[!is.na(de_results_6_k12_D08$PValue), ]$gene_id
#length(unique(gene_universe_4_k12_D08)) = length(unique(gene_universe_6_k12_D08)) =11448

#########################################
## read ASD DEGs at FDR 10% in Sp12D08 ##
#########################################
deg_model4 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model4_k12_fdr1.csv"), stringsAsFactors = FALSE)
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr1.csv"), stringsAsFactors = FALSE)
asd_deg_List <- list(
    Model4_Up = deg_model4 |> filter(Regulation == "Upregulated"),
    Model4_Down = deg_model4 |> filter(Regulation == "Downregulated"),
    Model6_Up = deg_model6 |> filter(Regulation == "Upregulated"),
    Model6_Down = deg_model6 |> filter(Regulation == "Downregulated")
)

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
asd_exome_geneList <- apply(asd_exome[,
        c("ASC33_2014",
            "SSC27_2014",
            "ASC65_2015",
            "ASC102_2018",
            "ASD53",
            "DDID49")], 2,
    function(x) {
        asd_exome$ensembl_gene_id[x == 1]
    }
)
names(asd_exome_geneList) <- gsub("_", ".", names(asd_exome_geneList))
names(asd_exome_geneList) <- paste0(
    "Gene_Satterstrom_",
    names(asd_exome_geneList)
)

# # Combine all gene lists into one
# all_Satterstrom_genes <- unique(unlist(asd_exome_geneList))
# # Check the number of unique genes
# length(all_Satterstrom_genes)

###############
#### SFARI #####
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

# # Combine all gene lists into one
# all_SFARI_genes <- unique(unlist(asd_sfari_geneList))
# # Check the number of unique genes
# length(all_SFARI_genes)

######################
## psychENCODE DEGs ##
######################
psychENCODE = as.data.frame(read_excel(file.path(dir_pilot,"gene_sets/aat8127_Table_S1.xlsx"), sheet = "DGE"))

pe_geneList = with(
    psychENCODE,
    list(DE_PE_ASD.Up = ensembl_gene_id[ASD.t.value > 0 & ASD.fdr < 0.05],
        DE_PE_ASD.Down = ensembl_gene_id[ASD.t.value < 0 & ASD.fdr < 0.05]
        )
)

#################
## brainseq  ####
#################
# ## DLPFC RiboZero
# load(
#     "/dcl01/ajaffe/data/lab/qsva_brain/brainseq_phase2_qsv/rdas/dxStats_dlpfc_filtered_qSVA_noHGoldQSV_matchDLPFC.rda"
# )
#
# bs2_geneList = with(outGene,
#     list(DE_BS2_SCZ.Up = ensemblID[logFC > 0 & adj.P.Val < 0.05],
#         DE_BS2_SCZ.Down = ensemblID[logFC < 0 & adj.P.Val < 0.05]))

####################
### TWAS ASD set ###
####################
## PE
twas_asd <- as.data.frame(read_excel(
    file.path(dir_pilot, "gene_sets/aat8127_Table_S4.xlsx"),
    sheet = "ASD.TWAS"
))
twas_asd$TWAS.FDR <- p.adjust(twas_asd$TWAS.P, "fdr")
twas_asd_geneList = list(
    TWAS_PE_ASD.Up = twas_asd$GeneID[twas_asd$TWAS.Z > 0 & twas_asd$TWAS.FDR < 0.05],
    TWAS_PE_ASD.Down = twas_asd$GeneID[twas_asd$TWAS.Z < 0 & twas_asd$TWAS.FDR < 0.05]
)

##########################################
### DEGs from Molecular Cascades paper ###
##########################################
file_path <- here("processed-data", "06_differential_expression", "05_qvalue")
df_cluster_marker <- read_excel(here(file_path,"Data_S1_CELLTYPE-SPECIFIC_RAW_DEG.xlsx"), skip =1)
# correct column names
#conflicted::conflict_prefer("rename", "dplyr") #to fix error object 'gene' not found
df_cluster_marker <- df_cluster_marker |> rename(gene_name = gene, cell_type = `CELL TYPE`)
df_de_genes <- df_cluster_marker |>
    dplyr::filter(FDR_pVal_ASD_vs_CTL < 0.05 & abs(logFC_ASD_vs_CTL) >= 0.2) |>
    distinct(gene_name, .keep_all = TRUE)

spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "99_round_effect_test", "spe_ASD"))

rowdata_df <- as.data.frame(rowData(spe))

# Match gene names and get corresponding gene IDs
df_de_genes_matched <- df_de_genes |>
    left_join(rowdata_df[, c("gene_name", "gene_id")], by = "gene_name")
#Mol_Cascades <- df_de_genes_matched |> pull(gene_id)

df_de_genes <- df_de_genes |> mutate(Regulation = ifelse(logFC_ASD_vs_CTL > 0, "Upregulated",
                             ifelse(logFC_ASD_vs_CTL < 0, "Downregulated", NA)))

###############
### combine ###
###############
## gene list ##
geneList = c(
    #asd_deg_List,
    #birnbaum_geneList,
	asd_sfari_geneList,
	asd_exome_geneList,
    pe_geneList,
    #bs2_geneList,
    #ds_geneList,
	twas_asd_geneList,df_de_genes_matched
)

# filter each gene set to only include genes in the universe
geneList_present <- lapply(geneList, function(g) {
  g <- g[!is.na(g)]
  intersect(g, gene_universe_6_k12_D08)
})

deg_genes <- deg_model6$EnsemblID
# Gene universe: all tested genes for Sp12D08 with non-NA PValue
gene_universe <- gene_universe_6_k12_D08

# creating named logical vector indicating DEG status for each gene in universe
gene_status <- setNames(rep(FALSE, length(gene_universe)), gene_universe)
gene_status[deg_genes] <- TRUE


# build 2x2 contingency tables and run Fisher's tests
tabList <- lapply(geneList_present, function(g) {
  table(
    Set = factor(names(gene_status) %in% g, levels = c(FALSE, TRUE)),
    DEG = factor(gene_status, levels = c(FALSE, TRUE))
  )
})

enrichList <- lapply(tabList, fisher.test)

# Extract odds ratios, p-values, and number of DE genes per gene set
enrich_df <- data.frame(
  OR     = sapply(enrichList, function(x) x$estimate),
  Pval   = sapply(enrichList, function(x) x$p.value),
  NumSig = sapply(tabList, function(tbl) tbl[2, 2])
)

rownames(enrich_df) <- names(geneList_present)
enrich_df$log2OR <- log2(enrich_df$OR)
enrich_df$Layer  <- "L4/5"

# view results
head(enrich_df)
# #Model4
#                                    OR      Pval NumSig     log2OR Layer
# Gene_SFARI_all              0.7472781 0.7094056      6 -0.4202828  L4/5
# Gene_SFARI_high             0.5810980 0.7775493      2 -0.7831467  L4/5
# Gene_SFARI_syndromic        1.7630440 0.3203676      2  0.8180685  L4/5
# Gene_Satterstrom_ASC33.2014 0.0000000 1.0000000      0       -Inf  L4/5
# Gene_Satterstrom_SSC27.2014 0.0000000 1.0000000      0       -Inf  L4/5
# Gene_Satterstrom_ASC65.2015 0.0000000 1.0000000      0       -Inf  L4/5

#Model6
#                                      OR         Pval NumSig     log2OR Layer
# Gene_SFARI_all                0.7939900 0.7234880939      7 -0.3328072  L4/5
# Gene_SFARI_high               0.5261312 0.5923013793      2 -0.9265054  L4/5
# Gene_SFARI_syndromic          2.4361310 0.1339232136      3  1.2845917  L4/5
# Gene_Satterstrom_ASC33.2014   0.0000000 1.0000000000      0       -Inf  L4/5
# Gene_Satterstrom_SSC27.2014   0.0000000 1.0000000000      0       -Inf  L4/5
# Gene_Satterstrom_ASC65.2015   0.0000000 1.0000000000      0       -Inf  L4/5
# Gene_Satterstrom_ASC102.2018  0.0000000 0.6344523804      0       -Inf  L4/5
# Gene_Satterstrom_ASD53        0.0000000 1.0000000000      0       -Inf  L4/5
# Gene_Satterstrom_DDID49       0.0000000 1.0000000000      0       -Inf  L4/5
# DE_PE_ASD.Up                  2.7878251 0.0007965795     15  1.4791400  L4/5
# DE_PE_ASD.Down                0.7432321 0.5835129593      6 -0.4281154  L4/5
# TWAS_PE_ASD.Up                0.0000000 1.0000000000      0       -Inf  L4/5
# TWAS_PE_ASD.Down             11.5251789 0.0944156272      1  3.5267172  L4/5


DEG_MolCas_sets <- list(
    Model4_Up = deg_model4 |> filter(Regulation == "Upregulated") |> pull(gene_name),
    Model4_Down = deg_model4 |> filter(Regulation == "Downregulated") |> pull(gene_name),
    Mol_Cas_Up = df_de_genes |> filter(Regulation == "Upregulated") |> pull(gene_name),
    Mol_Cas_Down = df_de_genes |> filter(Regulation == "Downregulated") |> pull(gene_name)
)

p <- ggvenn(
    DEG_MolCas_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 100, 100, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "deg_Mol_Cas_4way_model4_fdr1.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)

#############



#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
