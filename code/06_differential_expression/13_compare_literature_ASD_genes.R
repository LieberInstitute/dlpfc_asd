## script for comparing different ASD datasets: Satterstrom, SFARI, Mol Cascades

library("spatialLIBD")
library("ggplot2")
library("readxl")
library("tidyverse")
library("tibble")
library("UpSetR")
library("ComplexHeatmap")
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

## gene universe:
# use spatialLIBD::gene_set_enrichment(): https://github.com/LieberInstitute/spatialLIBD/pull/44
modeling_results_asd <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "test_probeset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "modeling_results-BayesSpace_PCA_Harmony_k12.rds"
    ))
# modeling_results_asd
names(modeling_results_asd)

# de_results_4_k12 <- readRDS( file.path(input_dir, paste0("de_results_4_k12.rds")))
# de_results_6_k12 <- readRDS( file.path(input_dir, paste0("de_results_6_k12.rds")))
# de_results_4_k12_D08 <- de_results_4_k12$Sp12D08
# de_results_6_k12_D08 <- de_results_6_k12$Sp12D08
# gene_universe_4_k12_D08 <- de_results_4_k12_D08[!is.na(de_results_4_k12_D08$PValue), ]$gene_id
# gene_universe_6_k12_D08 <- de_results_6_k12_D08[!is.na(de_results_6_k12_D08$PValue), ]$gene_id
#length(unique(gene_universe_4_k12_D08)) = length(unique(gene_universe_6_k12_D08)) =11448

#########################################
## read ASD DEGs at FDR 10% in Sp12D08 ##
#########################################
deg_model4 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model4_k12_fdr1.csv"), stringsAsFactors = FALSE)
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr1.csv"), stringsAsFactors = FALSE)
asd_deg_List <- list(
    Model4_Up = deg_model4 |> filter(Regulation == "Upregulated")|> pull(EnsemblID),
    Model4_Down = deg_model4 |> filter(Regulation == "Downregulated")|> pull(EnsemblID),
    Model6_Up = deg_model6 |> filter(Regulation == "Upregulated")|> pull(EnsemblID),
    Model6_Down = deg_model6 |> filter(Regulation == "Downregulated")|> pull(EnsemblID)
)

# asd_deg_enrichment <- gene_set_enrichment(
#     gene_list = asd_deg_List,
#     modeling_results = modeling_results_asd,
#     model_type = "enrichment"
#     #fdr_cut = 0.05, default is 0.1
# )
# sum(modeling_results_asd$enrichment$ensembl %in% asd_deg_List[[1]]$EnsemblID)  # How many are in universe
# with(modeling_results_asd$enrichment, sum(ensembl %in% asd_deg_List[[1]]$EnsemblID & fdr_Sp12D08 < 0.1 & t_stat_Sp12D08 > 0))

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

asd_exome_enrichment <- gene_set_enrichment(
    gene_list = asd_exome_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)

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

asd_sfari_enrichment <- gene_set_enrichment(
    gene_list = asd_sfari_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)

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

pe_enrichment <- gene_set_enrichment(
    gene_list = pe_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)

#################
## brainseq  #### check the file location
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

## warning Gene list with n < 25 may have insufficent power for enrichment analysis
twas_asd_enrichment <- gene_set_enrichment(
    gene_list = twas_asd_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)

##########################################
### DEGs from Molecular Cascades paper ###
##########################################
file_path <- here("processed-data", "06_differential_expression", "05_qvalue")
df_cluster_marker <- read_excel(here(file_path,"Data_S1_CELLTYPE-SPECIFIC_RAW_DEG.xlsx"), skip =1)
# correct column names
# use package nme to avoid conflicts
df_cluster_marker <- df_cluster_marker |> dplyr::rename(gene_name = gene, cell_type = `CELL TYPE`)
df_de_genes <- df_cluster_marker |>
    dplyr::filter(FDR_pVal_ASD_vs_CTL < 0.05 & abs(logFC_ASD_vs_CTL) >= 0.2 & pVal_ASD_vs_CTL < 0.001) |>
    distinct(gene_name, .keep_all = TRUE) ## additional criteria from github

spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))

rowdata_df <- as.data.frame(rowData(spe))
# remove invalid gene names (dates, numbers)
df_de_genes <- df_de_genes |>
    filter(!grepl("^[0-9/]+$", gene_name))
# remove isoforms
df_de_genes$gene_name <- gsub("\\..*", "", df_de_genes$gene_name)
df_de_genes <- df_de_genes |>
    distinct(gene_name, .keep_all = TRUE)

df_de_genes <- df_de_genes |> mutate(Regulation = ifelse(logFC_ASD_vs_CTL > 0, "Upregulated",
                             ifelse(logFC_ASD_vs_CTL < 0, "Downregulated", NA)))

# Match gene names and get corresponding gene IDs
df_de_genes_matched <- df_de_genes |>
    left_join(rowdata_df[, c("gene_name", "gene_id")], by = "gene_name")

length(df_de_genes_matched|>pull(gene_id)|>unique()) #3928

Mol_Cascades <- list(
    Mol_Cas_Up = df_de_genes_matched |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    Mol_Cas_Down = df_de_genes_matched |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)

Mol_cascades_enrichment <- gene_set_enrichment(
    gene_list = Mol_Cascades,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)

###############
### combine ###
###############
## gene list ##
enrichment_results = bind_rows(
    #asd_deg_List,
    #birnbaum_geneList,
	asd_sfari_enrichment,
	asd_exome_enrichment,
    pe_enrichment,
    #bs2_geneList,
    #ds_geneList,
	twas_asd_enrichment,
    Mol_cascades_enrichment
) ##include all domains

# create a lookup table with just the mapping
lookup <- hp_k12 |>
    select(cluster, layer_combo)

# join and replace the 'test' column
en_re <- enrichment_results |>
    left_join(lookup, by = c("test" = "cluster")) |>
    mutate(test = layer_combo) |>
    select(-layer_combo)

## add bar plot annotations for number of enriched genes from layers
sig_genes <- sig_genes_extract(
    #n=100,
    modeling_results = modeling_results_asd,
    model_type = names(modeling_results_asd)[2],
    reverse = FALSE,#default
    sce_layer = fetch_data(type = "sce_layer")
)
# join and replace the 'test' column
sig_gene_labels <- sig_genes |>
    left_join(lookup, by = c("test" = "cluster")) |>
    mutate(test = layer_combo) |>
    select(-layer_combo)

sig_gene_labels <- sig_gene_labels[sig_gene_labels$fdr < 0.1, ]
n_sig_model <- as.list(table(sig_gene_labels$test)) #for row barplots

## use spatialLIBD::gene_set_enrichment_plot()
unique(enrichment_results$ID)
nested_list = list(
	asd_sfari_geneList,
	asd_exome_geneList,
    pe_geneList,
	twas_asd_geneList,
    Mol_Cascades
)
flat_list <- unlist(nested_list, recursive = FALSE)
p <- gene_set_enrichment_plot(
    enrichment = en_re,
    plot_SetSize_bar = TRUE,
    gene_list_length = lapply(flat_list, length),
   # model_sig_length = n_sig_model ##error
)
class(p)
# [1] "Heatmap"
# attr(,"package")
# [1] "ComplexHeatmap"
plot_file <- file.path(plot_dir, "asd_enrichment_OR2.pdf")
pdf(file = plot_file, width = 8, height = 8)
print(p)
dev.off()

# # filter each gene set to only include genes in the universe
# geneList_present <- lapply(geneList, function(g) {
#   g <- g[!is.na(g)]
#   intersect(g, gene_universe_6_k12_D08)
# })
#
# deg_genes <- deg_model6$EnsemblID
# # Gene universe: all tested genes for Sp12D08 with non-NA PValue
# gene_universe <- gene_universe_6_k12_D08
#
# # creating named logical vector indicating DEG status for each gene in universe
# gene_status <- setNames(rep(FALSE, length(gene_universe)), gene_universe)
# gene_status[deg_genes] <- TRUE
#
#
# # build 2x2 contingency tables and run Fisher's tests
# tabList <- lapply(geneList_present, function(g) {
#   table(
#     Set = factor(names(gene_status) %in% g, levels = c(FALSE, TRUE)),
#     DEG = factor(gene_status, levels = c(FALSE, TRUE))
#   )
# })
#
# enrichList <- lapply(tabList, fisher.test)
#
# # Extract odds ratios, p-values, and number of DE genes per gene set
# enrich_df <- data.frame(
#   OR     = sapply(enrichList, function(x) x$estimate),
#   Pval   = sapply(enrichList, function(x) x$p.value),
#   NumSig = sapply(tabList, function(tbl) tbl[2, 2])
# )
#
# rownames(enrich_df) <- names(geneList_present)
# enrich_df$log2OR <- log2(enrich_df$OR)
# enrich_df$Layer  <- "L4/5"
#
# view results
# head(enrich_df)


# big_sets <- list(
#     asd_deg_List,
#     asd_exome_geneList,
#     lapply(asd_sfari_geneList, na.omit),
#     lapply(pe_geneList, na.omit),
#     twas_asd_geneList
# )
# group_colors <- c("black", "firebrick1", "darkblue", "darkgreen", "gold")
# names(group_colors) <- names(big_sets)

#### UpSet plot #####
# deg_sets <- c(
#     asd_exome_geneList,
#     lapply(asd_sfari_geneList, na.omit),
#     lapply(pe_geneList, na.omit),
#     twas_asd_geneList,
#     asd_deg_List
# )
deg_sets <- c(
    asd_deg_List,
    lapply(asd_sfari_geneList, na.omit),
    asd_exome_geneList,
    lapply(pe_geneList, na.omit),
    twas_asd_geneList
)
#check if any NA still exists
any(sapply(deg_sets, function(x) any(is.na(x)))) #FALSE
# p <- file.path(plot_dir, "try.pdf")
p <- file.path(plot_dir, "UpSet_plot_ASD_DEGs_vs_lit_DEGs.pdf")
pdf(p, width = 15, height = 10)
upset_data <- fromList(deg_sets)
upset(
    upset_data,
    sets = rev(names(deg_sets)), #reverse to get desired order #names(deg_sets)
    keep.order = T,
    order.by = "freq",
    #nintersects = 40,
)
dev.off()

## UpSet() from ComplexHeatmap
a<-make_comb_mat(deg_sets)
set_group_index <- c(
    rep(1, 4), # first 4 sets belong to group 1 (black)
    rep(2, 6), # next 6 sets group 2 (firebrick1)
    rep(3, 3), # next 3 sets group 3 (darkblue)
    rep(4, 2), # next 2 set group 4 (darkgreen)
    rep(5, 2)           # next 2 set group 5 (gold)
)

group_colors <- c("black", "firebrick1", "darkblue","gold", "darkgreen")
set_colors <- group_colors[set_group_index]
set_names=names(deg_sets)
p <- file.path(plot_dir, "UpSet_complex.pdf")
pdf(p, width = 15, height = 10)
UpSet(a,set_order = set_names, top_annotation = upset_top_annotation(a, add_numbers = TRUE),
    right_annotation = upset_right_annotation(a, add_numbers = TRUE,gp = gpar(fill = set_colors)))
dev.off()

## 4 way venn diagrams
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


# deg_sets_lit <- c(
#     lapply(asd_sfari_geneList, na.omit),
#     asd_exome_geneList,
#     lapply(pe_geneList, na.omit),
#     twas_asd_geneList
# )
# names(deg_sets_lit) <- make.names(names(deg_sets_lit), unique = TRUE)
# pdf("venn_lit_plots.pdf", width = 10, height = 10)
#
# for (deg_name in names(asd_deg_List)) {
#   for (ext_name in names(deg_sets_lit)) {
#     venn_data <- list(
#       ASD_DEG = asd_deg_List[[deg_name]],
#       Literature = deg_sets_lit[[ext_name]]
#     )
#     p <- ggvenn(venn_data, show_percentage = FALSE) +
#       ggtitle(paste(deg_name, "vs", ext_name))
#     print(p)
#   }
# }
#
# dev.off()
#
# pdf("venn_model4_model6_vs_literature.pdf", width = 10, height = 10)
# # Model 4: compare Up and Down together with each literature list
# for (ext_name in names(deg_sets_lit)) {
#   venn_data <- list(
#     Model4_Up = asd_deg_List$Model4_Up,
#     Model4_Down = asd_deg_List$Model4_Down,
#     Literature = deg_sets_lit[[ext_name]]
#   )
#   p <- ggvenn(venn_data, show_percentage = FALSE) +
#     ggtitle(paste("Model4_Up/Down vs", ext_name))
#   print(p)
# }
#
# # Model 6: compare Up and Down together with each literature list
# for (ext_name in names(deg_sets_lit)) {
#   venn_data <- list(
#     Model6_Up = asd_deg_List$Model6_Up,
#     Model6_Down = asd_deg_List$Model6_Down,
#     Literature = deg_sets_lit[[ext_name]]
#   )
#   p <- ggvenn(venn_data, show_percentage = FALSE) +
#     ggtitle(paste("Model6_Up/Down vs", ext_name))
#   print(p)
# }
#
# dev.off()


#############



#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
