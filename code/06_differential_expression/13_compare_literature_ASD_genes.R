## script for comparing different ASD datasets: Satterstrom, SFARI, Mol Cascades
## keep this for enrichment plot only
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
#data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")
dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"
dir_lit <- here("processed-data","06_differential_expression", "literature_files")
plot_dir <- here("plots", "06_differential_expression", "13_lit_ASD_genes")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
data_dir_SpD <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")

data_dir_vmf <- here("processed-data", "06_differential_expression", "09_GO","post_drop")

# Get the SLURM array task ID
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# test interactively :
task_id <- 1#2 #1 #3

# Define your groups in the order of SLURM array
groups <- c("NTC", "ASD", "postdrop")  # extend if more groups
pseudo_groups <- c("SpD_ctrl","SpD_asd", "SpD")
plot_groups <- c("NTC", "ASD", "bothDx")
# Pick the group for this task
group <- groups[task_id]
pseudo_group <- pseudo_groups[task_id]
plot_group <- plot_groups[task_id]

# Construct the file path dynamically
file_name <- paste0("modeling_results_", group, ".rds")
pseudo_file_name <- paste0("postdrop_spe_pseudobulk_only_", pseudo_group, ".rds")
plot_file_name <- paste0("modeling_asd_enrichment_OR_", plot_group, "_FDR05_nAll.pdf")

modeling_results_asd <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        file_name #"modeling_results_postdrop.rds" ##both Dx groups
    ))
# modeling_results_asd
names(modeling_results_asd)
# for bar plot rows
asd_layer <- readRDS(here(data_dir_SpD, pseudo_file_name))

sig_genes_asd_k11 <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_asd,
    model_type = names(modeling_results_asd)[2], ### use results from ASD dataset
    reverse = FALSE,
    sce_layer = asd_layer
)
# avoid overwriting # file already saved
# write.csv(sig_genes_asd_k11,
#     here(data_dir_vmf, "sig_genes_asd_postdrop.csv"),row.names = FALSE)

vmf_results <- read_excel(here(data_dir_vmf, "i_vlmf_DGE_results_all.xlsx"))
colnames(vmf_results) <- sub("^vlmf_", "", colnames(vmf_results))
vmf_results$cluster <- factor(vmf_results$cluster, levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM"))

# split by layer cluster
vmf_list <- split(vmf_results, vmf_results$cluster)

# list elements follow the order of the factor levels
names(vmf_list)
# [1] "Vasc" "L1"   "L2"   "L3"   "L4"   "L5a"  "L5b"  "L6"   "SWM"  "DWM"

colnames(vmf_list$L5a)
# [1] "cluster"   "gene_id"   "gene_name" "gene_type" "logFC"     "AveExpr"   "t"
# "P.Value"   "adj.P.Val" "B"

# vmf_list_original <- vmf_list
#
# vmf_list <- lapply(vmf_list_original, function(df) {
#   df[df$t > 0 & df$adj.P.Val < 0.05, ]
# })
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
        c("ASD53", "DDID49")], 2,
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
    model_type = "enrichment",
    fdr_cut = 0.05
)

###############
#### SFARI #####
###############
### SFARI 2026 ###
asd_sfari <- read.csv(here(dir_lit, "SFARI-Gene_genes_03-14-2026release_03-19-2026export.csv"))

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
    model_type = "enrichment",
    fdr_cut = 0.05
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
    model_type = "enrichment",
    fdr_cut = 0.05
)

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
    model_type = "enrichment",
    fdr_cut = 0.05
)

##########################################
### DEGs from Molecular Cascades paper ###
##########################################
df_cluster_marker <- read.csv(here(dir_lit,"DATA_S1_CELLTYPE_DEG_FILTERED.csv"))
# correct column names
# use package nme to avoid conflicts
df_cluster_marker <- df_cluster_marker |> dplyr::rename(gene_name = gene, cell_type = `CELL.TYPE`)
df_cluster_marker |> count(cell_type)
# paper_counts <- read_xlsx(here(dir_lit, "recount_DEG.xlsx"))
# paper_counts <- paper_counts |> dplyr::rename(cell_type = `CELL TYPE`)
df_de_genes <- df_cluster_marker |>
    dplyr::filter(FDR_pVal_ASD_vs_CTL < 0.05 & abs(logFC_ASD_vs_CTL) >= 0.2 & pVal_ASD_vs_CTL < 0.001) |>
    distinct(gene_name, .keep_all = TRUE) ## additional criteria from github
df_de_genes |> count(cell_type)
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
#df_de_genes_matched |> pull(gene_id)->unique()->count(cell_type)

Mol_Cascades <- list(
    Mol_Cas_Up = df_de_genes_matched |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    Mol_Cas_Down = df_de_genes_matched |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)

Mol_cascades_enrichment <- gene_set_enrichment(
    gene_list = Mol_Cascades,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

##########################################
### DEGs from Broad Transcriptome 2022 ###
##########################################
whole_cortex <- read_xlsx(here(dir_lit, "41586_2022_5377_MOESM5_ESM.xlsx"), sheet = 2)
whole_cortex_geneList <- list(
    WholeCortex_ASD_Up = whole_cortex |> filter(WholeCortex_ASD_FDR<0.05 & WholeCortex_ASD_logFC >0) |> pull(ensembl_gene_id)|>unique(),
    WholeCortex_ASD_Down = whole_cortex |> filter(WholeCortex_ASD_FDR<0.05 & WholeCortex_ASD_logFC <0) |> pull(ensembl_gene_id)|>unique()
)

whole_cortex_enrichment <- gene_set_enrichment(
    gene_list = whole_cortex_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)


##########################################
### DEGs from Zhang et.al 2023 ###
##########################################
ASD_subtype_I <- read_xlsx(here(dir_lit, "Zhang_et_al.xlsx"), sheet = 2)
ASD_subtype_I_geneList <- list(
    ASD_subtype_I_Up = ASD_subtype_I |> filter(`Change relative to other subtypes` == "up-regulated") |> pull(`Ensemble ID`)|>unique(),
    ASD_subtype_I_Down = ASD_subtype_I |> filter(`Change relative to other subtypes` == "down-regulated") |> pull(`Ensemble ID`)|>unique()
)

ASD_subtype_I_enrichment <- gene_set_enrichment(
    gene_list = ASD_subtype_I_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

ASD_subtype_II <- read_xlsx(here(dir_lit, "Zhang_et_al.xlsx"), sheet = 3)
ASD_subtype_II_geneList <- list(
    ASD_subtype_II_Up = ASD_subtype_II |> filter(`Change relative to other subtypes` == "up-regulated") |> pull(`Ensemble ID`)|>unique(),
    ASD_subtype_II_Down = ASD_subtype_II |> filter(`Change relative to other subtypes` == "down-regulated") |> pull(`Ensemble ID`)|>unique()
)

ASD_subtype_II_enrichment <- gene_set_enrichment(
    gene_list = ASD_subtype_II_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

ASD_subtype_III <- read_xlsx(here(dir_lit, "Zhang_et_al.xlsx"), sheet = 4)
ASD_subtype_III_geneList <- list(
    ASD_subtype_III_Up = ASD_subtype_III |> filter(`Change relative to other subtypes` == "up-regulated") |> pull(`Ensemble ID`)|>unique(),
    ASD_subtype_III_Down = ASD_subtype_III |> filter(`Change relative to other subtypes` == "down-regulated") |> pull(`Ensemble ID`)|>unique()
)

ASD_subtype_III_enrichment <- gene_set_enrichment(
    gene_list = ASD_subtype_III_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)


##########################################
### L5a ###
##########################################
data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")
DEGs_vmf_5a <- read.csv(file = here(data_dir_vmf,"DEG_L5a_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_vmf_5a_geneList <- list(
    vmf_L5a_DEGs_Up = DEGs_vmf_5a |> filter(logFC >0) |> pull(gene_id)|>unique(),
    vmf_L5a_DEGs_Down = DEGs_vmf_5a |> filter(logFC <0) |> pull(gene_id)|>unique()
)
DEGs_vmf_5a_enrichment <- gene_set_enrichment(
    gene_list = DEGs_vmf_5a_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

##########################################
### L4 ###
##########################################
DEGs_vmf_4 <- read.csv(file = here(data_dir_vmf,"DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_vmf_4_geneList <- list(
    vmf_L4_DEGs_Up = DEGs_vmf_4 |> filter(logFC >0) |> pull(gene_id)|>unique(),
    vmf_L4_DEGs_Down = DEGs_vmf_4 |> filter(logFC <0) |> pull(gene_id)|>unique()
)
DEGs_vmf_4_enrichment <- gene_set_enrichment(
    gene_list = DEGs_vmf_4_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

##########################################
### L3 ###
##########################################
DEGs_vmf_3 <- read.csv(file = here(data_dir_vmf,"DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_vmf_3_geneList <- list(
    vmf_L3_DEGs_Up = DEGs_vmf_3 |> filter(logFC >0) |> pull(gene_id)|>unique(),
    vmf_L3_DEGs_Down = DEGs_vmf_3 |> filter(logFC <0) |> pull(gene_id)|>unique()
)
DEGs_vmf_3_enrichment <- gene_set_enrichment(
    gene_list = DEGs_vmf_3_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

##########################################
### LA ###
##########################################
data_dir_LA <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
DEGs_LA <- read.csv(file = here(data_dir_LA,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_LA_geneList <- list(
    LA_DEGs_Up = DEGs_LA |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    LA_DEGs_Down = DEGs_LA |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)
DEGs_LA_enrichment <- gene_set_enrichment(
    gene_list = DEGs_LA_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

##########################################
### unique vmf DEGs 1800 ###
##########################################
data_dir_vmf <- here("processed-data", "06_differential_expression", "09_GO","post_drop")
unique_vmf_DEGs <- read.csv(file = here(data_dir_vmf,"unique_dataset_DEGs_by_cluster.csv"), stringsAsFactors = FALSE)
unique_vmf_DEGs_geneList <- list(
    unique_vmf_DEGs_Up = unique_vmf_DEGs |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    unique_vmf_DEGs_Down = unique_vmf_DEGs |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)
unique_vmf_DEGs_enrichment <- gene_set_enrichment(
    gene_list = unique_vmf_DEGs_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05
)

###############
### combine ###
###############
## gene list ##
enrichment_results = bind_rows(
	asd_sfari_enrichment,
	asd_exome_enrichment,
    pe_enrichment,
#	twas_asd_enrichment,
    Mol_cascades_enrichment,
    whole_cortex_enrichment,
    ASD_subtype_I_enrichment,
    ASD_subtype_II_enrichment,
    ASD_subtype_III_enrichment,
    DEGs_vmf_3_enrichment,
    DEGs_vmf_4_enrichment,
    DEGs_vmf_5a_enrichment,
    DEGs_LA_enrichment,
    unique_vmf_DEGs_enrichment

) ##include all domains

# create a lookup table with just the mapping
# lookup <- hp_k12 |>
#     select(cluster, layer_combo)

# join and replace the 'test' column
en_re <- enrichment_results #|>
    # left_join(lookup, by = c("test" = "cluster")) |>
    # mutate(test = layer_combo) |>
    # select(-layer_combo)
# Define the order
desired_order <- c("Vasc","L1","L2","L3","L4","L5a","L5b","L6","SWM","DWM")

# test' is a factor in that order
en_re$test <- factor(en_re$test, levels = desired_order)
## add bar plot annotations for number of enriched genes from layers
asd_layer #<- readRDS(here(data_dir_SpD, "postdrop_spe_pseudobulk_only_SpD.rds"))


sig_genes <- sig_genes_extract(
    modeling_results = modeling_results_asd,
    model_type = names(modeling_results_asd)[2],
    reverse = FALSE,#default
    sce_layer = asd_layer,
    n = nrow(asd_layer) #100
)
# join and replace the 'test' column
sig_gene_labels <- sig_genes #|>
    # left_join(lookup, by = c("test" = "cluster")) |>
    # mutate(test = layer_combo) |>
    # select(-layer_combo)

sig_gene_labels <- sig_gene_labels[sig_gene_labels$fdr < 0.05, ]
n_sig_model <- as.list(table(sig_gene_labels$test)) #for row barplots

## use spatialLIBD::gene_set_enrichment_plot()
unique(enrichment_results$ID)
nested_list = list(
	asd_sfari_geneList,
	asd_exome_geneList,
    pe_geneList,
	#twas_asd_geneList,
    Mol_Cascades,
    whole_cortex_geneList,
    ASD_subtype_I_geneList,
    ASD_subtype_II_geneList,
    ASD_subtype_III_geneList,
    DEGs_vmf_3_geneList,
    DEGs_vmf_4_geneList,
    DEGs_vmf_5a_geneList,
    DEGs_LA_geneList,
    unique_vmf_DEGs_geneList
)
flat_list <- unlist(nested_list, recursive = FALSE)
p <- gene_set_enrichment_plot(
    enrichment = en_re,
    plot_SetSize_bar = TRUE,
    gene_list_length = lapply(flat_list, length),
    model_sig_length = n_sig_model
)
class(p)
# [1] "Heatmap"
# attr(,"package")
# [1] "ComplexHeatmap"
plot_file <- file.path(plot_dir, plot_file_name) #nAll
pdf(file = plot_file, width = 12, height = 8)
print(p)
dev.off()


# #### UpSet plot #####
# # deg_sets <- c(
# #     asd_exome_geneList,
# #     lapply(asd_sfari_geneList, na.omit),
# #     lapply(pe_geneList, na.omit),
# #     twas_asd_geneList,
# #     asd_deg_List
# # )
# deg_sets <- c(
#     asd_deg_List,
#     lapply(asd_sfari_geneList, na.omit),
#     asd_exome_geneList,
#     lapply(pe_geneList, na.omit),
#     twas_asd_geneList,
#     df_sham_ecs_geneList,
#     df_tyssowki_args_geneList,
#     Mol_Cascades
# )
# # Initialize an empty list to store problems
# problems <- list()
#
# # Loop through each gene set
# for (nm in names(deg_sets)) {
#     x <- deg_sets[[nm]]
#
#     # Basic checks
#     has_na <- any(is.na(x))
#     has_empty <- any(x == "")
#     is_not_vector <- !is.vector(x)
#     has_attr <- length(attributes(x)) > 0
#     is_duplicate <- length(unique(x)) < length(x)
#
#     # Store if any issue is found
#     if (has_na ||
#             has_empty || is_not_vector || has_attr || is_duplicate) {
#         problems[[nm]] <- list(
#             has_na = has_na,
#             has_empty = has_empty,
#             is_not_vector = is_not_vector,
#             has_attr = has_attr,
#             is_duplicate = is_duplicate,
#             original_length = length(x),
#             unique_length = length(unique(x))
#         )
#     }
# }
#
# # View all problematic set names
# names(problems) ## these are genes with NA
# # [1] "Gene_SFARI_all"       "Gene_SFARI_high"      "Gene_SFARI_syndromic"
# # [4] "DE_PE_ASD.Up"         "DE_PE_ASD.Down"
#
# deg_sets_clean <- lapply(deg_sets, function(x) {
#   x <- as.character(x)
#   x <- x[!is.na(x) & x != ""]   # Remove NA and empty strings
#   x <- unique(x)                # Keep unique genes
#   attributes(x) <- NULL         # Drop leftover attributes
#   x
# })
#
# #check if any NA still exists
# any(sapply(deg_sets_clean, function(x) any(is.na(x)))) #FALSE
#
# #### UpSet plot ####
# p <- file.path(plot_dir, "update_UpSet_plot_ASD_DEGs_vs_lit_DEGs.pdf")
# pdf(p, width = 15, height = 10)
# upset_data <- fromList(deg_sets_clean)
# upset(
#     upset_data,
#     sets = rev(names(deg_sets_clean)), #reverse to get desired order #names(deg_sets)
#     keep.order = T,
#     order.by = "freq",
#     #nintersects = 40,
# )
# dev.off()
#
# ## UpSet() from ComplexHeatmap
# a<-make_comb_mat(deg_sets_clean)
# set_group_index <- c(
#     rep(1, 4), # first 4 sets belong to group 1 (black)
#     rep(2, 3), # next 3 sets group 2 (firebrick1)
#     rep(3, 6), # next 6 sets group 3 (darkblue)
#     rep(4, 2), # next 2 set group 4 (darkgreen)
#     rep(5, 2),           # next 2 set group 5 (gold)
#     rep(6, 1),
#     rep(7, 1),
#     rep(8, 2)
# )
#
# group_colors <- c("black", "firebrick1", "darkblue","gold", "darkgreen", "skyblue", "darkorange", "lightgreen")
# set_colors <- group_colors[set_group_index]
# set_names=names(deg_sets)
# top_anno <- upset_top_annotation(
#     a,
#     add_numbers = TRUE
# )
#
# right_anno <- upset_right_annotation(
#     a,
#     add_numbers = TRUE,
#     gp = gpar(fill = set_colors, fontsize = 10), # bar fill + number font
#     axis_param = list(gp = gpar(fontsize = 8))
# )
#
# p <- file.path(plot_dir, "update_UpSet_complex.pdf")
# pdf(p, width = 20, height = 8)
# UpSet(a,set_order = set_names, top_annotation = top_anno,
#     right_annotation = right_anno, pt_size = unit(2, "mm"))
# dev.off()
#
# ##### update csv with genes in the literature or not #####
# deg_table <- read.csv(file = here("processed-data", "06_differential_expression","09_GO", "test_probeset","redefine_models", "DEG_summary_with_categories.csv"))
# head(deg_table)
#
# # cleaned list without NA or empty characters
# asd_sfari_geneList <- list(
#   SFARI_all      = deg_sets_clean[["Gene_SFARI_all"]],
#   SFARI_high     = deg_sets_clean[["Gene_SFARI_high"]],
#   SFARI_syndromic= deg_sets_clean[["Gene_SFARI_syndromic"]]
# )
#
# pe_geneList <- list(
#   PE_Up   = deg_sets_clean[["DE_PE_ASD.Up"]],
#   PE_Down = deg_sets_clean[["DE_PE_ASD.Down"]]
# )
#
# twas_asd_geneList <- list(
#   TWAS_Down = deg_sets_clean[["TWAS_PE_ASD.Down"]]
# )
#
# ##check for the presence of DEGs
# deg_table$SFARI_all       <- deg_table$EnsemblID %in% asd_sfari_geneList$SFARI_all
# deg_table$SFARI_high      <- deg_table$EnsemblID %in% asd_sfari_geneList$SFARI_high
# deg_table$SFARI_syndromic <- deg_table$EnsemblID %in% asd_sfari_geneList$SFARI_syndromic
#
# deg_table$PE_Up           <- deg_table$EnsemblID %in% pe_geneList$PE_Up
# deg_table$PE_Down         <- deg_table$EnsemblID %in% pe_geneList$PE_Down
#
# deg_table$TWAS_Down       <- deg_table$EnsemblID %in% twas_asd_geneList$TWAS_Down
#
# write.csv(deg_table, "updated_ASD_DEGs_lit_genes.csv", row.names = FALSE) # fix locastion
#
#
# ## 4 way venn diagrams
# DEG_MolCas_sets <- list(
#     Model6_Up = deg_model6 |> filter(Regulation == "Upregulated") |> pull(gene_name),
#     Model6_Down = deg_model6 |> filter(Regulation == "Downregulated") |> pull(gene_name),
#     Mol_Cas_Up = df_de_genes |> filter(Regulation == "Upregulated") |> pull(gene_name),
#     Mol_Cas_Down = df_de_genes |> filter(Regulation == "Downregulated") |> pull(gene_name)
# )
#
# p <- ggvenn(
#     DEG_MolCas_sets,
#     fill_alpha = 0.3, # default is 0.5
#     text_size = 4,
#     stroke_size = 0.5,
#     set_name_size = 4,
#     show_percentage = FALSE
# )+
#     coord_cartesian(clip = 'off') +
#     theme_void() +
#     theme(
#         plot.margin = margin(50, 100, 100, 50),
#         legend.position = "none",
#         panel.background = element_rect(fill = "white", color = NA),
#         plot.background = element_rect(fill = "white", color = NA)
#     )
# plot_file <- file.path(plot_dir, "deg_Mol_Cas_4way_model6_fdr1.png")
# ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)

##### #TODO:plot for OR plot of ASD DEGs vs literature


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
