## script for comparing different ASD datasets: Satterstrom, SFARI, Mol Cascades along with significant genes from HumanPilot and spatialDLPFC datasets.

library("spatialLIBD")
library("HDF5Array")
library("readxl")
library("UpSetR")
library("ggplot2")
library("grid")
library("dplyr")
library("tidyr")
library("tibble")
library("scran")
library("VennDiagram")
library("here")
library("sessioninfo")

dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"
#if (!dir.exists(input_dir)) dir.create(input_dir, recursive = TRUE)
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "final_dataset")
dir_lit <- here("processed-data","06_differential_expression", "literature_files")
# data_dir <- here("processed-data", "06_differential_expression", "13_lit_ASD_genes", "final_dataset")
# if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "13_lit_ASD_genes", "final_dataset")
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
# sig_genes_grouped <- sig_genes |> group_by(test) |> summarise(genes = list(ensembl))
sig_genes_HumanPilot <- list(HumanPilot=sig_genes |> pull(ensembl))

## spatialDLPFC k=09 ##
modeling_results_spatialDLPFC <- fetch_data(type = "spatialDLPFC_Visium_modeling_results")
sig_genes_spatialDLPFC <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_spatialDLPFC,
    model_type = names(modeling_results)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)
spatialDLPFC_k09 <- list(spatialDLPFC_k09=sig_genes_spatialDLPFC |> pull(ensembl))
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
# load asd data at k =11
modeling_results_asd <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        "modeling_results-BayesSpace_PCA_Harmony_k11.rds"
    ))
# modeling_results_asd
names(modeling_results_asd)

sig_genes_asd_k11 <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_asd,
    model_type = names(modeling_results)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)
head(sig_genes_asd_k11$gene)
head(sig_genes_asd_k11$ensembl)
sig_DLPFC_ASD_k11<- list(sig_DLPFC_ASD_k11=sig_genes_asd_k11 |> pull(ensembl))
sig_genes_asd_k11 |>dplyr::filter(test == "Sp11D07")|> dplyr::filter(gene == "SHANK3")
####################################
### DEGs from ASD k=11, FDR =0.0.05 ###
####################################

vmf_layer3 <- read.csv(file = here(data_dir_DEGs, "i_DEG_L3~Sp11D11_FDR0.05.csv"), stringsAsFactors = FALSE)
vmf_layer4 <- read.csv(file = here(data_dir_DEGs, "i_DEG_L4~Sp11D02_FDR0.05.csv"), stringsAsFactors = FALSE)
vmf_layer54 <- read.csv(file = here(data_dir_DEGs, "i_DEG_L5_4~Sp11D07_FDR0.05.csv"), stringsAsFactors = FALSE)
vmf_layer3$Regulation <- ifelse(vmf_layer3$logFC < 0, "Downregulated", "Upregulated")
vmf_layer4$Regulation <- ifelse(vmf_layer4$logFC < 0, "Downregulated", "Upregulated")
vmf_layer54$Regulation <- ifelse(vmf_layer54$logFC < 0, "Downregulated", "Upregulated")
asd_deg_List <- list(
    L3_Sp11D11_Up = vmf_layer3 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L3_Sp11D11_Down = vmf_layer3 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L4_Sp11D02_Up = vmf_layer4 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L4_Sp11D02_Down = vmf_layer4 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L54_Sp11D07_Up = vmf_layer54 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L54_Sp11D07_Down = vmf_layer54 |> filter(Regulation == "Downregulated")|> pull(gene_id)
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

asd_sfari <- read.csv(here(dir_lit, "SFARI-Gene_genes_07-08-2025release_07-15-2025export.csv"))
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
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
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
#df_de_genes_matched |> pull(gene_id)->unique()->count(cell_type)

Mol_Cascades <- list(
    Mol_Cas_Up = df_de_genes_matched |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    Mol_Cas_Down = df_de_genes_matched |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)

Mol_cascades_enrichment <- gene_set_enrichment(
    gene_list = Mol_Cascades,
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
### Sham vs ECS: Erik Nelson paper ###
##########################################
# these are mouse ensembl ids
df_sham_ecs <- read.csv(here(dir_lit,"df_sham_ecs_human_orthologs_v100.csv"))
df_sham_ecs_geneList <- list(Sham_vs_ECS=df_sham_ecs$Human_Ensembl_ID|> unique())
df_sham_ecs_enrichment <- gene_set_enrichment(
    gene_list = df_sham_ecs_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)

##########################################
### ARG list from Tyssowki et al 2018 ###
##########################################
df_tyssowki_args <- read.csv(here(dir_lit, "df_tyssowki_human_orthologs_v100.csv"))
df_tyssowki_args_geneList <- list(Tyssowki_2018=df_tyssowki_args$Human_Ensembl_ID|> unique())
df_tyssowki_args_enrichment <- gene_set_enrichment(
    gene_list = df_tyssowki_args_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment"
)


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
    twas_asd_geneList,
    df_sham_ecs_geneList,
    df_tyssowki_args_geneList, 
    Mol_Cascades,
    sig_DLPFC_ASD_k11,
    spatialDLPFC_k09,
    sig_genes_HumanPilot
)
# Initialize an empty list to store problems
problems <- list()

# Loop through each gene set
for (nm in names(deg_sets)) {
    x <- deg_sets[[nm]]

    # Basic checks
    has_na <- any(is.na(x))
    has_empty <- any(x == "")
    is_not_vector <- !is.vector(x)
    has_attr <- length(attributes(x)) > 0
    is_duplicate <- length(unique(x)) < length(x)

    # Store if any issue is found
    if (has_na ||
            has_empty || is_not_vector || has_attr || is_duplicate) {
        problems[[nm]] <- list(
            has_na = has_na,
            has_empty = has_empty,
            is_not_vector = is_not_vector,
            has_attr = has_attr,
            is_duplicate = is_duplicate,
            original_length = length(x),
            unique_length = length(unique(x))
        )
    }
}

# View all problematic set names
names(problems) ## these are genes with NA
# [1] "Gene_SFARI_all"       "Gene_SFARI_high"      "Gene_SFARI_syndromic"
# [4] "DE_PE_ASD.Up"         "DE_PE_ASD.Down"

deg_sets_clean <- lapply(deg_sets, function(x) {
    x <- as.character(x)
    x <- x[!is.na(x) & x != ""]   # Remove NA and empty strings
    x <- unique(x)                # Keep unique genes
    attributes(x) <- NULL         # Drop leftover attributes
    x
})

#check if any NA still exists
any(sapply(deg_sets_clean, function(x) any(is.na(x)))) #FALSE

#### UpSet plot ####
p <- file.path(plot_dir, "UpSet_vmf_ASD_DEGs_vs_lit_DEGs_sig_genes.pdf")
pdf(p, width = 15, height = 10)
upset_data <- fromList(deg_sets_clean)
upset(
    upset_data,
    sets = rev(names(deg_sets_clean)), #reverse to get desired order #names(deg_sets)
    keep.order = T,
    order.by = "freq",
    nintersects = 100,
)
dev.off()


##################### venn diagram ################
LA_data_dir_DEGs <- here("processed-data", "06_differential_expression", "03g_layer_adjusted","final_dataset", "with_other_covars")
LA_interaction_deg_file <- here(LA_data_dir_DEGs, "i_DE_interaction_chrM_slope_FDR0.05.csv")
LA_interaction_degs <- read.csv(LA_interaction_deg_file, stringsAsFactors = FALSE)

library("ggvenn")
## 4 way venn diagrams
DEG_iLA_vmf_sets <- list(
    LA_interaction = LA_interaction_degs |> pull(gene_name),
    L3_Sp11D11 = vmf_layer3 |> pull(gene_name),
    L4_Sp11D02 = vmf_layer4 |> pull(gene_name),
    L54_Sp11D07 = vmf_layer54 |> pull(gene_name)
)

p <- ggvenn(
    DEG_iLA_vmf_sets,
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
plot_file <- file.path(plot_dir, "deg_iLA_vmf_fdr0.05.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)
intersections_with_LA <- lapply(
    DEG_iLA_vmf_sets[names(DEG_iLA_vmf_sets) != "LA_interaction"], function(x)
        intersect(DEG_iLA_vmf_sets$LA_interaction, x)
)

LA_no_inter_degs <- read.csv(file = here(LA_data_dir_DEGs,"no_interaction_chrM_slope_FDR0.05.csv"), stringsAsFactors = FALSE)
DEG_LA_vmf_sets <- list(
    LA_no_interaction = LA_no_inter_degs |> pull(gene_name),
    L3_Sp11D11 = vmf_layer3 |> pull(gene_name),
    L4_Sp11D02 = vmf_layer4 |> pull(gene_name),
    L54_Sp11D07 = vmf_layer54 |> pull(gene_name)
)

p <- ggvenn(
    DEG_LA_vmf_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "deg_no_inter_LA_vmf_fdr0.05.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)
LA_no_interaction <- lapply(
    DEG_LA_vmf_sets[names(DEG_LA_vmf_sets) != "LA_no_interaction"], function(x)
        intersect(DEG_LA_vmf_sets$LA_no_interaction, x)
)

LA_dx_only_degs <- read.csv(file = here(LA_data_dir_DEGs,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)
DEG_LA_vmf_sets <- list(
    LA_dx_only = LA_dx_only_degs |> pull(gene_name),
    L3_Sp11D11 = vmf_layer3 |> pull(gene_name),
    L4_Sp11D02 = vmf_layer4 |> pull(gene_name),
    L54_Sp11D07 = vmf_layer54 |> pull(gene_name)
)

p <- ggvenn(
    DEG_LA_vmf_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "deg_dx_only_LA_vmf_fdr0.05.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)
LA_dx_only <- lapply(
    DEG_LA_vmf_sets[names(DEG_LA_vmf_sets) != "LA_dx_only"], function(x)
        intersect(DEG_LA_vmf_sets$LA_dx_only, x)
)


DEG_LA_sets <- list(
    LA_interaction = LA_interaction_degs |> pull(gene_name),
    LA_no_interaction = LA_no_inter_degs |> pull(gene_name),
    LA_dx_only = LA_dx_only_degs |> pull(gene_name)
)


p <- ggvenn(
    DEG_LA_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "deg_LA_models_fdr0.05.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)


################
### UpSet with LA results
##################
degs_LA_sets <- list(
    LA_interaction = LA_interaction_degs |> pull(gene_id),
    LA_no_interaction = LA_no_inter_degs |> pull(gene_id),
    LA_dx_only = LA_dx_only_degs |> pull(gene_id)
)

degs_LA_sets_clean <- lapply(degs_LA_sets, function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  x <- unique(x)
  attributes(x) <- NULL
  x
})

##Append to data_sets_clean
deg_sets_clean <- c(deg_sets_clean, degs_LA_sets_clean)
#### UpSet plot ####
p <- file.path(plot_dir, "UpSet_vmf_ASD_DEGs_vs_lit_DEGs_sig_genes_LA_degs.pdf")
pdf(p, width = 15, height = 15)
upset_data <- fromList(deg_sets_clean)
upset(
    upset_data,
    sets = rev(names(deg_sets_clean)), #reverse to get desired order #names(deg_sets)
    keep.order = T,
    order.by = "freq",
    nintersects = 100,
)
dev.off()
