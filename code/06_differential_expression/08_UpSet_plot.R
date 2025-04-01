## script for comaing different ASD datasets: Satterstrom, SFARI, Mol Cascades along with significant genes from HumanPilot and spatialDLPFC datasets.
## Also checking with exluded  genes and  other genes with excluded probes from 10X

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
    "Other Genes With Excluded Probes" = other_gene_ensembl_list,
    "Excluded Genes" = excluded_gene_ensembl_list,
    "Molecular Cascades paper" = na.omit(df_de_genes_matched$gene_id),
    "Significant Genes HumanPilot" = sig_genes$ensembl,
    "Significant Genes spatialDLPFC k09" = sig_genes_spatialDLPFC$ensembl,
    "Significant Genes spatialDLPFC k16" = sig_genes_spatialDLPFC_k16$ensembl,
    "Significant Genes DLPFC_ASD k16" = sig_genes_asd_k16$ensembl,
    "DLPFC_ASD DEGs Model 5 k12" = genes_model5_k12,
    "DLPFC_ASD DEGs Model 7 k12" = genes_model7_k12,
    "Gene_Satterstrom_all" = all_Satterstrom_genes,
    "Gene_SFARI_all" = na.omit(all_SFARI_genes)

)

# Create a binary presence-absence matrix
upset_data <- fromList(gene_sets)

p <- file.path(plot_dir, "UpSet_Plot_rearranged_sets.pdf")

# Open the PDF device
pdf(p, width = 15, height = 10)

# Create the UpSet plot
upset(upset_data,
      sets = names(gene_sets),
      keep.order = T,
      sets.bar.color = "steelblue",
      text.scale = 1.2)

# Close the PDF device
dev.off()



### Box Plot ###
# Adapted from https://github.com/LieberInstitute/Habenula_Visium/blob/aad1dfdc3720dac1873aeb96a5468cf8d1c1b982/code/09_HD_cell_level/registration_banksy/04_bad_probes.R#L90-L141
# Calculate the proportion of bad genes in each gene set
# Correct mapping of gene sets
bad_genes <- gene_sets[["Other Genes With Excluded Probes"]]
very_bad_genes <- gene_sets[["Excluded Genes"]]

# Remove "Excluded Genes" and "Other Genes With Excluded Probes" from gene_sets
gene_sets <- gene_sets[setdiff(names(gene_sets), c("Excluded Genes", "Other Genes With Excluded Probes"))]

#prepare data for boxplots
sig_genes_grouped <- sig_genes |> group_by(test) |> summarise(genes = list(ensembl))
sig_genes_spatialDLPFC_grouped <- sig_genes_spatialDLPFC |> group_by(test) |> summarise(genes = list(ensembl))
sig_genes_spatialDLPFC_k16_grouped <- sig_genes_spatialDLPFC_k16 |> group_by(test) |> summarise(genes = list(ensembl))
sig_genes_asd_k16_grouped <- sig_genes_asd_k16 |> group_by(test) |> summarise(genes = list(ensembl))

# Grouping Molecular Cascades by cell type
mol_cascades_grouped <- df_de_genes_matched |>
    na.omit() |>
    group_by(test=cell_type) |>
    summarise(genes = list(gene_id))

asd_exome_geneList_grouped <- bind_rows(lapply(names(asd_exome_geneList), function(group_name) {
  tibble(
    test = group_name,
    genes = list(asd_exome_geneList[[group_name]])
  )
}))
asd_sfari_geneList_grouped <- bind_rows(lapply(names(asd_sfari_geneList), function(group_name) {
  tibble(
    test = group_name,
    genes = list(asd_sfari_geneList[[group_name]])
  )
}))

# Define structured gene set list
gene_set_list <- list(
    "Significant Genes HumanPilot" = sig_genes_grouped,
    "Significant Genes spatialDLPFC k09" = sig_genes_spatialDLPFC_grouped,
    "Significant Genes spatialDLPFC k16" = sig_genes_spatialDLPFC_k16_grouped,
    "Significant Genes DLPFC_ASD k16" = sig_genes_asd_k16_grouped,
    "Gene_Satterstrom" = asd_exome_geneList_grouped,
    "Gene_SFARI" = asd_sfari_geneList_grouped,
    "Molecular Cascades" = mol_cascades_grouped
)

# Expected proportions at random
int_df <- tibble(
    badness = c("prop_bad", "prop_very_bad"),
    prop = c(length(bad_genes) / nrow(spe), length(very_bad_genes) / nrow(spe))
)


plot_df <- bind_rows(
    lapply(names(gene_set_list), function(set_name) {
        # Extract the current gene set grouped by 'test'
        group_data <- gene_set_list[[set_name]]

        # Check if 'genes' column is empty or has no entries
        if (nrow(group_data) == 0 || all(sapply(group_data$genes, length) == 0)) {
            # If no genes are present, return an empty tibble
            return(tibble(set = set_name, group = NA, badness = NA, prop = NA))
        }

        # Calculate proportions for each group within the gene set
        group_proportions <- bind_rows(
            lapply(1:nrow(group_data), function(i) {
                group_name <- group_data$test[i]
                genes <- group_data$genes[[i]]

                # Only calculate if genes exist in the list for the group
                if (length(genes) > 0) {
                    # Calculate proportions of bad and very bad genes in the group
                    prop_bad <- length(which(genes %in% bad_genes)) / length(genes)
                    prop_very_bad <- length(which(genes %in% very_bad_genes)) / length(genes)

                    # Create a tibble for this group and its proportions
                    tibble(
                        set = set_name,
                        group = group_name,
                        prop_bad = prop_bad,
                        prop_very_bad = prop_very_bad
                    )
                } else {
                    # If no genes, return an empty tibble for this group
                    tibble(
                        set = set_name,
                        group = group_name,
                        prop_bad = NA,
                        prop_very_bad = NA
                    )
                }
            })
        )

        # Pivot data to long format for plotting (badness as a separate column)
        group_proportions_long <- group_proportions %>%
            pivot_longer(
                cols = c("prop_bad", "prop_very_bad"),
                names_to = "badness",
                values_to = "prop"
            )

        return(group_proportions_long)
    })
)

# View the structure of the final plot_df
str(plot_df)

plot_df_filtered <- plot_df %>% filter(!is.na(badness))

# Plot the proportions using ggplot2
p <- ggplot(plot_df_filtered, aes(x = set, y = prop, color = set)) +
    geom_boxplot(outlier.shape = NA) +  # Boxplot without outliers
    geom_jitter(width = 0.2, alpha = 0.7) +  # Add jitter for individual points
    geom_hline(data = int_df, aes(yintercept = prop), linetype = "dashed", color = "black") +  # Horizontal line across both facets
    coord_cartesian(ylim = c(0, max(plot_df_filtered$prop, na.rm = TRUE))) +  # Limit the y-axis for better readability
    guides(color = "none") +  # Remove color legend
    theme_bw(base_size = 12) +  # Set a clean theme
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +  # Rotate x-axis labels
    labs(x = "Gene Set", y = "Prop. Genes w/ Bad Probes") +
    facet_wrap(~badness, labeller = as_labeller(c("prop_bad" = "Bad Genes", "prop_very_bad" = "Very Bad Genes")))

# Save the plot
ggsave(file.path(plot_dir, "gene_set_bad_probes.pdf"), p, width = 12, height = 6)


### Venn Diagram ###
# Function to get DEGs for all domains
get_all_de_genes <- function(de_results, threshold) {
    all_genes <- data.frame(test = character(), genes = character(), stringsAsFactors = FALSE)

    for (label in names(de_results)) {
        is_de <- decideTestsPerLabel(de_results, threshold = threshold)
        genes_up <- na.omit(rownames(is_de)[is_de[, label] == 1])
        genes_down <- na.omit(rownames(is_de)[is_de[, label] == -1])
        genes <- c(de_results[[label]][genes_up, "gene_id"], de_results[[label]][genes_down, "gene_id"])

        if (length(genes) > 0) {
            all_genes <- rbind(all_genes, data.frame(test = label, genes = genes, stringsAsFactors = FALSE))
        }
    }

    return(all_genes)
}

# Get DEGs for both models across all 12 domains
genes_model5_k12 <- get_all_de_genes(de_results_5_k12, 0.2)
genes_model7_k12 <- get_all_de_genes(de_results_7_k12, 0.2)

set_domain_genes <- unique(unlist(
    c(
        sig_genes_grouped$genes,
        sig_genes_spatialDLPFC_grouped$genes,
        sig_genes_spatialDLPFC_k16_grouped$genes,
        sig_genes_asd_k16_grouped$genes
    )
))

set_cases_vs_controls <- unique(na.omit(unlist(
    c(
        asd_sfari_geneList_grouped$genes,
        asd_exome_geneList_grouped$genes,
        mol_cascades_grouped$genes,
        genes_model5_k12$genes,
        genes_model7_k12$genes
    )
)))

probe_set_path <- "/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/raw-data/sample_info/"
probe_set_file <-read.csv(file.path(probe_set_path, "Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv"), skip=5)

probe_set_genes <- (unique(subset(probe_set_file, included)$gene_id))
length(probe_set_genes)

### Habenula Domain Genes ###
## Adapt code from https://github.com/LieberInstitute/Habenula_Visium/blob/b5853bf3529697f3483e52191cba24496c02de8c/code/09_HD_cell_level/registration_banksy/04_bad_probes.R#L14-L33
hb_domain_genes_path <- "/dcs04/lieber/lcolladotor/Habenula_R01_LIBD4270/Habenula_Visium"
banksy_model_path = file.path(
    hb_domain_genes_path, 'processed-data', '09_HD_cell_level', 'registration_banksy',
    'modeling_results', '1.rds'
)
ficture_model_path = file.path(
    hb_domain_genes_path, 'processed-data', '10_HD_bin_level', 'ficture_harmony',
    'modeling_results', 'library_normalized.rds'
)
bs_model_path = file.path(
    hb_domain_genes_path, "processed-data", "05_layer_differential_expression",
    "modeling_results_BS", "modeling_results_BayesSpace_k09.Rdata"
)
sn_fine_model_path = file.path(
    hb_domain_genes_path, "processed-data", "05_snRNA-seq_model_stats",
    "enrichment_final_Annotations.rds"
)
sn_broad_model_path = file.path(
    hb_domain_genes_path, "processed-data", "05_snRNA-seq_model_stats",
    "enrichment_final_Annotations_broad.rds"
)

## function to clean Habenula model results
clean_model_results = function(model_results, method_name) {
    model_results = model_results |>
         as_tibble() |>
        select(ensembl, matches('^fdr_')) |>
        pivot_longer(
            cols = matches('^fdr_'), names_prefix = "fdr_",
            names_to = 'cluster', values_to = 'fdr'
        ) |>
        filter(fdr < 0.05) |>
        mutate(method = method_name)

    return(model_results)
}

model_results_list = list()
model_results_list[['Banksy']] = clean_model_results(
    readRDS(banksy_model_path)$enrichment, 'Banksy'
)
model_results_list[['FICTURE']] = clean_model_results(
    readRDS(ficture_model_path)$enrichment, 'FICTURE'
)
model_results_list[['BayesSpace']] = clean_model_results(
    get(load(bs_model_path))$enrichment, 'BayesSpace'
)
model_results_list[['snRNA-seq Fine']] = clean_model_results(
    readRDS(sn_fine_model_path), 'snRNA-seq Fine'
)
model_results_list[['snRNA-seq Broad']] = clean_model_results(
    readRDS(sn_fine_model_path), 'snRNA-seq Broad'
)

gene_sets = lapply(
    model_results_list,
    function(x) {
        x |>
            group_by(cluster) |>
            slice_head(n = 100) |>
            pull(ensembl)
    }
)
Hb_domain_gene_set = unique(unlist(gene_sets))


generate_venn <- function(set1, set2, name1, name2, color, filename, plot_dir, inverted = FALSE) {
  venn.diagram(
    x = list(set1, set2),
    category.names = c(name1, name2),
    filename = file.path(plot_dir, filename),
    fill = color,  # Custom fill colors
    cat.fontface = "bold",
    cat.default.pos = 'text',
    inverted = inverted,
    margin = 0.1,
    ext.text = FALSE,
    disable.logging = TRUE
  )
}

# Generate the four Venn diagrams
generate_venn(bad_genes, set_domain_genes, "Other Genes\n", "Domain Genes\n", c("orange", "darkgreen"), "V1_bad_vs_domain.png", plot_dir, inverted = TRUE)
generate_venn(bad_genes, set_cases_vs_controls, "Other Genes\n", "ASD Cases vs Controls\n", c("orange", "blue"), "V2_bad_vs_cases.png", plot_dir)
generate_venn(very_bad_genes, set_domain_genes, "Excluded\n", "Domain Genes\n", c("red", "darkgreen"), "V3_very_bad_vs_domain.png", plot_dir)
generate_venn(very_bad_genes, set_cases_vs_controls, "Excluded\n", "ASD Cases vs Controls\n", c('red', "blue"), "V4_very_bad_vs_cases.png", plot_dir)

# Generate 3 venn diagrams comparing to 18085 probeset genes
generate_venn(probe_set_genes, set_cases_vs_controls, "Probe-set Genes\n", "ASD Cases vs Controls\n", c("rosybrown", "blue"), "V5_probeset_vs_cases.png", plot_dir)
generate_venn(probe_set_genes, set_domain_genes, "Probe-set Genes\n", "Domain Genes\n", c('rosybrown', "darkgreen"), "V6_probeset_vs_domain.png", plot_dir)
generate_venn(probe_set_genes, Hb_domain_gene_set, "Probe-set Genes\n", "Domain Genes\n", c('rosybrown', "green"), "V7_probeset_vs_Hbdomain.png", plot_dir)
