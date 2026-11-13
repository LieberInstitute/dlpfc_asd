#MAnisha Barse November 2026
## this code uses input file saved from the file 13c_degs_vs_literature_ASD_genes.R

library(dplyr)
library(here)
library(readxl)
library(stringr)
library(tidyr)

data_dir <- here("processed-data", "06_differential_expression", "13_degs_literature_ASD_genes", "offset")
data_dir_GO <- here("processed-data", "06_differential_expression", "09_GO", "offset")
data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
dir_lit <- here("processed-data","06_differential_expression", "literature_files")
dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"

overlap_table<-read.csv(here(data_dir, "gene_level_overlap_table.csv"))

head(overlap_table)

# Check missing gene names
sum(is.na(overlap_table$gene_name))

# Check duplicated gene IDs
anyDuplicated(overlap_table$gene_id)

# Number overlapping with SFARI and DE_PE
colSums(overlap_table[, c("SFARI", "DE_PE")])
# SFARI DE_PE 
#   150   210 
 ##add LAM FDR 0.2 for GO reults
LAM_DEGs_0.2 <- read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.2.csv"))
lam_02_genes <- LAM_DEGs_0.2 |>
    select(gene_id, gene_name) |>
    distinct(gene_id, .keep_all = TRUE)

overlap_table <- overlap_table |>
    full_join(
        lam_02_genes,
        by = "gene_id",
        suffix = c("", ".new")
    ) |>
    mutate(
        gene_name = coalesce(gene_name, gene_name.new),
        `LAM_0.2` = gene_id %in% lam_02_genes$gene_id
    ) |>
    select(-gene_name.new) |>
    relocate(`LAM_0.2`, .after = LAM)


## need to update the SFARI and DE_PE columns too
asd_sfari <- read.csv(here(dir_lit, "SFARI-Gene_genes_03-14-2026release_03-19-2026export.csv"))
colnames(asd_sfari)
## get gene names
asd_sfari_geneList <- list(
    #Gene_SFARI_all = asd_sfari$ensembl.id#,
    Gene_SFARI_high = asd_sfari$ensembl.id[asd_sfari$gene.score < 3],
    Gene_SFARI_syndromic = asd_sfari$ensembl.id[asd_sfari$syndromic == 1]
)

# Combine all gene lists into one
all_SFARI_genes <- unique(unlist(asd_sfari_geneList))

# Check the number of unique genes
length(all_SFARI_genes) #1081 jan 2026

SFARI_all_genes <- list(SFARI_high_syndromic_genes = all_SFARI_genes)

psychENCODE = as.data.frame(read_excel(file.path(dir_pilot,"gene_sets/aat8127_Table_S1.xlsx"), sheet = "DGE"))

pe_geneList = with(
    psychENCODE,
    list(DE_PE_ASD.Up = ensembl_gene_id[ASD.t.value > 0 & ASD.fdr < 0.05],
        DE_PE_ASD.Down = ensembl_gene_id[ASD.t.value < 0 & ASD.fdr < 0.05]
        )
)
DE_PE_all_genes <- list(DE_PE = unique(unlist(pe_geneList)))

#recalculate tehe membership
overlap_table <- overlap_table |>
    mutate(
        SFARI = gene_id %in% unlist(SFARI_all_genes),
        DE_PE = gene_id %in% unlist(DE_PE_all_genes)
    )
# Number of genes overlapping with each list
colSums(overlap_table[, c("SFARI", "DE_PE")])
# SFARI DE_PE 
#   164   234 

# Number overlapping with both
sum(overlap_table$SFARI & overlap_table$DE_PE) ##22

# Number overlapping with either
sum(overlap_table$SFARI | overlap_table$DE_PE) ##376

##add GO LAM and LSIM
lam_go <- read_xlsx(here(data_dir_GO, "GO_all_LAM_filt_categorized.xlsx"))
lsim_go <- read_xlsx(here(data_dir_GO, "GO_all_LSIM_filt_categorized.xlsx"))

lsim_gene_go <- lsim_go |>
    select(Description, genes) |>
    separate_rows(genes, sep = "[/,]") |>
    mutate(genes = str_trim(genes)) |>
    filter(!is.na(genes), genes != "") |>
    distinct(genes, Description) |>
    group_by(genes) |>
    summarise(
        LSIM_GO = paste(Description, collapse = ", "),
        .groups = "drop"
    )

lam_gene_go <- lam_go |>
    select(Description, genes) |>
    separate_rows(genes, sep = ",") |>
    mutate(
        genes = str_trim(genes)
    ) |>
    filter(!is.na(genes), genes != "") |>
    distinct(genes, Description) |>
    group_by(genes) |>
    summarise(
        LAM_GO = paste(Description, collapse = ", "),
        .groups = "drop"
    )

overlap_table_GO <- overlap_table |>
    left_join(
        lsim_gene_go,
        by = c("gene_name" = "genes")
    ) |>
    left_join(
        lam_gene_go,
        by = c("gene_name" = "genes")
    ) |>
    mutate(
        LSIM_GO = coalesce(LSIM_GO, "FALSE"),
        LAM_GO = coalesce(LAM_GO, "FALSE")
    )

overlap_table_GO |>
    filter(toupper(gene_name) == "SHANK3") |>
    select(gene_id, gene_name, LSIM_GO)
overlap_table_GO |>
    filter(toupper(gene_name) == "PRODH") |>
    select(gene_id, gene_name, LAM_GO)

write.csv(overlap_table_GO,
    file.path(data_dir, "gene_level_overlap_table_DEGs_GO.csv"), row.names = FALSE
)