library("VennDiagram")
library("scater")
library("scran")
library("ggplot2")
library("dplyr")
library("here")
library("sessioninfo")

dir <- here("processed-data", "06_differential_expression", "08_UpSet")
plot_dir <- here("plots", "06_differential_expression", "07_summarise_DE_results","test_probeset")

file_path <- here(dir, "Excluded Genes.txt")
excluded_genes_df <- read.table(file_path, sep = "|", header = FALSE, stringsAsFactors = FALSE)
colnames(excluded_genes_df) <- c("ensemble_ID", "gene_name")
excluded_gene_ensembl_list <- excluded_genes_df$ensemble_ID

## Other genes with excluded probes: 5267  ##
file_path <- here(dir, "Other Genes With Excluded Probes.txt")
other_genes_df <- read.table(file_path, sep = "|", header = FALSE, stringsAsFactors = FALSE)
colnames(other_genes_df) <- c("ensemble_ID", "gene_name")
other_gene_ensembl_list <- other_genes_df$ensemble_ID

very_bad_genes <- excluded_gene_ensembl_list
bad_genes <- other_gene_ensembl_list
# genes_5_k12_list <- unique(unlist(genes_5_k12))

## OLD
in_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE")
de_results_5_k12_old <- readRDS(file.path(in_dir, "de_results_5_k12.rds"))
de_results_7_k12_old <- readRDS(file.path(in_dir, "de_results_7_k12.rds"))
de_results_5_k16_old <- readRDS(file.path(in_dir, "de_results_5_k16.rds"))
de_results_7_k16_old <- readRDS(file.path(in_dir, "de_results_7_k16.rds"))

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

# Get DEGs for both models across all 12 domains: OLD
genes_model5_k12_old <- get_all_de_genes(de_results_5_k12_old, 0.2)
genes_5_k12_old_list <- unique(unlist(genes_model5_k12_old))
genes_model7_k12_old <- get_all_de_genes(de_results_7_k12_old, 0.2)
genes_7_k12_old_list <- unique(unlist(genes_model7_k12_old))

genes_model5_k16_old <- get_all_de_genes(de_results_5_k16_old, 0.2)
genes_5_k16_old_list <- unique(unlist(genes_model5_k16_old))
genes_model7_k16_old <- get_all_de_genes(de_results_7_k16_old, 0.2)
genes_7_k16_old_list <- unique(unlist(genes_model7_k16_old))

## new model 5 and 7
input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset")
de_results_5_k12 <- readRDS(file.path(input_dir, "de_results_5_k12.rds"))
de_results_5_k16 <- readRDS(file.path(input_dir, "de_results_5_k16.rds"))
de_results_7_k12 <- readRDS(file.path(input_dir, "de_results_7_k12.rds"))
de_results_7_k16 <- readRDS(file.path(input_dir, "de_results_7_k16.rds"))

# Get DEGs for both models across all domains: NEW
genes_model5_k12_new <- get_all_de_genes(de_results_5_k12, 0.2)
genes_5_k12_new_list <- unique(unlist(genes_model5_k12_new))
genes_model7_k12_new <- get_all_de_genes(de_results_7_k12, 0.2)
genes_7_k12_new_list <- unique(unlist(genes_model7_k12_new))

genes_model5_k16_new <- get_all_de_genes(de_results_5_k16, 0.2)
genes_5_k16_new_list <- unique(unlist(genes_model5_k16_new))
genes_model7_k16_new <- get_all_de_genes(de_results_7_k16, 0.2)
genes_7_k16_new_list <- unique(unlist(genes_model7_k16_new))

generate_venn <- function(set1, set2, set3, name1, name2, name3, color, filename, plot_dir, inverted = FALSE, main = NULL) {
  venn.diagram(
    x = list(set1, set2,set3),
    category.names = c(name1, name2, name3),
    filename = file.path(plot_dir, filename),
    fill = color,  # Custom fill colors
    cat.fontface = "bold",
    cat.default.pos = 'text',
    inverted = inverted,
    margin = 0.15,
    ext.text = FALSE,
    disable.logging = TRUE,
    main = main,
    main.pos = c(0.5, 0.9)
  )
}


generate_venn(genes_5_k12_old_list, genes_5_k12_new_list, "Old DEGs\n", "New DEGs\n", c('blue', "lightblue"), "5_k12_old_vs_new_degs.png", plot_dir, inverted = TRUE, main = "k=12 Model 5")
generate_venn(genes_5_k16_old_list, genes_5_k16_new_list, "Old DEGs\n", "New DEGs\n", c('blue', "lightblue"), "5_k16_old_vs_new_degs.png", plot_dir, inverted = TRUE, main = "k=16 Model 5")
generate_venn(genes_7_k12_old_list, genes_7_k12_new_list, "Old DEGs\n", "New DEGs\n", c('blue', "lightblue"), "7_k12_old_vs_new_degs.png", plot_dir, main = "k=12 Model 7")
generate_venn(genes_7_k16_old_list, genes_7_k16_new_list, "Old DEGs\n", "New DEGs\n", c('blue', "lightblue"), "7_k16_old_vs_new_degs.png", plot_dir, main = "k=16 Model 7")

generate_venn(genes_5_k12_old_list, genes_5_k12_new_list, bad_genes, "Old DEGs\n", "New DEGs\n", "Other\n", c('blue', "lightblue", "orange"), "5_k12_old_vs_new_degs_vs_other.png", plot_dir, inverted = TRUE, main = "k=12 Model 5")
generate_venn(genes_5_k12_old_list, genes_5_k12_new_list, very_bad_genes, "Old DEGs\n", "New DEGs\n", "Excluded\n", c('blue', "lightblue", "red"), "5_k12_old_vs_new_degs_vs_excluded.png", plot_dir, inverted = TRUE, main = "k=12 Model 5")
generate_venn(genes_5_k16_old_list, genes_5_k16_new_list, bad_genes,"Old DEGs\n", "New DEGs\n", "Other\n", c('blue', "lightblue", "orange"), "5_k16_old_vs_new_degs_vs_other.png", plot_dir, inverted = TRUE, main = "k=16 Model 5")
generate_venn(genes_5_k16_old_list, genes_5_k16_new_list, very_bad_genes,"Old DEGs\n", "New DEGs\n", "Excluded\n", c('blue', "lightblue", "red"), "5_k16_old_vs_new_degs_vs_excluded.png", plot_dir, inverted = TRUE, main = "k=16 Model 5")
generate_venn(genes_7_k12_old_list, genes_7_k12_new_list, bad_genes, "Old DEGs\n", "New DEGs\n", "Other\n", c("blue", "lightblue", "orange"), "7_k12_old_vs_new_degs_vs_other.png", plot_dir, main = "k=12 Model 7")
generate_venn(genes_7_k12_old_list, genes_7_k12_new_list, very_bad_genes, "Old DEGs\n", "New DEGs\n", "Excluded\n", c("blue", "lightblue", "red"), "7_k12_old_vs_new_degs_vs_excluded.png", plot_dir, main = "k=12 Model 7")

generate_venn(genes_7_k16_old_list, genes_7_k16_new_list, bad_genes, "Old DEGs\n", "New DEGs\n", "Other\n", c("blue", "lightblue", "orange"), "7_k16_old_vs_new_degs_vs_other.png", plot_dir, main = "k=16 Model 7")
generate_venn(genes_7_k16_old_list, genes_7_k16_new_list, very_bad_genes, "Old DEGs\n", "New DEGs\n", "Other\n", c("blue", "lightblue", "red"), "7_k16_old_vs_new_degs_vs_excluded.png", plot_dir, main = "k=16 Model 7")

generate_venn(very_bad_genes, genes_5_k12_list, "Excluded\n", "DEGs\n", c('red', "blue"), "very_bad_vs_5_k12_degs.png", plot_dir)
generate_venn(bad_genes, genes_5_k12_list, "Other\n", "DEGs\n", c('orange', "blue"), "bad_vs_5_k12_degs.png", plot_dir)
