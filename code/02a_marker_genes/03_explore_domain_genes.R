library("spatialLIBD")
library("tidyverse")
library("VennDiagram")
library("here")

plot_dir <- here("plots", "02a_marker_genes", "03_explore_domain_genes")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "02a_marker_genes", "03_explore_domain_genes")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

input_dir<- here("processed-data/04_spe_correct_cluster/test_probeset/07_model_pseudobulk/BayesSpace_PCA_Harmony")
modeling_results_asd_k12<- readRDS(here(input_dir,"modeling_results-BayesSpace_PCA_Harmony_k12.rds"))
sig_genes_asd_k12 <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_asd_k12,
    model_type = names(modeling_results_asd_k12)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)

head(sig_genes_asd_k12)
#   top model_type    test       gene     stat         pval          fdr
# 1   1 enrichment Sp12D01      VGLL3 9.018334 3.037549e-16 1.265848e-12
# 2   2 enrichment Sp12D01     DCBLD2 8.964108 4.263591e-16 1.332585e-12
# 3   3 enrichment Sp12D01     KHDC3L 8.549420 5.559810e-15 1.158479e-11
# 4   4 enrichment Sp12D01       FZD7 8.488828 8.059797e-15 1.439480e-11
# 5   5 enrichment Sp12D01        LXN 8.343808 1.951752e-14 3.050100e-11
# 6   6 enrichment Sp12D01 MIR3150BHG 8.294731 2.629031e-14 3.652016e-11
#   gene_index     logFC         ensembl
# 1       4328 1.8496490 ENSG00000206538
# 2       4354 0.9756995 ENSG00000057019
# 3       7496 1.5085435 ENSG00000203908
# 4       3450 1.4571371 ENSG00000155760
# 5       4734 0.8674081 ENSG00000079257
# 6      10219 1.4171043 ENSG00000245080

genes_Sp12D08 <- sig_genes_asd_k12 |> filter(test == "Sp12D08") |> filter(fdr <= 0.05)
genes_Sp12D07 <- sig_genes_asd_k12 |> filter(test == "Sp12D07") |> filter(fdr <= 0.05)
genes_Sp12D05 <- sig_genes_asd_k12 |> filter(test == "Sp12D05") |> filter(fdr <= 0.05)

save_gene_names_to_csv <- function(data, filename) {
  file_path <- file.path(data_dir, filename)
  write.csv(data, file = file_path, row.names = FALSE)
}
save_gene_names_to_csv(genes_Sp12D08, "top100_genes_Sp12D08.csv")
save_gene_names_to_csv(genes_Sp12D07, "top100_genes_Sp12D07.csv")
save_gene_names_to_csv(genes_Sp12D05, "top100_genes_Sp12D05.csv")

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
generate_venn(genes_Sp12D08$gene, genes_Sp12D07$gene, genes_Sp12D05$gene,"Sp12D08~L5a\n", "Sp12D07~L5b\n", "Sp12D05~L4\n", c('blue', "lightblue", "lightgreen"), "Overlap_Marker_genes_top100.png", plot_dir)


modeling_results_asd_k16<- readRDS(here(input_dir,"modeling_results-BayesSpace_PCA_Harmony_k16.rds"))
sig_genes_asd_k16 <- sig_genes_extract(
    n = 100,
    modeling_results = modeling_results_asd_k16,
    model_type = names(modeling_results_asd_k16)[2],
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)

head(sig_genes_asd_k16)

genes_Sp16D08 <- sig_genes_asd_k16 |> filter(test == "Sp16D08") |> filter(fdr <= 0.05)
genes_Sp16D07 <- sig_genes_asd_k16 |> filter(test == "Sp16D07") |> filter(fdr <= 0.05)
genes_Sp16D05 <- sig_genes_asd_k16 |> filter(test == "Sp16D05") |> filter(fdr <= 0.05)

save_gene_names_to_csv <- function(data, filename) {
  file_path <- file.path(data_dir, filename)
  write.csv(data, file = file_path, row.names = FALSE)
}
save_gene_names_to_csv(genes_Sp16D08, "top100_genes_Sp16D08.csv")
save_gene_names_to_csv(genes_Sp16D07, "top100_genes_Sp16D07.csv")
save_gene_names_to_csv(genes_Sp16D05, "top100_genes_Sp16D05.csv")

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
generate_venn(genes_Sp16D08$gene, genes_Sp16D07$gene, genes_Sp16D05$gene,"Sp16D08~L5a\n", "Sp16D07~L5b\n", "Sp16D05~L4\n", c('blue', "lightblue", "lightgreen"), "k16_Overlap_Marker_genes_top100.png", plot_dir)



#################
generate_venn <- function(set1, set2, name1, name2, color, filename, plot_dir, inverted = FALSE, main = NULL) {
  venn.diagram(
    x = list(set1, set2),
    category.names = c(name1, name2),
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
generate_venn(genes_Sp16D08$gene, genes_Sp12D08$gene,"Sp16D08\n", "Sp12D08\n", c('red', "orange"), "D08_Overlap_Marker_genes_top50.png", plot_dir)

generate_venn(genes_Sp16D07$gene, genes_Sp12D07$gene,"Sp16D07\n", "Sp12D07\n", c('pink', "purple"), "D07_Overlap_Marker_genes_top50.png", plot_dir)

generate_venn(genes_Sp16D05$gene, genes_Sp12D05$gene,"Sp16D05\n", "Sp12D05\n", c('darkgreen', "skyblue"), "D05_Overlap_Marker_genes_top50.png", plot_dir)


