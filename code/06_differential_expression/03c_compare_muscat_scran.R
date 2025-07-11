library("muscat")
library("stageR")
library("scater")
library("compositions")
library("tidyverse")
library("UpSetR")
library("ggplot2")
library("ggvenn")
library("here")
library("sessioninfo")


#### Set up dirs ####
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
data_dir_muscat <- here("processed-data", "06_differential_expression", "03b_muscat", "test_probeset")
plot_dir <- here("plots", "06_differential_expression", "03b_muscat")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
# scran pseudoBulkDGE()
dge_model4 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model4_k12_fdr1.csv"), stringsAsFactors = FALSE)
dge_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr1.csv"), stringsAsFactors = FALSE)

# muscat pbDS()
pbDS_model4 <- read.csv(file = here(data_dir_muscat, "pbDS_Sp12D08_DEGs_model4_fdr1.csv"), stringsAsFactors = FALSE)
pbDS_model6 <- read.csv(file = here(data_dir_muscat, "pbDS_Sp12D08_DEGs_model6_fdr1.csv"), stringsAsFactors = FALSE)

# Get common genes
common_genes_4 <- intersect(dge_model4$gene_name, pbDS_model4$gene_name)
common_genes_6 <- intersect(dge_model6$gene_name, pbDS_model6$gene_name)

dge_unique_4 <- dge_model4[!dge_model4$gene_name %in% common_genes_4, ] #0
pbds_unique_4 <- pbDS_model4[!pbDS_model4$gene_name %in% common_genes_4, ]

dge_unique_6 <- dge_model6[!dge_model6$gene_name %in% common_genes_6, ] #0
pbds_unique_6 <- pbDS_model6[!pbDS_model6$gene_name %in% common_genes_6, ]

# add column for the models
pbds_unique_4$model <- "4"
pbds_unique_6$model <- "6"

# combine them
unique_genes_combined <- rbind(pbds_unique_4, pbds_unique_6)

# save csv
output_file <- here::here(data_dir_muscat, "pbDS_unique_DEGs.csv")
write.csv(unique_genes_combined, output_file, row.names = FALSE)

intersect(pbds_unique_4$gene_name, pbds_unique_6$gene_name)
#  [1] "CA12"    "CD93"    "TAS2R4"  "ALOX5AP" "SLC46A3" "TMEM218" "S100A9"
#  [8] "FPR1"    "KYAT1"   "ZNF770"  "ACKR1"

# Create summary table
deg_summary <- data.frame(
    Method = c("pseudoBulkDGE", "pbDS"),
    Model_4 = c(nrow(dge_model4), nrow(pbDS_model4)),
    Model_6 = c(nrow(dge_model6), nrow(pbDS_model6))
)

# Print the table
print(deg_summary)

# Create 4-way venn diagram for all DEGs
DEG_gene_sets <- list(
    DGE_Up = dge_model6 |> filter(Regulation == "Upregulated") |> pull(gene_name),
    DGE_Down = dge_model6 |> filter(Regulation == "Downregulated") |> pull(gene_name),
    pbDS_Up = pbDS_model6 |> filter(Regulation == "Upregulated") |> pull(gene_name),
    pbDS_Down = pbDS_model6 |> filter(Regulation == "Downregulated") |> pull(gene_name)
)

p <- ggvenn(
    DEG_gene_sets,
    fill_alpha = 0.3,# default is 0.5
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
) +
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 100, 100, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "model6_4way_venn_fdr1.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)


##########################################
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

