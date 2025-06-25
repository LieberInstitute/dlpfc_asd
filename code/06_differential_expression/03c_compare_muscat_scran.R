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

# Create 4-way venn diagram for all DEGs
DEG_gene_sets <- list(
  DGE_Up = dge_model6 |> filter(Regulation == "Upregulated") |> pull(gene_name),
  DGE_Down = dge_model6 |> filter(Regulation == "Downregulated") |> pull(gene_name),
  pbDS_Up = pbDS_model6 |> filter(Regulation == "Upregulated") |> pull(gene_name),
  pbDS_Down = pbDS_model6 |> filter(Regulation == "Downregulated") |> pull(gene_name)
)

p <- ggvenn(
  DEG_gene_sets,
  fill_alpha = 0.3, # default is 0.5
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

###### Compute correlation using pairwise complete obs
# cor_val <- cor(plot_df$logFC_res, plot_df$logFC_dge,
#                method = "pearson", use = "pairwise.complete.obs")
#
#
#
# # Create scatter plot with ggplot
# p <- ggplot(plot_df, aes(x = logFC_res, y = logFC_dge)) +
#   geom_point(alpha = 0.6, color = "steelblue") +
#   labs(
#     title = "Correlation of Sp12D08 logFC values scran and muscat",
#     x = "logFC_muscat",
#     y = "logFC_scran"
#   ) +
#   geom_smooth(method = "lm", color = "black", se = FALSE, linewidth = 1) +  # regression line
#   theme_bw()
#
# p <- p + annotate("text",
#                   x = min(plot_df$logFC_res),
#                   y = max(plot_df$logFC_dge),
#                   label = paste("Pearson r =", round(cor_val, 3)),
#                   hjust = 0, vjust = 1,
#                   size = 5,
#                   color = "black")
#
#
# # Save plot (change file name & extension as you want)
# ggsave(filename = file.path(plot_dir, "logFC_correlation_scatterplot_pairwise.png"),
#        plot = p, width = 7, height = 6, dpi = 300)
