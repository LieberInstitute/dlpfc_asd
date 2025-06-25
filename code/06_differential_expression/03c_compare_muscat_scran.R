library("muscat")
library("stageR")
library("scater")
library("compositions")
library("tidyverse")
library("UpSetR")
library("ggplot2")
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
