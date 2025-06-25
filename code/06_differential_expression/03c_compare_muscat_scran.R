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
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset", "redefine_models")
plot_dir <- here("plots", "06_differential_expression", "03b_muscat")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####


# scran pseudoBulkDGE()
DE_dge <- data.frame(de_results_4_k12$Sp12D08[complete.cases(de_results_4_k12$Sp12D08), ])
#de_results_4_k12$Sp12D08[!is.na(de_results_4_k12$Sp12D08$logFC), ]

# Get common genes
common_genes <- intersect(DE_dge$gene, DE_res$gene)

# Subset and sort both dataframes by gene
DE_dge_common <- DE_dge[DE_dge$gene %in% common_genes, ]
DE_res_common <- DE_res[DE_res$gene %in% common_genes, ]

# # Sort both by gene to align rows
# DE_dge_common <- DE_dge_common[order(DE_dge_common$gene), ]
# DE_res_common <- DE_res_common[order(DE_res_common$gene), ]

# Confirm alignment
all(DE_dge_common$gene == DE_res_common$gene) #TRUE

# Join all genes (even if logFC is NA in either dataset)
plot_df <- full_join(
  DE_res |> select(gene, logFC_res = logFC),
  DE_dge |> select(gene, logFC_dge = logFC),
  by = "gene"
)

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
