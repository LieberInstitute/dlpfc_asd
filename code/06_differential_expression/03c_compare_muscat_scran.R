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
pb_sum <- readRDS(here(data_dir,"spe_muscat_sum.rds")) #k=12
pb_flat <- readRDS(here(data_dir,"spe_muscat_flat.rds")) #k=12
de_results_file_4_k12 <- file.path(input_dir, paste0("de_results_4_k12.rds"))
de_results_4_k12 <- readRDS(de_results_file_4_k12)

## define design models
design_sum <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + n_cells + age,
                       data = colData(pb_sum))
# colnames(design)
# design[ , 6]
coef <- which(colnames(design_sum) == "diagnosisAutism") #should be numeric not string like "diagnosisAutism"
coef_i <- which(colnames(design_sum) == "diagnosisAutism:expr_chrM_ratio") #diagnosisAutism:expr_chrM_ratio

#### test pbDS(pb_flat,..)
design_flat <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + n_cells + age,
                       data = colData(pb_flat)) #works
# res_DS <- pbDS(pb_flat, method = "edgeR", design = design_flat, coef = coef)#default min_cells=10
# Error in .check_pbs(pb, check_by = TRUE) :
#   !is.null(n_cells <- .n_cells(pbs)) is not TRUE
# int_colData(pb_flat)$n_cells <- pb_flat$n_cells
# res_DS <- pbDS(pb_flat, method = "edgeR", design = design_flat, coef = coef)#default min_cells=10
# Error in .check_pbs(pb, check_by = TRUE) :
#   identical(assayNames(pbs), rownames(n_cells)) is not TRUE

res_DS <- pbDS(pb_sum, method = "edgeR", design = design_sum, coef = coef, filter="genes")#default min_cells=10
str(res_DS, max.level = 2)
res_DS$table[[1]]

## logFC compare Sp12D08
# muscat pbDS()
DE_res <- res_DS$table[[1]][["Sp12D08"]]
summary(DE_res$p_adj.glb)
summary(DE_res$p_adj.loc)
# Manual DEG call using local FDR (preferred per domain)
DE_res$DEG <- DE_res$p_adj.loc < 0.2
table(DE_res$DEG)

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
# plot_df <- data.frame(
#   logFC_res = DE_res_common$logFC,
#   logFC_dge = DE_dge_common$logFC,
#   gene = DE_res_common$gene
# )
# # Add correlation coefficient as annotation
# cor_val <- cor(plot_df$logFC_res, plot_df$logFC_dge, method = "pearson")

# Join all genes (even if logFC is NA in either dataset)
plot_df <- full_join(
  DE_res |> select(gene, logFC_res = logFC),
  DE_dge |> select(gene, logFC_dge = logFC),
  by = "gene"
)

# Compute correlation using pairwise complete obs
cor_val <- cor(plot_df$logFC_res, plot_df$logFC_dge,
               method = "pearson", use = "pairwise.complete.obs")



# Create scatter plot with ggplot
p <- ggplot(plot_df, aes(x = logFC_res, y = logFC_dge)) +
  geom_point(alpha = 0.6, color = "steelblue") +
  labs(
    title = "Correlation of Sp12D08 logFC values scran and muscat",
    x = "logFC_muscat",
    y = "logFC_scran"
  ) +
  geom_smooth(method = "lm", color = "black", se = FALSE, linewidth = 1) +  # regression line
  theme_bw()

p <- p + annotate("text",
                  x = min(plot_df$logFC_res),
                  y = max(plot_df$logFC_dge),
                  label = paste("Pearson r =", round(cor_val, 3)),
                  hjust = 0, vjust = 1,
                  size = 5,
                  color = "black")


# Save plot (change file name & extension as you want)
ggsave(filename = file.path(plot_dir, "logFC_correlation_scatterplot_pairwise.png"),
       plot = p, width = 7, height = 6, dpi = 300)
