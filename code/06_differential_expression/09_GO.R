library("SpatialExperiment")
library("SingleCellExperiment")
library("dplyr")
library("clusterProfiler")
library("enrichplot")
library("org.Hs.eg.db")
library("ggplot2")
library("here")
library("sessioninfo")

# set up directories
input_dir <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset", "redefine_models")
data_dir <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
plot_dir <- here("plots", "06_differential_expression", "09_GO_plots","test_probeset","redefine_models")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Load .csv files with the list of DE genes
k12_model6_results <- read.csv(file = here(data_dir, "DEG_names_model6_k12_fdr2.csv")) #fdr1

# Make dataframes of ENTREZIDs
#### k=12 #####
k12_model6_entrez <- bitr(k12_model6_results$EnsemblID, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")

# Join instead of filtering/indexing
k12_model6_merged <- left_join(k12_model6_results,
                               k12_model6_entrez,
                               by = c("EnsemblID" = "ENSEMBL"))

# Remove unmapped rows
k12_model6_merged <- k12_model6_merged |> filter(!is.na(ENTREZID))

# Rename group column based on 'Regulation'
k12_model6_merged$group <- ifelse(k12_model6_merged$Regulation == "Downregulated", "down", "up")
k12_model6_all <- k12_model6_merged
k12_model6_all$group <- "all"

# Combine all three groups: up, down, and all
k12_model6_combined <- bind_rows(k12_model6_merged, k12_model6_all)

# define universe
de_results_6_k12 <- readRDS(file.path(input_dir, paste0("de_results_4_k12.rds")))
de_results_6_k12_D08 <- de_results_6_k12$Sp12D08

universe_12 <- de_results_6_k12_D08[!is.na(de_results_6_k12_D08$PValue), ]$gene_id
universe_12_entrez <- bitr(universe_12,
                           fromType = "ENSEMBL",
                           toType = "ENTREZID",
                           OrgDb = org.Hs.eg.db) |>
                      pull(ENTREZID) |>
                      unique()


GO_ALL <- compareCluster(ENTREZID ~ group,
                         data = k12_model6_combined,  #k12_model6_combined,
                         OrgDb = org.Hs.eg.db,
                         fun = enrichGO,
                         universe = universe_12_entrez,
                         ont = "CC", ##ALL,CC,BP,MF
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.5,
                         qvalueCutoff = 0.5,
                         readable = TRUE)

pdf(file = here::here(plot_dir, "model4_k12_GO_CC.pdf"), width = 7, height = 7) #model6_k12_GO_all.pdf

dotplot(GO_ALL, x="group", label_format = 60) +
    theme(plot.title = element_text(size = 12),
        axis.text.x = element_text(angle = 70, size = 12, vjust = 0.5, hjust = 0.5),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12))

dev.off()


###############################################################################
# ##### k=16 ######
# k16_model6_results <- read.csv(file = here(data_dir, "DEG_names_model6_k16_fdr2.csv"))

# # Make dataframes of ENTREZIDs
# k16_model6_entrez <- bitr(k16_model6_results$EnsemblID, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db")
#
# # Join instead of filtering/indexing
# k16_model6_merged <- left_join(k16_model6_results,
#                                k16_model6_entrez,
#                                by = c("EnsemblID" = "ENSEMBL"))
#
# # Remove unmapped rows
# k16_model6_merged <- k16_model6_merged |> filter(!is.na(ENTREZID))
#
# # Rename group column based on 'Regulation'
# k16_model6_merged$group <- ifelse(k16_model6_merged$Regulation == "Downregulated", "down", "up")
# k16_model6_all <- k16_model6_merged
# k16_model6_all$group <- "all"
#
# # Combine all three groups: up, down, and all
# k16_model6_combined <- bind_rows(k16_model6_merged, k16_model6_all)
#
# #define universe
# de_results_6_k16 <- readRDS(file.path(input_dir, paste0("de_results_6_k16.rds")))
# de_results_6_k16_D08 <- de_results_6_k16$Sp16D08
# universe_16 <- de_results_6_k16_D08[!is.na(de_results_6_k16_D08$PValue), ]$gene_id
# universe_16_entrez <- bitr(universe_16,
#                            fromType = "ENSEMBL",
#                            toType = "ENTREZID",
#                            OrgDb = org.Hs.eg.db) |>
#                       pull(ENTREZID) |>
#                       unique()


