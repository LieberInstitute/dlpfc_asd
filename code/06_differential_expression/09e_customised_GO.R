library("SpatialExperiment")
library("SingleCellExperiment")
library("dplyr")
library("purrr")
library("clusterProfiler")
library("enrichplot")
library("org.Hs.eg.db")
library("ggplot2")
library("rrvgo")
library("here")
library("sessioninfo")


data_dir <- here("processed-data", "06_differential_expression", "09_GO","final_dataset")

## read voomlmfit GO results
vmf_GO <- readRDS(here(data_dir,"GO_result_voomLMFit.rds"))
#as.data.frame(vmf_GO$BP) |> tail()

# read DE results for logFC
data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")
deg_model_vmf_5a <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L5a.rds"))
DEGs_vmf_5a <- read.csv(file = here(data_dir_vmf,"DEG_L5a_FDR0.05.csv"), stringsAsFactors = FALSE) |> mutate(cluster = "L5~4~Sp11D07")
deg_model_vmf_4 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L4.rds"))
DEGs_vmf_4 <- read.csv(file = here(data_dir_vmf,"DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)  |> mutate(cluster = "L4~Sp11D02")
deg_model_vmf_3 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L3.rds"))
DEGs_vmf_3 <- read.csv(file = here(data_dir_vmf,"DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE) |> mutate(cluster = "L3~Sp11D11")
DE_all <- bind_rows(DEGs_vmf_3, DEGs_vmf_4, DEGs_vmf_5a)

DE_all <- DE_all |> rename(gene = gene_name)


go_df <- map_dfr(vmf_GO, ~as.data.frame(.x), .id = "ontology")

go_df <- as.data.frame(vmf_GO$BP) |>
    tidyr::separate(Cluster,
        into = c("cluster", "direction"),
        sep = "_")
head(go_df)

go_genes <- go_df |>
    tidyr::separate_rows(geneID, sep = "/") |>
    rename(gene = geneID)

go_terms <- go_df |> distinct(cluster, direction, Description)

go_terms_shared <- go_df |>
  distinct(Description, cluster, direction) |>
  group_by(direction, Description) |>
  summarise(n_cluster = n(),
            clusters = paste0(sort(cluster), collapse = ""),
            .groups = "drop") |>
  mutate(category = case_when(
    n_cluster == 1 ~ "unique",
    n_cluster == 2 ~ "shared_2",
    n_cluster == 3 ~ "shared_all"
  ))
top_terms <- go_df |>
    group_by(cluster, direction) |>
    arrange(p.adjust) |>
    slice_head(n = 5) |>
    pull(Description) |>
    unique()

heatmap_genes <- go_genes |> filter(Description %in% top_terms)
heatmap_df <- go_genes |>
  left_join(DE_all, by = c("gene", "cluster"))



library(dplyr)
heatmap_df <- heatmap_df |>
  group_by(gene) |>
  mutate(logFC_centered = logFC - mean(logFC, na.rm = TRUE)) |>
  ungroup()


tile_df <- heatmap_df |>
  mutate(present = 1) |>
  dplyr::select(Description, gene, cluster, direction, present)

# heatmap_df_unique <- heatmap_df |>
#   dplyr::select(Description, gene, logFC_centered) |>
#   group_by(Description, gene) |>
#   summarize(logFC_centered = mean(logFC_centered, na.rm = TRUE), .groups = "drop")
#
# library(ggplot2)
# library(ComplexHeatmap)
# library(circlize)
#
# # Create matrix
# mat <- heatmap_df_unique |>
#   pivot_wider(names_from = gene, values_from = logFC_centered, values_fill = 0) |>
#   column_to_rownames("Description") |>
#   as.matrix()
# mat <- apply(mat, 2, as.numeric)  # force numeric
# rownames(mat) <- rownames(mat)     # restore rownames
# mat[is.na(mat)] <- 0               # replace any NA with 0
# pdf("customised_GO_gene_heatmap.pdf", width = 12, height = 8)
# Heatmap(mat,
#         name = "logFC",
#         cluster_rows = FALSE,
#         cluster_columns = TRUE,
#         show_column_names = TRUE,
#         show_row_names = TRUE,
#         col = colorRamp2(c(min(mat), 0, max(mat)), c("blue", "white", "red")),
#         row_title = "GO Term",
#         column_title = "Genes",
#         heatmap_legend_param = list(title = "Centered logFC")
# )
# dev.off()
# ----------------------------
# Process GO results for CC, BP, MF
# ----------------------------
go_list <- list(
  BP = as.data.frame(vmf_GO$BP),
  CC = as.data.frame(vmf_GO$CC),
  MF = as.data.frame(vmf_GO$MF)
)

# Expand genes and add category column
go_genes <- bind_rows(lapply(names(go_list), function(cat) {
  df <- go_list[[cat]] |> separate(Cluster, into = c("cluster", "direction"), sep = "_")
  df |> mutate(GO_category = cat)
})) |>
  separate_rows(geneID, sep = "/") |>
  rename(gene = geneID)

# ----------------------------
# Top 5 GO terms per cluster/direction
# ----------------------------
top_terms <- go_genes |>
  group_by(GO_category, cluster, direction) |>
  arrange(p.adjust) |>
  slice_head(n = 5) |>
  pull(Description) |>
  unique()

heatmap_df <- go_genes |>
  filter(Description %in% top_terms) |>
  left_join(DE_all, by = c("gene", "cluster")) |>
  group_by(gene) |>
  mutate(logFC_centered = logFC - mean(logFC, na.rm = TRUE)) |>
  ungroup()

# ----------------------------
# Top 3 genes per GO term
# ----------------------------
heatmap_df_sub <- heatmap_df |>
  group_by(Description) |>
  slice_max(order_by = abs(logFC_centered), n = 3) |>
  ungroup()

# ----------------------------
# Build matrix
# ----------------------------
heatmap_df_unique <- heatmap_df_sub |>
  dplyr::select(Description, gene, logFC_centered, GO_category) |>
  group_by(Description, gene, GO_category) |>
  summarize(logFC_centered = mean(logFC_centered, na.rm = TRUE), .groups = "drop")

# Pivot and coerce to numeric safely
mat <- heatmap_df_unique |>
  pivot_wider(names_from = gene, values_from = logFC_centered, values_fill = 0) |>
  column_to_rownames("Description")

# Convert all columns to numeric
mat <- sapply(mat, as.numeric)
rownames(mat) <- rownames(mat)  # restore rownames
mat[is.na(mat)] <- 0            # replace any NA with 0

# ----------------------------
# Order rows by GO_category manually
# ----------------------------
# Create factor for GO terms to order them by category
GO_order <- heatmap_df_unique |>
  distinct(Description, GO_category) |>
  filter(Description %in% rownames(mat)) |>  # only keep rows actually in the matrix
  arrange(factor(GO_category, levels = c("BP", "MF", "CC"))) |>
  pull(Description)
# ----------------------------
# Plot heatmap
# ----------------------------
pdf("customised_GO_gene_heatmap_by_category.pdf", width = 12, height = 8)
Heatmap(mat,
        name = "logFC",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_column_names = TRUE,
        show_row_names = TRUE,
        row_order = GO_order,
        col = colorRamp2(c(min(mat), 0, max(mat)), c("blue", "white", "red")),
        row_title = "GO Term",
        column_title = "Top 3 Genes per GO Term",
        heatmap_legend_param = list(title = "Centered logFC"),
        use_raster = TRUE
)
dev.off()


