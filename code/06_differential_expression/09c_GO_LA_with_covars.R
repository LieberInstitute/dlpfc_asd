## voomLMFit GO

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

# set up directories
input_dir <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars", "post_drop")
data_dir <- here("processed-data", "06_differential_expression", "09_GO","post_drop")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "09_GO_plots","post_drop")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

##compile rds files##
vlmf_fn <- list.files(here(input_dir),
                      full.names = TRUE, pattern = "i_.*.rds") #^i_.*\\.rds$
names(vlmf_fn) <- map_chr(vlmf_fn, ~gsub("voomLmFit.rds", "", basename(.x)))

## read data
vlmf_data <- map(vlmf_fn, readRDS)
vlmf_data <- list_transpose(vlmf_data)

names(vlmf_data)
head(vlmf_data[[1]][[1]])
str(vlmf_data)
# Number of domains/samples
n_domains <- length(vlmf_data$cluster)

# Create tibble per domain
vlmf_data_tb <- map(1:n_domains, function(i) {
    tibble(
        cluster = factor(gsub("_", "~", vlmf_data$cluster[[i]])),# factor without predefined levels
        gene_id = vlmf_data$gene_id[[i]],
        gene_name = vlmf_data$gene_name[[i]],
        gene_type = vlmf_data$gene_type[[i]],
        vlmf_logFC = vlmf_data$logFC[[i]],
        vlmf_AveExpr = vlmf_data$AveExpr[[i]],
        vlmf_t = vlmf_data$t[[i]],
        vlmf_P.Value = vlmf_data$P.Value[[i]],
        vlmf_adj.P.Val = vlmf_data$adj.P.Val[[i]],
        vlmf_B = vlmf_data$B[[i]]
    )
})

# Combine all domains into one big tibble
vlmf_data_tb_all <- bind_rows(vlmf_data_tb)
library(writexl)
write_xlsx(vlmf_data_tb_all, path = here(data_dir, "i_vlmf_DGE_results_all.xlsx"))

map(vlmf_data_tb, ~.x |> filter(vlmf_adj.P.Val < 0.05) |> count(cluster))
map(vlmf_data_tb, ~.x |> filter(vlmf_adj.P.Val < 0.05))

## make sure vlmf_data_tb is named
names(vlmf_data_tb) <- paste0("Domain", seq_along(vlmf_data_tb))  # domain names

#  summarize per cluster and domain
vlmf_model_summary <- map2_dfr(vlmf_data_tb, names(vlmf_data_tb),
                               ~.x |>
                                   mutate(mod = .y) |>
                                   group_by(cluster, mod) |>
                                   summarize(
                                     n_FDR05 = sum(vlmf_adj.P.Val < 0.05, na.rm = TRUE),
                                     nUP = sum(vlmf_adj.P.Val < 0.05 & vlmf_logFC > 0, na.rm = TRUE),
                                     nDown = sum(vlmf_adj.P.Val < 0.05 & vlmf_logFC < 0, na.rm = TRUE),
                                     .groups = "drop"
                                   )
)

saveRDS(vlmf_data_tb, file = here(data_dir,"i_vlmf_DGE_results.rds"))
write.csv(vlmf_model_summary, file = here(data_dir, "i_vlmf_DGE_summary.csv"), row.names = FALSE)

DE_data <- bind_rows(vlmf_data_tb)
DE_data |> count(cluster)
head(DE_data)

cluster_levels <- levels(DE_data$cluster)
DE_data <- DE_data |>
    mutate(cluster = factor(cluster, levels = cluster_levels))

DE_data |> count(cluster)
DE_data |> filter(vlmf_adj.P.Val < 0.05) |> count(cluster)

entrez_search <- bitr(DE_data$gene_id,
                      fromType = "ENSEMBL",
                      toType = "ENTREZID",
                      OrgDb = "org.Hs.eg.db")

entrez_search |> count(ENSEMBL) |> count(n)

DE_entrez <- DE_data |>
    left_join(entrez_search, by = c("gene_id" = "ENSEMBL"), relationship = "many-to-many") |>
    filter(!is.na(ENTREZID)) |>
    mutate(
        DE_class = case_when(
            vlmf_logFC > 0 & vlmf_adj.P.Val < 0.05 ~ "up",
            vlmf_logFC < 0 & vlmf_adj.P.Val < 0.05 ~ "down",
            TRUE ~ "None"
        ),
        DE_class_cluster = paste0(gsub("\\.", "-", cluster), "_", DE_class)
  )
DE_entrez |> count(cluster)
DE_entrez |> filter(DE_class != "None") |> count(DE_class_cluster)

## check
universe <- unique(DE_entrez$ENTREZID)
length(universe) #14941
head(universe) #[1] "2752"  "361"   "5662"  "815"   "11076" "6507"
DE_entrez |>
    filter(DE_class != "None") |>
    count(DE_class_cluster)

ont_list <- c("CC","BP","MF")
names(ont_list) <- ont_list

go_result <- map(ont_list, ~compareCluster(
    ENTREZID ~ DE_class_cluster,
    data = DE_entrez |> filter(DE_class != "None"),
    OrgDb = org.Hs.eg.db,
    fun = enrichGO,
    universe = universe,
    ont = .x, ##ALL,CC,BP,MF
    pAdjustMethod = "BH",
    pvalueCutoff = 1,#0.05,
    qvalueCutoff = 1, #0.05,
    readable = TRUE
))

saveRDS(go_result, file = here(data_dir, "GO_result_voomLMFit_full.rds"))

# go_result is a list of compareClusterResult objects
go_result_filtered <- map(go_result, function(x) {
  df <- as.data.frame(x) |> filter(p.adjust < 0.05)

  # Recreate compareClusterResult with filtered df
  # dotplot() works only on compareClusterResult
  # Use enrichplot::dotplot() on filtered data by subsetting original object
  x@compareClusterResult <- df
  x
})


saveRDS(go_result, file = here(data_dir, "GO_result_voomLMFit.rds"))

#### dot plots ####
pdf(file = here(plot_dir,"i_vlmf_GO_dotplot_filtered.pdf"), width = 10, height = 10)

walk2(go_result_filtered, names(go_result_filtered), function(x, ont) {
  if(nrow(x@compareClusterResult) > 0) {
    print(
      dotplot(x,
              x = "DE_class_cluster",
              showCategory = 5,
              label_format = 60) +
        ggtitle(paste("GO Enrichment:", ont)) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.5))
    )
  }
})

dev.off()

#### Treemaps ###########
library("rrvgo")  # for treemap plotting
# PDF to save all treemaps
pdf(file = here(plot_dir, "i_vlmf_GO_treemap_filtered.pdf"), width = 12, height = 10)
# names(go_result_filtered)
# [1] "CC" "BP" "MF"
for(ont in names(go_result_filtered)) {
    go_subset <- go_result_filtered[[ont]]@compareClusterResult
    if (nrow(go_subset) > 0) {
        simMatrix <- calculateSimMatrix(go_subset$ID,
            orgdb = "org.Hs.eg.db",
            ont = ont,
            method = "Rel")

        scores <- -log10(go_subset$qvalue)
        names(scores) <- go_subset$ID

        reducedTerms <- reduceSimMatrix(
            simMatrix,
            scores = scores,
            threshold = 0.7,
            orgdb = "org.Hs.eg.db"
        )

        # Only attempt plot if reducedTerms has content
        if (!is.null(reducedTerms) && nrow(reducedTerms) > 0) {
            treemapPlot(reducedTerms, title=paste("Ontology:", ont))
        } else {
            message(paste("No terms to plot for ontology:", ont))
        }
    }
}

dev.off()

pdf(file = here(plot_dir, "i_vlmf_GO_treemap_by_cluster.pdf"), width = 12, height = 10)

for (ont in names(go_result_filtered)) {
  go_subset <- go_result_filtered[[ont]]@compareClusterResult

  if (nrow(go_subset) > 0) {
    clusters <- unique(go_subset$DE_class_cluster)

    for (clust in clusters) {
      sub_res <- go_subset[go_subset$DE_class_cluster == clust, ]

      # checks
      if (nrow(sub_res) < 2 || any(is.na(sub_res$ID))) {
        message("Skipping ", ont, " - ", clust, ": Too few / invalid GO IDs")
        next
      }

      # try-catch block
      try({
        simMatrix <- calculateSimMatrix(
          unique(sub_res$ID),
          orgdb = "org.Hs.eg.db",
          ont = ont,     # must be EXACTLY "BP" / "CC" / "MF"
          method = "Rel"
        )

        scores <- -log10(sub_res$qvalue)
        names(scores) <- sub_res$ID

        reducedTerms <- reduceSimMatrix(
          simMatrix,
          scores = scores,
          threshold = 0.7,
          orgdb = "org.Hs.eg.db"
        )

        if (!is.null(reducedTerms) && nrow(reducedTerms) > 0) {
          treemapPlot(reducedTerms, title = paste("Ontology:", ont, "| Cluster:", clust))
        } else {
          message("No GO terms to plot for ", ont, " | ", clust)
        }
      }, silent = TRUE)
    }
  }
}

dev.off()

########################
#clusterProfiler plots
#######################
LA_full_go<- readRDS(here(file.path(data_dir,"GO_result_LA_covars_Dx_only_full.rds")))
go_result_filtered <- LA_full_go[
  LA_full_go@compareClusterResult$p.adjust < 0.2
]

library(dplyr)

df <- as.data.frame(LA_full_go)

df_filtered <- df %>%
  filter(p.adjust < 0.2) %>%
  mutate(qscore = -log10(p.adjust))

df_filtered <- df_filtered %>%
  group_by(Cluster, ONTOLOGY) %>%
  slice_min(p.adjust, n = 5) %>%
  ungroup()

LA_go_filtered <- LA_full_go
LA_go_filtered@compareClusterResult <- df_filtered

library(enrichplot)
library(ggplot2)
library(ggh4x)
# p <- ggplot(df_filtered,
#        aes(x = qscore,
#            y = reorder(Description, qscore))) +
#   geom_col(aes(fill = ONTOLOGY)) +
#   facet_grid2(
#     ONTOLOGY ~ Cluster,
#     scales = "free_y",
#     space = "free_y"   # 👈 key line
#   ) +
#   geom_text(aes(label = Count), hjust = -0.2, size = 3) +
#   scale_fill_brewer(palette = "Set2") +
#   theme_bw()
#
# ggsave(here(plot_dir,"go_barplot1.png"), plot = p, width = 15, height = 12, dpi = 300)

# Keep top BP terms + all CC/MF (or you can also cap them equally)
# --- 1. Trim GO terms (top 5 per ontology) ---
df_plot <- df_filtered %>%
  group_by(ONTOLOGY) %>%
  arrange(p.adjust, .by_group = TRUE) %>%
  slice_head(n = 15) %>%
  ungroup()

# --- 2. Fix ontology order ---
df_plot$ONTOLOGY <- factor(df_plot$ONTOLOGY,
                           levels = c("BP", "CC", "MF"))

# --- 3. Plot with ggh4x (variable facet heights) ---
p <- ggplot(df_plot,
            aes(x = qscore,
                y = reorder(Description, qscore))) +
  geom_col(aes(fill = ONTOLOGY)) +
  facet_grid2(
    ONTOLOGY ~ Cluster,
    scales = "free_y",
    space = "free_y"   # makes BP taller, MF smaller
  ) +
  geom_text(aes(label = Count), hjust = -0.2, size = 3) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "-log10(adj p-value)", y = NULL) +
  theme_bw()
ggsave(here(plot_dir,"go_barplot_reduced_BP2.png"), plot = p, width = 10, height = 7, dpi = 300)

# --- plot p.adjust color---
p <- ggplot(df_plot,
            aes(x = qscore,
                y = reorder(Description, qscore))) +
  geom_col(aes(fill = p.adjust)) +   # 👈 key change here
  facet_grid2(
    ONTOLOGY ~ Cluster,
    scales = "free_y",
    space = "free_y"
  ) +
  geom_text(aes(label = Count), hjust = -0.2, size = 3) +

  # --- red-blue gradient like clusterProfiler vignette ---
  scale_fill_gradient(
    low = "coral",
    high = "blue",
    trans = "reverse"   # so more significant (smaller p) = red
  ) +

  labs(x = "-log10(adj p-value)", y = NULL, fill = "p.adjust") +
  theme_bw()

ggsave(here(plot_dir,"go_barplot_reduced_BP_padjust_color.png"), plot = p, width = 10, height = 7, dpi = 300)


#manhattan plot
#BiocManager::install("enrichplot")

# --- prepare data ---
df_filtered <- df %>%
  filter(p.adjust < 0.2) %>%
  mutate(qscore = -log10(p.adjust))

df_filtered <- df_filtered %>%
  group_by(Cluster, ONTOLOGY) %>%
  slice_min(p.adjust, n = 50) %>%
  ungroup()
df_manh <- df_filtered %>%
  mutate(
    neglogp = -log10(p.adjust),
    ONTOLOGY = factor(ONTOLOGY, levels = c("BP", "CC", "MF"))
  ) %>%
  group_by(ONTOLOGY) %>%
  arrange(p.adjust, .by_group = TRUE) %>%
  mutate(term_index = row_number()) %>%
  ungroup()

# --- plot ---
p<-ggplot(df_manh, aes(
  x = term_index,
  y = neglogp,
  color = ONTOLOGY,
  size = Count
)) +
  geom_hline(
    yintercept = -log10(0.01), #Start with the p-value threshold
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_point(alpha = 0.8) +
  facet_grid(Cluster ~ ONTOLOGY, scales = "free_x") +
  scale_color_manual(values = c(
    "BP" = "#F8766D",
    "CC" = "#7CAE00",
    "MF" = "#00A9FF"
  )) +
  scale_size_continuous(range = c(1, 4)) +
  labs(
    x = "GO term rank",
    y = "-log10(adj p-value)"
  ) +
  theme_minimal() +
  theme(
    #legend.position = "none",
    panel.border = element_blank(),
    plot.background = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

ggsave(here(plot_dir,"go_manhattan.png"), plot = p, width = 7, height = 5, dpi = 300)
######################################
# #code for shared and unique GO terms
# go_result <- readRDS(here(data_dir, "GO_result_voomLMFit_full.rds"))
# names(go_result)
# library(dplyr)
# library(tidyverse)
# library(tidyr)
# library(purrr)
# bp_res <- go_result$BP@compareClusterResult
# # > colnames(go_result$BP@compareClusterResult)
# #  [1] "Cluster"          "DE_class_cluster" "ID"               "Description"
# #  [5] "GeneRatio"        "BgRatio"          "RichFactor"       "FoldEnrichment"
# #  [9] "zScore"           "pvalue"           "p.adjust"         "qvalue"
# # [13] "geneID"           "Count"
# bp_res <- bp_res |>
#     dplyr::filter(p.adjust < 0.05) |>      # only significant terms
#     dplyr::select(ID, Description, DE_class_cluster)
#
# bp_matrix <- bp_res |>
#     mutate(present = 1) |> #values = 1 if GO term is present, 0 if absent.
#     pivot_wider(names_from = DE_class_cluster,
#         values_from = present,
#         values_fill = 0)
#
# # collapse duplicates
# bp_matrix <- bp_matrix |>
#     group_by(ID, Description) |>
#     summarize(across(where(is.numeric), max), .groups = "drop")
#
# # convert to data frame (not tibble) for rownames assignment
# bp_matrix_df <- as.data.frame(bp_matrix)
#
# # set row names to Description
# rownames(bp_matrix_df) <- bp_matrix_df$Description
#
# # remove Description and ID columns
# bp_matrix_df$Description <- NULL
# bp_matrix_df$ID <- NULL
#
# # convert to matrix
# bp_mat <- as.matrix(bp_matrix_df)
#
# # check rownames
# head(rownames(bp_mat))
#
# # Count number of clusters where GO term is present
# row_categories <- rowSums(bp_mat)
# category <- case_when(
#     row_categories == 1 ~ "Unique",
#     row_categories == 2 ~ "Shared_2",
#     row_categories == ncol(bp_mat) ~ "Shared_all",
#     TRUE ~ "Shared_>2"
# )
#
# library(ComplexHeatmap)
# library(circlize)
#
# category <- factor(category, levels = c("Unique", "Shared_2", "Shared_>2", "Shared_all"))
#
# row_ha <- rowAnnotation(
#     GO_Term = category,
#     col = list(
#         GO_Term = c(
#             "Unique" = "orange",
#             "Shared_2" = "green3",
#             "Shared_>2" = "blue",
#             "Shared_all" = "red"
#         )
#     ),
#     show_annotation_name = TRUE
# )
#
#
# ht <- Heatmap(
#     bp_mat,
#     name = "Presence",
#     col = c("0" = "white", "1" = "gray27"),
#     show_row_names = TRUE,
#     show_column_names = TRUE,
#     cluster_rows = TRUE,
#     cluster_columns = FALSE,
#     right_annotation = row_ha,
#     row_names_gp = gpar(fontsize = 10),# reduce font size for many terms
#     border = TRUE,
#     width = unit(10, "cm")   # <<< shrink heatmap width
# )
# # Save to PDF
# pdf(here(plot_dir, "bp_GO_heatmap.pdf"), width = 15, height = 12)
# draw(ht)
# dev.off()
#
# # set ontology names and output file names
# ont_list <- c("BP", "CC", "MF")
# file_suffix <- c("BP", "CC", "MF")
#
# # ---------------------------------------
# # extract DEG list per GO term
# # ---------------------------------------
# extract_go_genes <- function(res) {
#     res |>
#         filter(p.adjust < 0.05) |>      # only significant GO terms
#         separate_rows(geneID, sep = "/") |>   # split semicolon-slash separated gene IDs
#         group_by(ID, Description) |>
#         summarise(
#             genes = list(unique(geneID)),
#             clusters = list(unique(DE_class_cluster)),
#             n_genes = length(unique(geneID)),
#             .groups = "drop"
#         ) |>
#         mutate(
#             genes = sapply(genes, paste, collapse = ","),
#             clusters = sapply(clusters, paste, collapse = ",")
#         )
# }
#
# # ---------------------------------------
# # loop for BP / CC / MF
# # ---------------------------------------
# walk2(ont_list, file_suffix, function(ont, suffix) {
#
#     message("Processing ontology: ", ont)
#
#     # extract the compareCluster result table
#     res <- go_result[[ont]]@compareClusterResult
#
#     # extract genes
#     go_genes <- extract_go_genes(res)
#
#     # save CSV
#     out_file <- here(data_dir, paste0("GO_sig_terms_genes_", suffix, ".csv"))
#     write_csv(go_genes, out_file)
#
#     message("Saved: ", out_file)
# })
#

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

