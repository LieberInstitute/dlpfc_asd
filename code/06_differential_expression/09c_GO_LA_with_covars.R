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
library("edgeR")
library("here")
library("sessioninfo")

# set up directories
input_dir <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars", "offset")
data_dir <- here("processed-data", "06_differential_expression", "09_GO","offset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "09_GO_plots","offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

global_DE <- read.csv(here(input_dir, "Dx_only_FDR0.2.csv")) ## only for GO
DE_data <- global_DE |>
    mutate(gene_id = as.character(gene_id),
        Regulation = as.character(Regulation))

##use DEGs with FDR=20% for GO
DE_data |> filter(adj.P.Val < 0.2) |> count(Regulation)
entrez_search <- bitr(
    DE_data$gene_id,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
)

entrez_search |> count(ENSEMBL) |> count(n)

entrez_search_one <- entrez_search |> distinct(ENSEMBL, .keep_all = TRUE)
DE_entrez <- DE_data |>
    left_join(
        entrez_search_one,
        by = c("gene_id" = "ENSEMBL")
    ) |>
    filter(!is.na(ENTREZID)) |>
    mutate(
        DE_class = case_when(
            adj.P.Val < 0.2 & logFC > 0 ~ "up",
            adj.P.Val < 0.2 & logFC < 0 ~ "down",
            TRUE ~ "None"
        )
    )
DE_entrez |> filter(DE_class != "None") |> count(DE_class)

spe_pseudo <- readRDS(here(file.path(here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset", "offset_summed_k09.rds")))) 
colData(spe_pseudo)$BayesSpace <- as.character(colData(spe_pseudo)$layer_anno)
#revised genes, recalculated on filtered samples
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group = spe_pseudo$BayesSpace)
spe_pseudo <- spe_pseudo[rowData(spe_pseudo)$high_expr_group_sample_id==T & rowData(spe_pseudo)$high_expr_group_cluster==T,]
message("dimenssions: revised genes, recalculated on filtered samples")
dim(spe_pseudo) ##14177   176

with(rowData(spe_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(spe_pseudo)[rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster]
spe_keep.genes = rownames(spe_pseudo)[
    rowData(spe_pseudo)$high_expr_group_sample_id &
    rowData(spe_pseudo)$high_expr_group_cluster
]

spe_pseudo <- spe_pseudo[spe_keep.genes, ]
gene_map <- data.frame(
    gene_id = rownames(spe_pseudo),
    gene_name = rowData(spe_pseudo)$gene_name
)
universe_ensembl <- rownames(spe_pseudo)

universe_entrez <- bitr(
    universe_ensembl,
    fromType = "ENSEMBL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
) |>
    distinct(ENSEMBL, .keep_all = TRUE) |>
    pull(ENTREZID) |>
    unique()

length(universe_entrez)#[1] 14170

DE_go <- DE_entrez |>
    filter(DE_class != "None") |>
    distinct(ENTREZID, DE_class, .keep_all = TRUE)
ont_list <- c("CC", "BP", "MF")
names(ont_list) <- ont_list

go_result <- map(
    ont_list,
    ~compareCluster(
        ENTREZID ~ DE_class,
        data = DE_go,
        OrgDb = org.Hs.eg.db,
        fun = enrichGO,
        universe = universe_entrez,
        ont = .x,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        readable = TRUE
    )
)

saveRDS(go_result, file = here(data_dir, "GO_result_LAM_full.rds"))

# go_result is a list of compareClusterResult objects
go_result_filtered <- map(go_result, function(x) {
  df <- as.data.frame(x) |> filter(p.adjust < 0.05)

  # Recreate compareClusterResult with filtered df
  # dotplot() works only on compareClusterResult
  # Use enrichplot::dotplot() on filtered data by subsetting original object
  x@compareClusterResult <- df
  x
})


saveRDS(go_result, file = here(data_dir, "GO_result_LAM_05.rds"))

#### dot plots ####
## dotplots with p.adjust = 0.05
pdf(file = here(plot_dir,"LAM_GO_dotplot_filtered_05.pdf"), width = 10, height = 10)

walk2(go_result_filtered, names(go_result_filtered), function(x, ont) {
  if(nrow(x@compareClusterResult) > 0) {
    print(
      dotplot(x,
              x = "DE_class",
              showCategory = 30,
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
pdf(file = here(plot_dir, "LAM_GO_treemap_filtered_05.pdf"), width = 12, height = 10)
# names(go_result_filtered)
# [1] "CC" "BP" "MF"
for (ont in names(go_result_filtered)) {
    go_subset <- go_result_filtered[[ont]]@compareClusterResult
    
    # Number of unique GO terms
    go_ids <- unique(go_subset$ID)
    
    # Need at least 2 terms for reduceSimMatrix()
    if (length(go_ids) < 2) {
        message("Skipping ",
            ont,
            ": only ",
            length(go_ids),
            " unique GO term(s)")
        next
    }
    
    simMatrix <- calculateSimMatrix(go_ids,
        orgdb = "org.Hs.eg.db",
        ont = ont,
        method = "Rel")
    
    scores <- -log10(go_subset$qvalue)
    names(scores) <- go_subset$ID
    
    reducedTerms <- reduceSimMatrix(
        simMatrix,
        scores = scores,
        threshold = 0.7, ## default: medium similarity
        orgdb = "org.Hs.eg.db"
    )
    
    if (!is.null(reducedTerms) && nrow(reducedTerms) > 0) {
        treemapPlot(reducedTerms, title = paste("Ontology:", ont))
    } else {
        message("No terms to plot for ontology: ", ont)
    }
}

dev.off()

# set ontology names and output file names
ont_list <- c("BP", "CC", "MF")
file_suffix <- c("BP", "CC", "MF")
extract_go_genes <- function(res, ontology) {

    res |>
        filter(p.adjust < 0.05) |>
        separate_rows(geneID, sep = "/") |>
        group_by(ID, Description) |>
        summarise(
            ONTOLOGY = ontology,
            Cluster = paste(unique(DE_class), collapse = ","),
            pvalue = first(pvalue),
            p.adjust = first(p.adjust),
            qvalue = first(qvalue),
            Count = first(Count),
            #n_genes = n_distinct(geneID),
            genes = paste(unique(geneID), collapse = ","),
            GeneRatio = paste(unique(GeneRatio), collapse = ";"),
            BgRatio = paste(unique(BgRatio), collapse = ";"),
            RichFactor = paste(unique(RichFactor), collapse = ";"),
            FoldEnrichment = paste(unique(FoldEnrichment), collapse = ";"),
            zScore = paste(unique(zScore), collapse = ";"),
            .groups = "drop"
        )
}

library('tidyr')
library("readr")
all_go <- map_dfr(ont_list, function(ont) {
    res <- go_result[[ont]]@compareClusterResult
    extract_go_genes(res, ontology = ont)
})


write_csv(all_go, here(data_dir, "GO_sig_terms_genes_LAM_05.csv"))


old_go <- read_csv(here("processed-data", "06_differential_expression", "09_GO", "post_drop","filtered_LA_covar_Dx_only_GO_padjust_0.2.csv"))
new_go <- read_csv(here(data_dir, "GO_sig_terms_genes_LAM_05.csv"))

old_terms <- old_go |>
    distinct(Cluster, ONTOLOGY, ID)

new_terms <- new_go |>
    distinct(Cluster, ONTOLOGY, ID)

comparison <- full_join(
    old_terms |> mutate(old = TRUE),
    new_terms |> mutate(new = TRUE),
    by = c("Cluster", "ONTOLOGY", "ID")
) |>
    mutate(
        old = replace_na(old, FALSE),
        new = replace_na(new, FALSE),
        status = case_when(
            old & new ~ "Shared",
            old & !new ~ "Only old",
            !old & new ~ "Only new"
        )
    )

comparison |> count(Cluster, ONTOLOGY, status)


# ########################
# #clusterProfiler plots
# #######################
# LA_full_go<- readRDS(here(file.path(data_dir,"GO_result_LA_covars_Dx_only_full.rds")))
# go_result_filtered <- LA_full_go[
#   LA_full_go@compareClusterResult$p.adjust < 0.2
# ]
# 
# library(dplyr)
# 
# df <- as.data.frame(LA_full_go)
# 
# df_filtered <- df %>%
#   filter(p.adjust < 0.2) %>%
#   mutate(qscore = -log10(p.adjust))
# 
# df_filtered <- df_filtered %>%
#   group_by(Cluster, ONTOLOGY) %>%
#   slice_min(p.adjust, n = 5) %>%
#   ungroup()
# 
# LA_go_filtered <- LA_full_go
# LA_go_filtered@compareClusterResult <- df_filtered
# 
# library(enrichplot)
# library(ggplot2)
# library(ggh4x)
# # p <- ggplot(df_filtered,
# #        aes(x = qscore,
# #            y = reorder(Description, qscore))) +
# #   geom_col(aes(fill = ONTOLOGY)) +
# #   facet_grid2(
# #     ONTOLOGY ~ Cluster,
# #     scales = "free_y",
# #     space = "free_y"   # 👈 key line
# #   ) +
# #   geom_text(aes(label = Count), hjust = -0.2, size = 3) +
# #   scale_fill_brewer(palette = "Set2") +
# #   theme_bw()
# #
# # ggsave(here(plot_dir,"go_barplot1.png"), plot = p, width = 15, height = 12, dpi = 300)
# 
# # Keep top BP terms + all CC/MF (or you can also cap them equally)
# # --- 1. Trim GO terms (top 5 per ontology) ---
# df_plot <- df_filtered %>%
#   group_by(ONTOLOGY) %>%
#   arrange(p.adjust, .by_group = TRUE) %>%
#   slice_head(n = 15) %>%
#   ungroup()
# 
# # --- 2. Fix ontology order ---
# df_plot$ONTOLOGY <- factor(df_plot$ONTOLOGY,
#                            levels = c("BP", "CC", "MF"))
# 
# # --- 3. Plot with ggh4x (variable facet heights) ---
# p <- ggplot(df_plot,
#             aes(x = qscore,
#                 y = reorder(Description, qscore))) +
#   geom_col(aes(fill = ONTOLOGY)) +
#   facet_grid2(
#     ONTOLOGY ~ Cluster,
#     scales = "free_y",
#     space = "free_y"   # makes BP taller, MF smaller
#   ) +
#   geom_text(aes(label = Count), hjust = -0.2, size = 3) +
#   scale_fill_brewer(palette = "Set2") +
#   labs(x = "-log10(adj p-value)", y = NULL) +
#   theme_bw()
# ggsave(here(plot_dir,"go_barplot_reduced_BP2.png"), plot = p, width = 10, height = 7, dpi = 300)
# 
# # --- plot p.adjust color---
# p <- ggplot(df_plot,
#             aes(x = qscore,
#                 y = reorder(Description, qscore))) +
#   geom_col(aes(fill = p.adjust)) +   # 👈 key change here
#   facet_grid2(
#     ONTOLOGY ~ Cluster,
#     scales = "free_y",
#     space = "free_y"
#   ) +
#   geom_text(aes(label = Count), hjust = -0.2, size = 3) +
# 
#   # --- red-blue gradient like clusterProfiler vignette ---
#   scale_fill_gradient(
#     low = "coral",
#     high = "blue",
#     trans = "reverse"   # so more significant (smaller p) = red
#   ) +
# 
#   labs(x = "-log10(adj p-value)", y = NULL, fill = "p.adjust") +
#   theme_bw()
# 
# ggsave(here(plot_dir,"go_barplot_reduced_BP_padjust_color.png"), plot = p, width = 10, height = 7, dpi = 300)
# 
# 
# #manhattan plot
# #BiocManager::install("enrichplot")
# 
# # --- prepare data ---
# df_filtered <- df %>%
#   filter(p.adjust < 0.2) %>%
#   mutate(qscore = -log10(p.adjust))
# 
# df_filtered <- df_filtered %>%
#   group_by(Cluster, ONTOLOGY) %>%
#   slice_min(p.adjust, n = 50) %>%
#   ungroup()
# df_manh <- df_filtered %>%
#   mutate(
#     neglogp = -log10(p.adjust),
#     ONTOLOGY = factor(ONTOLOGY, levels = c("BP", "CC", "MF"))
#   ) %>%
#   group_by(ONTOLOGY) %>%
#   arrange(p.adjust, .by_group = TRUE) %>%
#   mutate(term_index = row_number()) %>%
#   ungroup()
# 
# # --- plot ---
# p<-ggplot(df_manh, aes(
#   x = term_index,
#   y = neglogp,
#   color = ONTOLOGY,
#   size = Count
# )) +
#   geom_hline(
#     yintercept = -log10(0.01), #Start with the p-value threshold
#     linetype = "dashed",
#     color = "grey40"
#   ) +
#   geom_point(alpha = 0.8) +
#   facet_grid(Cluster ~ ONTOLOGY, scales = "free_x") +
#   scale_color_manual(values = c(
#     "BP" = "#F8766D",
#     "CC" = "#7CAE00",
#     "MF" = "#00A9FF"
#   )) +
#   scale_size_continuous(range = c(1, 4)) +
#   labs(
#     x = "GO term rank",
#     y = "-log10(adj p-value)"
#   ) +
#   theme_minimal() +
#   theme(
#     #legend.position = "none",
#     panel.border = element_blank(),
#     plot.background = element_rect(color = "black", fill = NA, linewidth = 0.8),
#     panel.grid.major.x = element_blank(),
#     panel.grid.minor.x = element_blank()
#   )
# 
# ggsave(here(plot_dir,"go_manhattan.png"), plot = p, width = 7, height = 5, dpi = 300)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

