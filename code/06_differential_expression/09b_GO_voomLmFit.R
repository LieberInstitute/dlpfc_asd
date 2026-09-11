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
input_dir <- here("processed-data", "06_differential_expression", "03d_voomLmFit","offset")
data_dir <- here("processed-data", "06_differential_expression", "09_GO","offset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "09_GO_plots","offset")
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
#   n    nn
# 1 1 14787
# 2 2    99
# 3 3     7
entrez_search_one <- entrez_search |> distinct(ENSEMBL, .keep_all = TRUE)
DE_entrez <- DE_data |>
    left_join(entrez_search_one, by = c("gene_id" = "ENSEMBL")) |>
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
# # A tibble: 9 × 2
#   cluster     n
#   <fct>   <int>
# 1 DWM     12548
# 2 L1      12428
# 3 L2      14259
# 4 L3      14490
# 5 L4      14446
# 6 L5      14637
# 7 L6      14394
# 8 SWM     13164
# 9 Vasc     8577
DE_data |> filter(vlmf_adj.P.Val < 0.05) |> count(cluster)
# # A tibble: 3 × 2
#   cluster     n
#   <fct>   <int>
# 1 L3       1311
# 2 L4        981
# 3 L5          3
DE_entrez |> filter(DE_class != "None") |> count(DE_class_cluster)
# # A tibble: 6 × 2
#   DE_class_cluster     n
# #   <chr>            <int>
# 1 L3_down            625
# 2 L3_up              685
# 3 L4_down            501
# 4 L4_up              480
# 5 L5_down              3

##check the missing gene
# DE_data |>
#     filter(cluster == "L3",
#            vlmf_adj.P.Val < 0.05) |>
#     anti_join(
#         DE_entrez |>
#             filter(cluster == "L3",
#                    DE_class != "None") |>
#             distinct(gene_id),
#         by = "gene_id"
#     ) |>
#     dplyr::select(gene_id, vlmf_logFC, vlmf_adj.P.Val)
# # A tibble: 1 × 3
#   gene_id         vlmf_logFC vlmf_adj.P.Val
#   <chr>                <dbl>          <dbl>
# 1 ENSG00000290688       58.7         0.0389 ##no gene name
## check
universe <- unique(DE_entrez$ENTREZID)
length(universe) #14887
head(universe) #[1] "2729"  "6303"  "5924"  "51435" "10766" "1843" 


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


saveRDS(go_result_filtered, file = here(data_dir, "GO_result_voomLMFit.rds"))

#### dot plots ####
pdf(file = here(plot_dir,"i_vlmf_GO_dotplot_filtered.pdf"), width = 8, height = 10)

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

############
#code for shared and unique GO terms
go_result <- readRDS(here(data_dir, "GO_result_voomLMFit_full.rds"))
names(go_result)
library(dplyr)
library(tidyverse)
library(tidyr)
library(purrr)
bp_res <- go_result$BP@compareClusterResult
# > colnames(go_result$BP@compareClusterResult)
#  [1] "Cluster"          "DE_class_cluster" "ID"               "Description"
#  [5] "GeneRatio"        "BgRatio"          "RichFactor"       "FoldEnrichment"
#  [9] "zScore"           "pvalue"           "p.adjust"         "qvalue"
# [13] "geneID"           "Count"
bp_res <- bp_res |>
    dplyr::filter(p.adjust < 0.05) |>      # only significant terms
    dplyr::select(ID, Description, DE_class_cluster)

bp_matrix <- bp_res |>
    mutate(present = 1) |> #values = 1 if GO term is present, 0 if absent.
    pivot_wider(names_from = DE_class_cluster,
        values_from = present,
        values_fill = 0)

# collapse duplicates
bp_matrix <- bp_matrix |>
    group_by(ID, Description) |>
    summarize(across(where(is.numeric), max), .groups = "drop")

# convert to data frame (not tibble) for rownames assignment
bp_matrix_df <- as.data.frame(bp_matrix)

# set row names to Description
rownames(bp_matrix_df) <- bp_matrix_df$Description

# remove Description and ID columns
bp_matrix_df$Description <- NULL
bp_matrix_df$ID <- NULL

# convert to matrix
bp_mat <- as.matrix(bp_matrix_df)

# check rownames
head(rownames(bp_mat))

# Count number of clusters where GO term is present
row_categories <- rowSums(bp_mat)
category <- case_when(
    row_categories == 1 ~ "Unique",
    row_categories == 2 ~ "Shared_2",
    row_categories == ncol(bp_mat) ~ "Shared_all",
    TRUE ~ "Shared_>2"
)

library(ComplexHeatmap)
library(circlize)

category <- factor(category, levels = c("Unique", "Shared_2", "Shared_>2", "Shared_all"))

row_ha <- rowAnnotation(
    GO_Term = category,
    col = list(
        GO_Term = c(
            "Unique" = "orange",
            "Shared_2" = "green3",
            "Shared_>2" = "blue",
            "Shared_all" = "red"
        )
    ),
    show_annotation_name = TRUE
)


ht <- Heatmap(
    bp_mat,
    name = "Presence",
    col = c("0" = "white", "1" = "gray27"),
    show_row_names = TRUE,
    show_column_names = TRUE,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    right_annotation = row_ha,
    row_names_gp = gpar(fontsize = 10),# reduce font size for many terms
    border = TRUE,
    width = unit(10, "cm")   # <<< shrink heatmap width
)
# Save to PDF
pdf(here(plot_dir, "bp_GO_heatmap.pdf"), width = 15, height = 12)
draw(ht)
dev.off()

# set ontology names and output file names
ont_list <- c("BP", "CC", "MF")
file_suffix <- c("BP", "CC", "MF")
# > colnames(go_result[["BP"]]@compareClusterResult)
#  [1] "Cluster"          "DE_class_cluster" "ID"               "Description"     
#  [5] "GeneRatio"        "BgRatio"          "RichFactor"       "FoldEnrichment"  
#  [9] "zScore"           "pvalue"           "p.adjust"         "qvalue"          
# [13] "geneID"           "Count"    
# ---------------------------------------
# extract DEG list per GO term
# ---------------------------------------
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
extract_go_genes <- function(res, ontology) {

    res |>
        filter(p.adjust < 0.05) |>
        separate_rows(geneID, sep = "/") |>
        group_by(ID, Description) |>
        summarise(
            Ontology = ontology,
            clusters = paste(unique(DE_class_cluster), collapse = ","),
            pvalue = min(pvalue),
            p.adjust = min(p.adjust),
            qvalue = min(qvalue),
            Count = max(Count),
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
# ---------------------------------------
# loop for BP / CC / MF
# ---------------------------------------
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
library('tidyr')
library("readr")
all_go <- map_dfr(ont_list, function(ont) {

    res <- go_result[[ont]]@compareClusterResult

    extract_go_genes(res, ontology = ont)
})


write_csv(
    all_go,
    here(data_dir, "GO_sig_terms_genes_ALL_LSIM.csv")
)


##check overlap with old
old_go <- read_csv(here("processed-data", "06_differential_expression", "09_GO", "post_drop","GO_sig_terms_genes_ALL_LSIM.csv"))
new_go <- read_csv(here(data_dir, "GO_sig_terms_genes_ALL_LSIM.csv"))

old_terms <- old_go |>
    distinct(Ontology, ID)

new_terms <- new_go |>
    distinct(Ontology, ID)

comparison <- full_join(
    old_terms |> mutate(old = TRUE),
    new_terms |> mutate(new = TRUE),
    by = c("Ontology", "ID")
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

comparison |> count(Ontology, status)


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()



data_dir <- here("processed-data", "06_differential_expression", "09_GO","offset")
new_go <- read_csv(here(data_dir, "GO_sig_terms_genes_ALL_LSIM.csv"))
old_go <- read_csv(here("processed-data", "06_differential_expression", "09_GO", "post_drop","GO_sig_terms_genes_ALL_LSIM.csv"))

selected_GO1 <- c(
    "GO:0016591",
    "GO:0005669",
    "GO:0016251",
    "GO:0140223",
    "GO:1902554"
)
selected_GO1[selected_GO1 %in% new_go$ID]      # present
selected_GO1[!selected_GO1 %in% new_go$ID]     # missing [1] "GO:1902554"
data.frame(
  GO_ID = selected_GO1,
  present = selected_GO1 %in% new_go$ID
)
#        GO_ID present
# 1 GO:0016591    TRUE
# 2 GO:0005669    TRUE
# 3 GO:0016251    TRUE
# 4 GO:0140223    TRUE
# 5 GO:1902554   FALSE
old_go |>
  dplyr::filter(ID %in% selected_GO1, !ID %in% new_go$ID) |>
  dplyr::select(ID, Description)
selected_GO2 <- c(
    "GO:0003954",
    "GO:0098803",
    "GO:0005743",
    "GO:0033108",
    "GO:0005744",
    "GO:0045259",
    "GO:0140662",
    "GO:0051082",
    "GO:0004601",
    "GO:0016209",
    "GO:0051409",
    "GO:0006631",
    "GO:0047617"
)
data.frame(
  GO_ID = selected_GO2,
  present = selected_GO2 %in% new_go$ID
)
mito_terms <- new_go |>
  dplyr::filter(
    stringr::str_detect(
      Description,
      stringr::regex(
        "mitochond|respirat|antioxid|ATP|NADH|oxidative|electron transport|redox",
        ignore_case = TRUE
      )
    )
  ) |>
  dplyr::select(ID, Description, Ontology, clusters, p.adjust, Count)

mito_terms

selected_GO3 <- c(
    "GO:0014069",
    "GO:0032279",
    "GO:0099560",
    "GO:0099175",
    "GO:0008021",
    "GO:0048786",
    "GO:0005267",
    "GO:0034702",
    "GO:0043197",
    "GO:0002274",
    "GO:0006909",
    "GO:0050321",
    "GO:0048156",
    "GO:0030426",
    "GO:0150034"
)
data.frame(
  GO_ID = selected_GO3,
  present = selected_GO3 %in% new_go$ID
)