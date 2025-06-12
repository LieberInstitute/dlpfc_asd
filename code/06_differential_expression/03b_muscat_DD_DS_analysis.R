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
plot_dir <- here("plots", "06_differential_expression", "03b_muscat")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
pb_det <- readRDS(here(data_dir,"spe_muscat_det.rds")) #k=12
pb_sum <- readRDS(here(data_dir,"spe_muscat_sum.rds")) #k=12

## define design models
design <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
                       data = colData(pb_det))
# colnames(design)
# design[ , 6]
design_sum <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
                       data = colData(pb_sum))
coef <- 2 #should be numeric not string like "diagnosisAutism"
coef_i <- 6 #diagnosisAutism:expr_chrM_ratio



##### run DD analysis #######
# model4
res_DD <- pbDD(pb_det, design = design, coef = coef, filter="genes")#default min_cells=10
#res_DD <- pbDD(pb_det, design = design, coef = coef, min_cells=0, filter="none")#default min_cells=10
str(res_DD, max.level = 2)
tbl <- res_DD$table[[1]]  # check the First comparison
names(tbl) # one dataframe per cluster
 # [1] "Sp12D01" "Sp12D02" "Sp12D03" "Sp12D04" "Sp12D05" "Sp12D06" "Sp12D07"
 # [8] "Sp12D08" "Sp12D09" "Sp12D10" "Sp12D11" "Sp12D12"
head(tbl$Sp12D08)         # View top rows of one spatial domain/cluster
tbl$Sp12D08[tbl$Sp12D08$p_adj.loc < 0.2, ]

# model6 interaction coef
res_DD_i <- pbDD(pb_det, design = design, coef = coef_i, min_cells=0, filter="genes")#default min_cells=10
str(res_DD_i, max.level = 2)
tbl_i <- res_DD_i$table[[1]]  # check the First comparison
tbl_i$Sp12D08[tbl_i$Sp12D08$p_adj.loc < 0.2, ]


# Extract gene ID to gene_name mapping from rowData
gene_info <- rowData(pb_det)
gene_map <- data.frame(
  gene = rownames(gene_info),
  gene_name = gene_info$gene_name,
  stringsAsFactors = FALSE
)

process_dd_results <- function(tbl, gene_map, pb_det, logFC_thresh = 1, fdr_thresh = 0.2) {
  # Add gene_name to each cluster's table
  tbl_named <- lapply(tbl, function(df) {
    merge(df, gene_map, by = "gene", all.x = TRUE)
  })

  # filter by FDR and logFC, then sort by p-value
  tbl_fil <- lapply(tbl_named, function(u) {
    u |>
      filter(p_adj.loc < fdr_thresh, abs(logFC) > logFC_thresh) |>
      arrange(p_adj.loc)
  })

  # Summary of #DE genes and % of total
  n_de <- vapply(tbl_fil, nrow, numeric(1))
  p_de <- format(n_de / nrow(pb_det) * 100, digits = 3)
  summary_df <- data.frame(Cluster = names(n_de), "#DD" = n_de, "%DD" = p_de, check.names = FALSE)
  print(summary_df)

  # Return processed results
  return(list(
    named = tbl_named, filtered = tbl_fil, summary = summary_df
  ))
}

dd_summary <- process_dd_results(
  tbl = tbl,
  gene_map = gene_map,
  pb_det = pb_det,  # important for computing % of DE
  logFC_thresh = 1,
  fdr_thresh = 0.2
)
######## filter="none"
#         Cluster #DD     %DD
# Sp12D01 Sp12D01   0 0.00000
# Sp12D02 Sp12D02  15 0.08938
# Sp12D03 Sp12D03   1 0.00596
# Sp12D04 Sp12D04   6 0.03575
# Sp12D05 Sp12D05   5 0.02979
# Sp12D06 Sp12D06   2 0.01192
# Sp12D07 Sp12D07   4 0.02384
# Sp12D08 Sp12D08   6 0.03575
# Sp12D09 Sp12D09   0 0.00000
# Sp12D10 Sp12D10   5 0.02979
# Sp12D11 Sp12D11   6 0.03575
# Sp12D12 Sp12D12   2 0.01192


##########filter="genes"
#         Cluster #DD     %DD
# Sp12D01 Sp12D01   0 0.00000
# Sp12D02 Sp12D02   0 0.00000
# Sp12D03 Sp12D03   0 0.00000
# Sp12D04 Sp12D04   0 0.00000
# Sp12D05 Sp12D05   0 0.00000
# Sp12D06 Sp12D06   0 0.00000
# Sp12D07 Sp12D07   0 0.00000
# Sp12D08 Sp12D08   0 0.00000
# Sp12D09 Sp12D09   0 0.00000
# Sp12D10 Sp12D10   1 0.00596
# Sp12D11 Sp12D11   0 0.00000
# Sp12D12 Sp12D12   0 0.00000

de_gs_by_k <- map(dd_summary$filtered, "gene_name")
# print("Number of DE genes per cluster:")
# print(sapply(de_gs_by_k, length))
print("Gene sets genes per cluster:")
print(lapply(de_gs_by_k, head))
pdf(here(plot_dir, "de_gs_by_k12.pdf"), width = 8, height = 8)
upset(fromList(de_gs_by_k))
dev.off()

dd_summary_i <- process_dd_results(
  tbl = tbl_i,
  gene_map = gene_map,
  pb_det = pb_det,  # important for computing % of DE
  logFC_thresh = 1,
  fdr_thresh = 0.2
)
de_gs_by_k_i <- map(dd_summary_i$filtered, "gene_name")
# print("Number of DE genes per cluster:")
# print(sapply(de_gs_by_k_i, length))
print("Gene sets genes per cluster:")
print(lapply(de_gs_by_k_i, head))
pdf(here(plot_dir, "de_gs_by_k12_i.pdf"), width = 8, height = 8)
upset(fromList(de_gs_by_k_i))
dev.off()


################################################################################
## Stagewise analysis
design_sum <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
                       data = colData(pb_sum))

# Step1: The null hypothesis for this test is that the gene is neither DD, nor DE.
res_DS <- pbDS(pb_sum, method = "edgeR", design = design_sum, coef = coef, min_cells=0, filter="none")
str(res_DS, max.level = 2)

res_DS_i <- pbDS(pb_sum, method = "edgeR", design = design_sum, coef = coef_i, min_cells=0, filter="none")
str(res_DS, max.level = 2)

# Step2:post-hoc tests on the differential genes from step1 to unravel whether they are DD, DE or both
res <- stagewise_DS_DD(res_DS, res_DD)
# Add gene_name to each cluster's result
# res_named <- lapply(res[[1]], function(df) {
#   df$gene_name <- gene_map$gene_name[match(df$gene, gene_map$gene)]
#   df
# })
# head(res_named)
res[[1]] <- lapply(res[[1]], function(df) {
  df$gene_name <- gene_map$gene_name[match(df$gene, gene_map$gene)]
  df
})
head(res[[1]][[10]])# includes NA

res_filtered <- res[[1]][[2]][
  !is.na(res[[1]][[2]]$p_val.DS) & !is.na(res[[1]][[2]]$p_val.DD),
]
head(res_filtered)
# DataFrame with 6 rows and 8 columns
#              gene     p_adj  p_val.DS    p_val.DD  cluster_id        contrast
#       <character> <numeric> <numeric>   <numeric> <character>     <character>
# 1 ENSG00000135821 0.0156777  1.000000 0.004464665     Sp12D02 diagnosisAutism
# 2 ENSG00000119508 0.0156777  0.130646 0.006876190     Sp12D02 diagnosisAutism
# 3 ENSG00000148604 0.0156777  0.127129 0.006403950     Sp12D02 diagnosisAutism
# 4 ENSG00000026508 0.0156777  1.000000 0.006379718     Sp12D02 diagnosisAutism
# 5 ENSG00000134817 0.0012028  1.000000 0.000100239     Sp12D02 diagnosisAutism
# 6 ENSG00000123416 0.0312160  0.274288 0.016549731     Sp12D02 diagnosisAutism
#                                 res_DS                               res_DD
#                           <data.frame>                         <data.frame>
# 1 ENSG00000135821:Sp12D02:-2.39272:... ENSG00000135821:Sp12D02:-2.53604:...
# 2 ENSG00000119508:Sp12D02: 9.61464:... ENSG00000119508:Sp12D02: 6.51759:...
# 3 ENSG00000148604:Sp12D02:-5.67725:... ENSG00000148604:Sp12D02:-5.78107:...
# 4 ENSG00000026508:Sp12D02:-3.60018:... ENSG00000026508:Sp12D02:-3.83307:...
# 5 ENSG00000134817:Sp12D02:-3.93738:... ENSG00000134817:Sp12D02:-3.99878:...
# 6 ENSG00000123416:Sp12D02: 4.23693:... ENSG00000123416:Sp12D02: 5.95281:...

res_i <- stagewise_DS_DD(res_DS_i, res_DD_i)
res_i[[1]] <- lapply(res_i[[1]], function(df) {
  df$gene_name <- gene_map$gene_name[match(df$gene, gene_map$gene)]
  df
})
head(res_i[[1]][[8]])


## Comparison
# for each approach, get adjusted p-values across clusters
ps <- map_depth(res, 2, \(df) {
    data.frame(
        df[, c("gene", "cluster_id", "gene_name")],
        p_adj.stagewise=df$p_adj,
        p_adj.DS=df$res_DS$p_adj.loc,
        p_adj.DD=df$res_DD$p_adj.loc)
}) |>
    lapply(do.call, what=rbind) |>
    do.call(what=rbind) |>
    data.frame(row.names=NULL)
head(ps)
# ps_i <- map_depth(res_i, 2, \(df) {
#     data.frame(
#         df[, c("gene", "cluster_id")],
#         p_adj.stagewise=df$p_adj,
#         p_adj.DS=df$res_DS_i$p_adj.loc,
#         p_adj.DD=df$res_DD_i$p_adj.loc)
# }) |>
#     lapply(do.call, what=rbind) |>
#     do.call(what=rbind) |>
#     data.frame(row.names=NULL)
# head(ps_i)
# ps |> filter(cluster_id == "Sp12D08") |> arrange(p_adj.DD)

# for each approach & cluster, count number
# of genes falling below 5% FDR threshold
ns <- lapply(seq(0, 0.2, 0.005), \(th) {
    ps |>
        mutate(th=th) |>
        group_by(cluster_id, th) |>
        summarise(
            .groups="drop",
            across(starts_with("p_"),
            \(.) sum(. < th, na.rm=TRUE)))
}) |>
    do.call(what=rbind) |>
    pivot_longer(starts_with("p_"))
plot <- ggplot(ns, aes(th, value, col = name)) +
    geom_line(linewidth = 0.8, key_glyph = "point") +
    geom_vline(xintercept = 0.05, lty = 2, linewidth = 0.4) +
    guides(col = guide_legend(NULL, override.aes = list(size = 3))) +
    labs(x = "FDR threshold", y = "number of significantly\ndifferential genes") +
    facet_wrap( ~ cluster_id, scales = "free_y", nrow = 2) +
    theme_bw() + theme(panel.grid.minor = element_blank(),
        legend.key.size = unit(0.5, "lines"))

plot_name <- "nsig_DEGs_k12_model4.png"
ggsave(filename = here(plot_dir, plot_name), plot = plot, width = 12, height = 8)


# Check each cluster in res[[1]], keep if not all NA in p_val.DS and p_val.DD
valid_clusters_idx <- which(sapply(res[[1]], function(df) {
  any(!is.na(df$p_val.DS)) & any(!is.na(df$p_val.DD))
}))

valid_clusters_idx
# Sp12D02 Sp12D04 Sp12D06 Sp12D07 Sp12D10 Sp12D11
#       2       4       6       7      10      11

## scatter plot
plot_cluster_scatter <- function(res_df, top_n = 10, nudge_x = 0.3, nudge_y = 0.3) {
  # Prepare data frame with needed columns
  scatter_df <- data.frame(
    gene = res_df$gene,
    DD_pval = res_df$p_val.DD,
    DE_pval = res_df$p_val.DS,
    stage_FDR = res_df$p_adj
  )

  # Replace NAs with 1 (non-significant)
  scatter_df$DD_pval[is.na(scatter_df$DD_pval)] <- 1
  scatter_df$DE_pval[is.na(scatter_df$DE_pval)] <- 1
  #scatter_df$stage_FDR[is.na(scatter_df$stage_FDR)] <- 1

  # Adjust p-values
  scatter_df$DD_FDR <- res_df$res_DD$p_adj.loc
  scatter_df$DE_FDR <- res_df$res_DS$p_adj.loc

  # Categorize genes
  scatter_df <- scatter_df|>
    mutate(Category = case_when(
      DD_FDR >= 0.2& DE_FDR >= 0.2~ "Neither",
      DD_FDR <  0.2& DE_FDR >= 0.2~ "DD only",
      DD_FDR >= 0.2& DE_FDR <  0.2~ "DE only",
      DD_FDR <  0.2& DE_FDR <  0.2~ "Both"
    ))|>
    mutate(Stagewise = ifelse(stage_FDR <= 0.2, "yes", "no"),
           log10_DD = -log10(DD_pval),
           log10_DE = -log10(DE_pval))

  # Select genes below y=x line with high DE signal for labeling
  genes_to_label <- scatter_df|>
    filter(log10_DE > log10_DD, log10_DE > 3)|>
    arrange(desc(log10_DE))|>
    slice_head(n = top_n)|>
    pull(gene)

  # Plot
  p <- ggplot(scatter_df, aes(x = log10_DD, y = log10_DE, color = Category)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
    geom_label_repel(data = scatter_df|> filter(gene %in% genes_to_label),
                     aes(label = gene),
                     size = 3,
                     fill = "white",
                     color = "black",
                     nudge_x = nudge_x,
                     nudge_y = nudge_y,
                     segment.color = "grey50",
                     max.overlaps = Inf) +
    xlim(0, 5) + ylim(0, 4) +
    labs(x = "-log10(p-value) DD",
         y = "-log10(p-value) DE",
         color = "Gene Category",
         title = paste0("pval-pval plot, cluster ", unique(res_df$cluster_id))) +
    theme_bw() +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 10),
      plot.title = element_text(size = 12, face = "bold")
    )

  return(p)
}

plots <- lapply(valid_clusters_idx, function(i) {
  plot_cluster_scatter(res[[1]][[i]])
})

# Save all cluster plots automatically
for (i in seq_along(plots)) {
  filename <- here(plot_dir, paste0("cluster_plot", i, ".png"))
  ggsave(filename = filename, plot = plots[[i]], width = 7, height = 7)
}




# scatter_df <- ps |>
#   filter(!is.na(p_adj.DS) & !is.na(p_adj.DD))|>
#   mutate(
#     neglog10_DS = -log10(p_adj.DS),
#     neglog10_DD = -log10(p_adj.DD)
#   )
#
# top_genes <- ps|>
#   filter(cluster_id == "Sp12D08")|>
#   arrange(p_adj.DD)|>
#   slice(1:3)|>
#   pull(gene)
#
# scatter_plot <- ggplot(scatter_df, aes(x = neglog10_DS, y = neglog10_DD)) +
#   geom_point(alpha = 0.6, size = 1) +
#   labs(
#     x = expression(-log[10]~(FDR[DS])),
#     y = expression(-log[10]~(FDR[DD])),
#     title = "pval-pval plot"
#   ) +
#   theme_bw() +
#   theme(
#     plot.title = element_text(size = 11, face = "bold"),
#     legend.position = "none",
#     panel.grid.minor = element_blank()
#   )
#
# # Add labels for selected genes
# scatter_plot_annotated <- scatter_plot +
#   geom_label_repel(
#     data = scatter_df|> filter(gene %in% top_genes),
#     aes(label = gene),
#     size = 3,
#     fill = "white",
#     color = "black",
#     box.padding = 1.5,
#     point.padding = 0.5,
#     segment.color = 'grey50',
#     min.segment.length = 0
#   )
# ggsave(
#   filename = here(plot_dir, "pval_scatter.png"),
#   plot = scatter_plot_annotated,
#   width = 6, height = 4.5
# )
