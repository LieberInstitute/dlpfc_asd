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
data_dir_muscat <- here("processed-data", "06_differential_expression", "03b_muscat", "test_probeset")
if (!dir.exists(data_dir_muscat)) dir.create(data_dir_muscat, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "03b_muscat")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
pb_det <- readRDS(here(data_dir,"spe_muscat_det.rds")) #k=12
pb_sum <- readRDS(here(data_dir,"spe_muscat_sum.rds")) #k=12

gene_info <- rowData(pb_sum)
gene_map <- data.frame(
    gene = rownames(gene_info),
    gene_name = gene_info$gene_name,
    stringsAsFactors = FALSE
)

# Code for looping pbDS() through each domain
## fix ncells per sample-cluster combination

is_mito_sum <- as.logical(rowData(pb_sum)$is_mito)
pbDS_loop <- vector("list", 12)
names(pbDS_loop) <- assayNames(pb_sum)
for (domain in assayNames(pb_sum)) {
    message(Sys.time(), " processing domain ", domain)
    pb_sum_subset <- pb_sum
    assays(pb_sum_subset) <- assays(pb_sum)[domain]

    pb_sum_subset$expr_chrM <- colSums(assay(pb_sum_subset, 1)[is_mito_sum, , drop = FALSE])
    pb_sum_subset$sum_umi <- colSums(assay(pb_sum_subset, 1))
    pb_sum_subset$expr_chrM_ratio <- pb_sum_subset$expr_chrM / pb_sum_subset$sum_umi
    pb_sum_subset$ncells <- sapply(int_colData(pb_sum)$n_cells, function(x)
        x[[domain]])
    int_colData(pb_sum_subset)$n_cells <- lapply(int_colData(pb_sum)$n_cells, function(x)
        x[domain])

    design_sum <- model.matrix( ~ diagnosis * expr_chrM_ratio + Visium_Reagent + ncells + age,
        data = colData(pb_sum_subset))
    # colnames(design)
    # design[ , 6]
    coef <- which(colnames(design_sum) == "diagnosisAutism")
    print(coef)

    pbDS_loop[[domain]] <- pbDS(
        pb_sum_subset,
        method = "edgeR",
        design = design_sum,
        coef = coef,
        filter = "genes"
    )
}

sapply(pbDS_loop, function(x) {
    tapply(x$table[[1]][[1]]$p_adj.loc, sign(x$table[[1]][[1]]$logFC), function(y)
        sum(y < 0.10))
})

lapply(pbDS_loop, function(x) {
    tapply(x$table[[1]][[1]]$p_adj.loc, sign(x$table[[1]][[1]]$logFC), function(y)
        rownames(pb_sum)[which(y < 0.10)])
})

## save pbDS data ## cant save .rds object, stack error.
# Extract the D08 domain from the loop list
d08_result <- pbDS_loop[["Sp12D08"]]

# extract DE table
deg_table <- d08_result$table[[1]][[1]]

# filter DEGs with adjusted p-value < 0.10
deg_filtered <- deg_table[deg_table$p_adj.loc < 0.20, , drop = FALSE]

# merge with gene_map to get gene names
deg_annotated <- merge(deg_filtered, gene_map, by = "gene", all.x = FALSE)  # only keep genes with name

# add Regulation column based on logFC
deg_annotated$Regulation <- ifelse(deg_annotated$logFC > 0, "Upregulated", "Downregulated")

# select columns
deg_final <- deg_annotated[, c("cluster_id", "gene_name", "p_adj.loc", "logFC", "Regulation")]

# save csv
output_file <- here(data_dir_muscat, "pbDS_Sp12D08_DEGs_model4_fdr2.csv")
write.csv(deg_final, output_file, row.names = FALSE)

## pbDD()
is_mito_sum <- as.logical(rowData(pb_det)$is_mito)
pbDD_loop <- vector("list", 12)
names(pbDD_loop) <- assayNames(pb_det)
for (domain in assayNames(pb_det)) {
    message(Sys.time(), " processing domain ", domain)
    pb_det_subset <- pb_det
    assays(pb_det_subset) <- assays(pb_sum)[domain] # pb_det gives binarized gene expression counts

    pb_det_subset$expr_chrM <- colSums(assay(pb_det_subset, 1)[is_mito_sum, , drop = FALSE])
    pb_det_subset$sum_umi <- colSums(assay(pb_det_subset, 1))
    pb_det_subset$expr_chrM_ratio <- pb_det_subset$expr_chrM / pb_det_subset$sum_umi
    pb_det_subset$ncells <- sapply(int_colData(pb_det)$n_cells, function(x)
        x[[domain]])
    int_colData(pb_det_subset)$n_cells <- lapply(int_colData(pb_det)$n_cells, function(x)
        x[domain])

    design_det <- model.matrix( ~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
        data = colData(pb_det_subset))

    coef <- which(colnames(design_det) == "diagnosisAutism")
    print(coef)

    pbDD_loop[[domain]] <- pbDD(
        pb_det_subset,
        design = design_det,
        coef = coef,
        filter = "genes"
    )
}

summary_list <- list()

for (domain in assayNames(pb_det)) {
    tbl <- pbDD_loop[[domain]]$table[[1]]
    tbl_fil <- lapply(tbl, function(u) {
        u |>
            filter(p_adj.loc < 0.2) |>
            arrange(p_adj.loc)
    })
    n_de <- vapply(tbl_fil, nrow, numeric(1))
    p_de <- format(n_de / nrow(pb_det) * 100, digits = 3)

    summary_list[[domain]] <- data.frame(
        Domain = names(n_de),
        `#DD` = n_de,
        `%DD` = p_de,
        check.names = FALSE,
        row.names = NULL
    )
}
summary_df_all <- do.call(rbind, summary_list)
print(summary_df_all)

## function to check DD genes per domain
ann_all_domains <- list()

for (domain in assayNames(pb_det)) {
    tbl <- pbDD_loop[[domain]]$table[[1]] # Extract the table for the domain

    tbl_fil <- lapply(tbl, function(u) {
        u |>
            filter(p_adj.loc < 0.2) |> # filter for sig genes
            arrange(p_adj.loc)
    })

    if (all(vapply(tbl_fil, nrow, integer(1)) == 0)) {
        next  # check if all are empty- then skip this domain
    }

    ann_list <- lapply(tbl_fil, function(df) {
        left_join(df, gene_map, by = "gene") # joining gene_name
    })

    ann_all_domains[[domain]] <- ann_list
}
ann_all_domains

#save DD genes
combined_all <- bind_rows(lapply(names(ann_all_domains), function(domain) {
    bind_rows(ann_all_domains[[domain]], .id = "cluster") |>
        mutate(domain = domain)
}))

DD_file <- here(data_dir_muscat, "all_DD_genes_model4_fdr2.csv")
write.csv(combined_all, DD_file, row.names = FALSE)

# gene_matches_pbDD <- lapply(ann_list, function(df) {
#     intersect(deg_final$gene_name, df$gene_name)
# })
# gene_matches_dge <- lapply(ann_list, function(df) {
#     intersect(dge_model4$gene_name, df$gene_name)
# })



# ##### run DD analysis #######
# define design models
# design_det <- model.matrix(~ diagnosis + expr_chrM_ratio + Visium_Reagent + age,
#                        data = colData(pb_det))
# design_det_m4 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age,
#                        data = colData(pb_det))
# colnames(design)
# design[ , 6]
# coef <- which(colnames(design) == "diagnosisAutism") #should be numeric not string like "diagnosisAutism"
# coef_i <- which(colnames(design) == "diagnosisAutism:expr_chrM_ratio") #diagnosisAutism:expr_chrM_ratio
# # model4
# res_DD <- pbDD(pb_det, design = design_det, coef = coef, filter="genes")#default min_cells=10
# res_DD_none <- pbDD(pb_det, design = design_det, coef = coef, min_cells=0, filter="none")#default min_cells=10
# res_DD_none_m4 <- pbDD(pb_det, design = design_det_m4, coef = coef, min_cells=0, filter="none")#default min_cells=10
# res_DD_none_m6 <- pbDD(pb_det, design = design_det_m4, coef = coef_i, min_cells=0, filter="none")
#
# str(res_DD, max.level = 2)
# tbl <- res_DD_none$table[[1]]  # check the First comparison
# tbl_m4 <- res_DD_none_m4$table[[1]]
# tbl_m6 <- res_DD_none_m6$table[[1]]
#
# names(tbl) # one dataframe per cluster
#  # [1] "Sp12D01" "Sp12D02" "Sp12D03" "Sp12D04" "Sp12D05" "Sp12D06" "Sp12D07"
#  # [8] "Sp12D08" "Sp12D09" "Sp12D10" "Sp12D11" "Sp12D12"
# head(tbl$Sp12D08)         # View top rows of one spatial domain/cluster
# tbl$Sp12D08[tbl$Sp12D08$p_adj.loc < 0.2, ]
#
#
# # Extract gene ID to gene_name mapping from rowData
# gene_info <- rowData(pb_det)
# gene_map <- data.frame(
#   gene = rownames(gene_info),
#   gene_name = gene_info$gene_name,
#   stringsAsFactors = FALSE
# )
#
# process_dd_results <- function(tbl, gene_map, pb_det=pb_det, fdr_thresh = 0.2) {
#   # Add gene_name to each cluster's table
#   tbl_named <- lapply(tbl, function(df) {
#     merge(df, gene_map, by = "gene", all.x = TRUE)
#   })
#
#   # filter by FDR, then sort by p-value
#   tbl_fil <- lapply(tbl_named, function(u) {
#     u |>
#       filter(p_adj.loc < fdr_thresh) |>
#       arrange(p_adj.loc)
#   })
#
#   # Summary of #DE genes and % of total
#   n_de <- vapply(tbl_fil, nrow, numeric(1))
#   p_de <- format(n_de / nrow(pb_det) * 100, digits = 3)
#   summary_df <- data.frame(Cluster = names(n_de), "#DD" = n_de, "%DD" = p_de, check.names = FALSE)
#   print(summary_df)
#
#   # Return processed results
#   return(list(
#     named = tbl_named, filtered = tbl_fil, summary = summary_df
#   ))
# }
#
# dd_summary <- process_dd_results(tbl = tbl, gene_map = gene_map, pb_det=pb_det)
# #         Cluster #DD     %DD
# # Sp12D01 Sp12D01   0 0.00000
# # Sp12D02 Sp12D02   2 0.01192
# # Sp12D03 Sp12D03   2 0.01192
# # Sp12D04 Sp12D04   2 0.01192
# # Sp12D05 Sp12D05   0 0.00000
# # Sp12D06 Sp12D06   0 0.00000
# # Sp12D07 Sp12D07   1 0.00596
# # Sp12D08 Sp12D08   0 0.00000
# # Sp12D09 Sp12D09   0 0.00000
# # Sp12D10 Sp12D10   0 0.00000
# # Sp12D11 Sp12D11   1 0.00596
# # Sp12D12 Sp12D12   3 0.01788
#
#
# de_gs_by_k <- map(dd_summary$filtered, "gene_name")
# # print("Number of DE genes per cluster:")
# # print(sapply(de_gs_by_k, length))
# print("Gene sets genes per cluster:")
# print(lapply(de_gs_by_k, head))
# pdf(here(plot_dir, "de_gs_by_k12.pdf"), width = 8, height = 8)
# upset(fromList(de_gs_by_k))
# dev.off()
#
#
# res_DS <- pbDS(pb_sum, method = "edgeR", design = design_sum, coef = coef, filter="genes")#default min_cells=10
# ##################
# # define domain list
# domains <- names(res_DD$table[[1]])
#
# # Extract gene_id -> gene_name mapping
gene_info <- rowData(pb_det)
gene_map <- data.frame(
  gene = rownames(gene_info),
  gene_name = gene_info$gene_name,
  stringsAsFactors = FALSE
)
#
# # start PDF device to save all plots into one file
# pdf(here(plot_dir, "DD_DE_pval_scatter_all_domains_try.pdf"), width = 6, height = 4.5)
#
# for (domain in domains) {
#   # Extract results for each domain
#   DD_res <- res_DD$table[[1]][[domain]]
#   DE_res <- res_DS$table[[1]][[domain]]
#
#   # check
#   if (!all(c("gene", "p_val") %in% colnames(DE_res)) ||
#       !all(c("gene", "p_val") %in% colnames(DD_res))) {
#     warning(paste("Missing expected columns in domain:", domain))
#     next
#   }
#
#   # merge DD and DE tables
#   plotData <- full_join(
#     DD_res[, c("gene", "p_val", "p_adj.loc", "logFC")],
#     DE_res[, c("gene", "p_val", "p_adj.loc", "logFC")],
#     by = "gene",
#     suffix = c("_DD", "_DE")
#   )
#
#   # Add gene names
#   plotData <- plotData |>
#     mutate(
#       gene_name = gene_map$gene_name[match(gene, gene_map$gene)]
#     ) |>
#     rename(DE_FDR = p_adj.loc_DE, DD_FDR = p_adj.loc_DD, logFC_DD = logFC_DD, logFC_DE = logFC_DE)
#
#   # Replace NAs with conservative defaults
#   plotData <- plotData |> mutate(
#     DD_FDR = ifelse(is.na(DD_FDR), 1, DD_FDR),
#     DE_FDR = ifelse(is.na(DE_FDR), 1, DE_FDR),
#     p_val_DD = ifelse(is.na(p_val_DD), 1, p_val_DD),
#     p_val_DE = ifelse(is.na(p_val_DE), 1, p_val_DE),
#     logFC_DD = ifelse(is.na(logFC_DD), 0, logFC_DD),
#     logFC_DE = ifelse(is.na(logFC_DE), 0, logFC_DE)
#   )
#
#   logFC_thresh <- 1
#   fdr_thresh <- 0.2
#
#   # classify categories based on FDR threshold
#   plotData <- plotData |> mutate(
#     # Flags for significance + effect size in DD and DE
#     DD_sig = (DD_FDR < fdr_thresh), #& (abs(logFC_DD) > logFC_thresh),
#     DE_sig = (DE_FDR < fdr_thresh), #& (abs(logFC_DE) > logFC_thresh),
#
#     # Assign category based on these flags
#     Category = case_when(
#       DD_sig & !DE_sig ~ "DD only",
#       DE_sig & !DD_sig ~ "DE only",
#       DD_sig & DE_sig  ~ "Both",
#       TRUE             ~ "Neither"
#     )
#   )
#
#   # Scatter plot
#   limit_add <- 1
#   max_val <- max(-log10(plotData$p_val_DD), -log10(plotData$p_val_DE), na.rm = TRUE) + limit_add
#
#   plot_pval <- ggplot(plotData, aes(x = -log10(p_val_DD), y = -log10(p_val_DE), color = Category)) +
#     geom_abline(slope = 1, intercept = 0, alpha = 0.4, linetype = "dashed") +
#     geom_point(size = 0.9, stroke = 0.8) +
#     scale_color_manual(values = c("Both" = "#009E73",
#                                   "DD only" = "#CC79A7",
#                                   "DE only" = "#D55E00",
#                                   "Neither" = "black")) +
#     xlim(0, max_val) +
#     ylim(0, max_val) +
#     theme_bw() +
#     labs(
#       title = paste("DD vs DE p-values for", domain),
#       x = "-log10(DD p-value)",
#       y = "-log10(DE p-value)"
#     )
#
#   print(plot_pval) # Add to the PDF
# }
#
# dev.off()
#
