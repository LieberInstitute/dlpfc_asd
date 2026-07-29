library(here)
library(tidyverse)
library(SpatialExperiment)
library(HDF5Array)
library(rtracklayer)
library(sessioninfo)

v1_spe_dir = '/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/04_feature_selection'
v2_spe_dir = here("processed-data", "99_round_effect_test", "spe_ASD")
other_genes_path = here(
    "processed-data", "06_differential_expression", "08_UpSet",
    "Other Genes With Excluded Probes.txt"
)
excluded_genes_path = here(
    "processed-data", "06_differential_expression", "08_UpSet",
    "Excluded Genes.txt"
)
probe_set_path = here(
    "raw-data", "sample_info",
    "Visium_Human_Transcriptome_Probe_Set_v2.0_GRCh38-2020-A.csv"
)
v2_greater_path = here(
    "processed-data", "07_probe_issues", "v2_greater_genes.csv"
)
gtf_path = '/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2020-A/genes/genes.gtf'
plot_dir = here("plots", "07_probe_issues")
lot1_donors = c("Br1204", "Br2701", "Br5572", "Br6279", "Br8218")
lot2_donors = c("Br2371", "Br6197", "Br5558")
gene_colors = c(
    "Other Genes" = "#D98324",
    "Excluded Genes" = "#A40606",
    "Remaining Genes" = "#0E98E3"
)

dir.create(plot_dir, showWarnings = FALSE)

################################################################################
#   Load and preprocess v1 SPE
################################################################################

#   Subset to NTC samples from both lots
v1_spe = loadHDF5SummarizedExperiment(v1_spe_dir, prefix = 'spe_n120_postQC_norm_')
stopifnot(all(lot1_donors %in% v1_spe$brnum))
stopifnot(all(lot2_donors %in% v1_spe$brnum))
v1_spe = v1_spe[, v1_spe$brnum %in% c(lot1_donors, lot2_donors)]

v1_spe$donor = v1_spe$brnum
v1_spe$sample_id = paste0('v1_', v1_spe$donor)
v1_spe$lot = ifelse(v1_spe$donor %in% lot1_donors, 1, 2)
v1_spe$visium_version = 'v1'
v1_spe$BayesSpace_PCA_Harmony_k07 = NA

#   Trim object to allow cbind later
colData(v1_spe) = colData(v1_spe)[
    ,
   c(
        "key", "sample_id", "donor", "lot", "sum_umi", "visium_version",
        "BayesSpace_PCA_Harmony_k07"
    )
]
assays(v1_spe)$logcounts = as(assays(v1_spe)$logcounts, "dgCMatrix")

#   Read in full set of genes profiled by Visium v2
probe_set = read_csv(probe_set_path, skip = 5, show_col_types = FALSE) |>
    filter(included) |>
    pull(gene_id) |>
    unique()

#   Reconstruct counts matrix with the full gene set, filling in zeros for
#   missing genes
empty_genes = setdiff(probe_set, rownames(v1_spe))
empty_mat = Matrix(0, nrow = length(empty_genes), ncol = ncol(v1_spe))
rownames(empty_mat) = empty_genes
counts_mat = rbind(assays(v1_spe)$logcounts, empty_mat)[probe_set, ]

#   Rebuild minimal object with the full gene set
v1_spe = SpatialExperiment(
    assays = list(logcounts = counts_mat),
    colData = colData(v1_spe)
)

################################################################################
#   Load and preprocess v2 SPE
################################################################################

v2_spe = loadHDF5SummarizedExperiment(v2_spe_dir)

#   Subset to NTC samples from both lots
stopifnot(all(lot1_donors %in% v2_spe$sample_id))
stopifnot(all(lot2_donors %in% v2_spe$sample_id))
v2_spe = v2_spe[, v2_spe$sample_id %in% c(lot1_donors, lot2_donors)]

v2_spe$donor = v2_spe$sample_id
v2_spe$sample_id = paste0('v2_', v2_spe$donor)
v2_spe$lot = ifelse(v2_spe$donor %in% lot1_donors, 1, 2)
v2_spe$visium_version = 'v2'

#   Trim object to allow cbind later
colData(v2_spe) = colData(v2_spe)[
   ,
   c(
        "key", "sample_id", "donor", "lot", "sum_umi", "visium_version",
        "BayesSpace_PCA_Harmony_k07"
    )
]
assays(v2_spe)$logcounts = as(assays(v2_spe)$logcounts, "dgCMatrix")

#   Reconstruct counts matrix with the full gene set, filling in zeros for
#   missing genes
empty_genes = setdiff(probe_set, rownames(v2_spe))
empty_mat = Matrix(0, nrow = length(empty_genes), ncol = ncol(v2_spe))
rownames(empty_mat) = empty_genes
counts_mat = rbind(assays(v2_spe)$logcounts, empty_mat)[probe_set, ]

#   Rebuild minimal object with the full gene set
v2_spe = SpatialExperiment(
    assays = list(logcounts = counts_mat),
    colData = colData(v2_spe)
)

################################################################################
#   Merge v1 and v2 objects
################################################################################

spe = cbind(v1_spe, v2_spe)
rm(v1_spe, v2_spe)
gc()

#   Add in gene symbol
gtf = import(gtf_path) |>
    as.data.frame() |>
    as_tibble() |>
    filter(type == "gene") |>
    select(gene_id, gene_name)
stopifnot(all(rownames(spe) %in% gtf$gene_id))
rowData(spe) = gtf[match(rownames(spe), gtf$gene_id), ]

################################################################################
#   Read in sets of problematic genes from 10X
################################################################################

#   Read in vector of genes with at least one bad probe and all bad probes,
#   respectively
other_genes = read_delim(
        other_genes_path, col_names = c('ensembl', 'symbol'), delim = "|"
    ) |>
    pull(ensembl)
excluded_genes = read_delim(
        excluded_genes_path, col_names = c('ensembl', 'symbol'), delim = "|"
    ) |>
    pull(ensembl)

################################################################################
#   Plots
################################################################################

#-------------------------------------------------------------------------------
#   Total UMI by lot and visium version
#-------------------------------------------------------------------------------

label_df = colData(spe) |>
    as_tibble() |>
    group_by(visium_version) |>
    summarize(
        fold_change = sprintf(
            '\nRelative FC: %.2f ',
            median(sum_umi[lot == 2]) / median(sum_umi[lot == 1])
        )
    )

p = ggplot(as_tibble(colData(spe))) +
    geom_violin(aes(x = factor(lot), y = sum_umi, color = factor(lot))) +
    geom_boxplot(
        aes(x = factor(lot), y = sum_umi, color = factor(lot)),
        outlier.shape = NA
    ) +
    geom_text(
        data = label_df, aes(label = fold_change),
        x = Inf, y = Inf, hjust = 1, vjust = 1, size = 6
    ) +
    facet_wrap(~ visium_version, nrow = 1) +
    theme_bw(base_size = 20) +
    guides(color = "none") +
    coord_cartesian(ylim = c(0, 25000)) +
    labs(x = "Lot", y = "Total UMI Per Spot")
pdf(file.path(plot_dir, "UMI_visium_version.pdf"))
print(p)
dev.off()

#-------------------------------------------------------------------------------
#   Total UMI by lot and k=7 BayesSpace domain
#-------------------------------------------------------------------------------

data_df = colData(spe) |>
    as_tibble() |>
    filter(visium_version == "v2") |>
    mutate(lot = factor(lot))

label_df = data_df |>
    group_by(BayesSpace_PCA_Harmony_k07) |>
    summarize(
        this_label = sprintf(
            '\nFC: %.2f \np = %s ',
            median(sum_umi[lot == 2]) / median(sum_umi[lot == 1]),
            signif(
                7 * t.test(sum_umi[lot == 1], sum_umi[lot == 2])$p.value, 2
            )
        )
    )

p = ggplot(data_df) +
    geom_violin(aes(x = lot, y = sum_umi, color = lot)) +
    geom_boxplot(
        aes(x = lot, y = sum_umi, color = lot),
        outlier.shape = NA
    ) +
    geom_text(
        data = label_df, aes(label = this_label),
        x = Inf, y = Inf, hjust = 1, vjust = 1, size = 6
    ) +
    facet_wrap(~ BayesSpace_PCA_Harmony_k07, nrow = 1) +
    theme_bw(base_size = 20) +
    guides(color = "none") +
    coord_cartesian(ylim = c(0, 25000)) +
    labs(x = "Lot", y = "Total UMI Per Spot")
pdf(file.path(plot_dir, "UMI_bayesspace.pdf"), width = 12, height = 5)
print(p)
dev.off()

#-------------------------------------------------------------------------------
#   Find mean expresion for each gene in each lot and visium version
#-------------------------------------------------------------------------------

exp_df_list = list()
for (this_lot in unique(spe$lot)) {
    exp_df_inner_list = list()
    for (donor in unique(spe$donor[spe$lot == this_lot])) {
        small_spe = spe[
            , (spe$donor == donor) & (spe$lot == this_lot)
        ]
        exp_df_inner_list[[donor]] = tibble(
            gene = rownames(small_spe),
            v1_mean = rowMeans(
                assays(small_spe)$logcounts[, small_spe$visium_version == "v1"]
            ),
            v2_mean = rowMeans(
                assays(small_spe)$logcounts[, small_spe$visium_version == "v2"]
            ),
            lot = this_lot,
            donor = donor
        )
    }

    #   For each gene and lot, take the mean of each donor's mean expression
    exp_df_list[[this_lot]] = do.call(rbind, exp_df_inner_list) |>
        group_by(gene, lot) |>
        summarize(v1_mean = mean(v1_mean), v2_mean = mean(v2_mean)) |>
        ungroup()
}

exp_df = do.call(rbind, exp_df_list) |>
    mutate(
        lot = factor(paste('Lot', lot), levels = c('Lot 1', 'Lot 2')),
        gene_group = factor(
            case_when(
                gene %in% other_genes ~ "Other Genes",
                gene %in% excluded_genes ~ "Excluded Genes",
                TRUE ~ "Remaining Genes"
            ),
            levels = c("Other Genes", "Excluded Genes", "Remaining Genes")
        )
    ) |>
    filter((v1_mean > 0) | (v2_mean > 0))

#   Export table of genes detected in v2 but not in v1
exp_df |>
    filter(v1_mean == 0, v2_mean > 0) |>
    group_by(lot) |>
    arrange(desc(v2_mean)) |>
    ungroup() |>
    dplyr::rename(gene_id = gene) |>
    mutate(
        gene_name = rowData(spe)$gene_name[match(gene_id, rowData(spe)$gene_id)]
    ) |>
    select(gene_id, gene_name, lot, v2_mean, gene_group) |>
    write_csv(v2_greater_path)

#-------------------------------------------------------------------------------
#   Scatterplot comparing v1 and v2 mean expression (all genes together)
#-------------------------------------------------------------------------------

cor_df = exp_df |>
    group_by(lot) |>
    summarize(
        cor_label = sprintf(
            'Cor: %.2f \n', cor(v1_mean, v2_mean, method = "spearman")
        )
    )

#   We want zeros to be visible with log10 scales, so this artificially
#   places zeros near the axis minima
exp_plot_df = exp_df |>
    mutate(
        v1_mean = ifelse(
            v1_mean == 0, 0.5 * min(v1_mean[v1_mean > 0]), v1_mean
        ),
        v2_mean = ifelse(
            v2_mean == 0, 0.5 * min(v2_mean[v2_mean > 0]), v2_mean
        )
    )

p = ggplot(exp_plot_df) +
    geom_point(
        aes(x = v1_mean, y = v2_mean, color = gene_group),
        size = 1, alpha = 0.3
    ) +
    facet_wrap(~ lot, nrow = 1) +
    geom_text(
        data = cor_df,
        aes(label = cor_label),
        x = Inf, y = -Inf, hjust = 1, vjust = 0, size = 6
    ) +
    geom_abline(slope = 1) +
    scale_x_log10(expand = c(0.02, 0.02)) +
    scale_y_log10(expand = c(0.02, 0.02)) +
    scale_color_manual(values = gene_colors) +
    theme_bw(base_size = 20) +
    labs(
        x = "v1 Mean Expression", y = "v2 Mean Expression",
        color = "Gene Group"
    ) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
pdf(file.path(plot_dir, "scatter_together.pdf"), width = 10, height = 5)
print(p)
dev.off()

#-------------------------------------------------------------------------------
#   Scatterplot comparing v1 and v2 mean expression (faceted by gene group)
#-------------------------------------------------------------------------------

cor_df = exp_df |>
    group_by(lot, gene_group) |>
    summarize(
        cor_label = sprintf(
            'Cor: %.2f \n', cor(v1_mean, v2_mean, method = "spearman")
        )
    )

p = ggplot(exp_plot_df) +
    geom_point(
        aes(x = v1_mean, y = v2_mean, color = gene_group),
        size = 1, alpha = 0.3
    ) +
    facet_grid(rows = vars(lot), cols = vars(gene_group)) +
    geom_text(
        data = cor_df,
        aes(label = cor_label),
        x = Inf, y = -Inf, hjust = 1, vjust = 0, size = 6
    ) +
    geom_abline(slope = 1) +
    scale_x_log10(expand = c(0.02, 0.02)) +
    scale_y_log10(expand = c(0.02, 0.02)) +
    scale_color_manual(values = gene_colors) +
    guides(color = "none") +
    theme_bw(base_size = 20) +
    labs(x = "v1 Mean Expression", y = "v2 Mean Expression")
pdf(file.path(plot_dir, "scatter_apart.pdf"), width = 9, height = 6)
print(p)
dev.off()

session_info()
