### pseudobulk data dropping the Sp11D01 and run voomLmFit with model formula: ~ diagnosis * expr_chrM_ratio + nspots+ age + RIN
library("spatialLIBD")
library("HDF5Array")
library("scater")
library("compositions")
library("tidyr")
library("readxl")
library("here")
library("sessioninfo")

spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe_original))

## drop image data for pseudobulked objects
spatialCoords(spe_original) <- NULL
imgData(spe_original) <- NULL

#make a cope of original spe.
spe <- spe_original
spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
ncol(spe_original)
ncol(spe)
 dim(spe) # 18019 65631

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

## add lookup table
bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)

#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])

message("------------------------------------------------------------")

# Define the k values to process
k_values <- c(11)
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
# Iterate over each k value and save the pseudobulk results
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k

    message("Processing BayesSpace k=", k_nice)

    # Perform pseudobulk aggregation
    summed_k <- aggregateAcrossCells(
        spe,
        DataFrame(
            BayesSpace = spe[[paste0("SpD_", k_nice)]],#BayesSpace_PCA_Harmony_k
            reg_sample_id = spe$sample_id
        )
    )

    message("Aggregation completed for k=", k_nice)
    message("Dimensions of summed data: ", paste(dim(summed_k), collapse = " x "))

    # Rename ncells to nspots
    colData(summed_k)$nspots <- colData(summed_k)$ncells
    colData(summed_k)$ncells <- NULL  # Remove the old column

    # Exploring nspots
    min_nspots <- 10
    message("Total nspots: ", sum(summed_k$nspots))
    message("Number of groups with nspots < ", min_nspots, ": ", sum(summed_k$nspots < min_nspots))
    message("Summary of nspots:")
    print(summary(summed_k$nspots))

    ## Adapted from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/registration_pseudobulk.R#L137-L154
    ## Drop pseudo-bulked samples that had low initial contribution of raw-samples.
    ## That is, pseudo-bulked samples that are not benefiting from the pseudo-bulking process to obtain higher counts.
    if (!is.null(min_nspots)) {
        message(
            Sys.time(),
            " dropping ",
            sum(summed_k$nspots < min_nspots),
            " pseudo-bulked samples that are below 'min_nspots'."
        )
        summed_k <- summed_k[, summed_k$nspots >= min_nspots]
    }

    if (is.factor(summed_k$BayesSpace)) {
        ## Drop unused var_registration levels if we had to drop some due to min_nspots:
        ## registration_variable equivalent here: BayesSpace
        summed_k$BayesSpace <- droplevels(summed_k$BayesSpace)
    }

    # Compute mitochondrial expression ratio
    is_mito <- which(seqnames(summed_k) == "chrM")
    summed_k$expr_chrM <- colSums(counts(summed_k)[is_mito, , drop = FALSE])
    summed_k$sum_umi <- colSums(counts(summed_k))
    summed_k$expr_chrM_ratio <- summed_k$expr_chrM / summed_k$sum_umi

    # Convert relevant variables
    summed_k$diagnosis <- factor(summed_k$diagnosis, levels = c("Control", "Autism"))
    summed_k$age <- as.numeric(summed_k$age)

    # Add PMI values
    summed_k$pmi <- as.numeric(summed_k$pmi) #as.numeric(spe$pmi[match(summed_k$reg_sample_id, spe$sample_id)])

    # Convert BayesSpace to factor
    summed_k$BayesSpace <- as.factor(summed_k$BayesSpace)

    # convert round to factor for batch effect test
    summed_k$round <- as.factor(summed_k$round)

    # Add group column
    summed_k$sample_processing <- ifelse(summed_k$sample_id %in% problematic_samples, "batch_2", "batch_1")
    summed_k$sample_processing <- as.factor(summed_k$sample_processing)

    # #add to colData()
    # colData(summed_k)[[paste0("SpD_", k_nice)]] <- factor(lookup$layer_combo[
    #     match(colData(summed_k)[[paste0("SpD_", k_nice)]], lookup$cluster)
    # ])
    # Save the object
    saveRDS(summed_k, file = here(data_dir, paste0("QC_final_dataset_summed_k", k_nice, ".rds")))

    message("Saved pseudobulk data for k=", k_nice)
    message("------------------------------------------------------------")

}

#############################################################
############## voomlmfit #################################
############################################################

library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")
library("tidyverse")

input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "03d_voomLmFit", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)


#### Load the data ####
sce_pb <- readRDS(here(file.path(input_dir, "QC_final_dataset_summed_k11.rds"))) #already dropped spatial coords and images
dim(sce_pb)

colData(sce_pb)$BayesSpace <- as.character(colData(sce_pb)$BayesSpace)
colData(sce_pb)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(sce_pb)$BayesSpace))
table(sce_pb$BayesSpace)
clusters <- levels(sce_pb$BayesSpace)
names(clusters) <- clusters

############################################################
## coef diagnosisAutism:expr_chrM_ratio (i_vlmf); i_ prefix
## coef diagnosisAutism (vlmf) ; no prefix
#############################################################

# Helper: save filtered DEGs at given FDR threshold
save_deg_csv <- function(df, fdr, clus) {
    df_filt <- filter(df, adj.P.Val < fdr)
    if (nrow(df_filt) > 0) {
        out_path <- here(data_dir, sprintf("QC_DEG_%s_FDR%s.csv", clus, fdr))
        write.csv(df_filt, out_path, row.names = FALSE)
    }
    return(df_filt)
}

message(Sys.time(), " - Loop voomlmFit by cluster")

lmf_summary_i <- map_dfr(clusters, function(clus) {
    dge <- sce_pb[, sce_pb$BayesSpace == clus]
    des <- model.matrix( ~ diagnosis * expr_chrM_ratio + nspots+ age + RIN, data = colData(dge))
    des <- as.data.frame(des)

    # filter low expression genes
    dge <- edgeR::calcNormFactors(dge)
    keep <- edgeR::filterByExpr.DGEList(dge, design = des)
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    dge <- edgeR::calcNormFactors(dge)

    message(Sys.time(),
        sprintf(" - voomLmFit - cluster: %s, ncol: %s, ngene: %i", clus,ncol(dge),
            nrow(dge$genes))) #default block=NULL

    ## run voomLmFit for the pseudobulked data, referring donor to duplicateCorrelation;
    ## using an adaptive span (number of genes, based on the number of genes in the dge) for smoothing the mean-variance trend
    v.swt <- voomLmFit(dge,design = des,adaptive.span = T,sample.weights = T, block = dge$sample_processing)

    v.swt.e <- eBayes(v.swt)

    ## run top table over coef diagnosisAutism and diagnosisAutism:expr_chrM_ratio (i_vlmf)
    v.swt.e.tt <- topTable(v.swt.e,
        coef = "diagnosisAutism:expr_chrM_ratio", number = Inf, adjust.method = "BH") |>
        mutate(cluster = clus, .before = 1) |>
        arrange(adj.P.Val)

    message("Done - Save data")
    #saveRDS(v.swt.e.tt, file = here(data_dir, sprintf("i_voomLmFit_%s.rds", clus)))

    # Apply thresholds
     degs_list <- list(
         "0.05" = save_deg_csv(v.swt.e.tt, 0.05, clus),
         "0.1"  = save_deg_csv(v.swt.e.tt, 0.1, clus),
         "0.2"  = save_deg_csv(v.swt.e.tt, 0.2, clus)
     )

    return(tibble(
        cluster = clus,
        n_sig_0.05 = sum(v.swt.e.tt$adj.P.Val < 0.05),
        n_sig_0.1 = sum(v.swt.e.tt$adj.P.Val < 0.1),
        n_sig_0.2 = sum(v.swt.e.tt$adj.P.Val < 0.2)
    ))

})



################################################
######### proportion plot   ###############
################################################
plot_dir <- here("plots", "06_differential_expression", "01_pseudobulk_data", "post_drop")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

summed_DE <- aggregateAcrossCells(
    spe,
    DataFrame(
        reg_sample_id = spe$sample_id
    )
)
summed_DE
dim(summed_DE)

# Rename ncells to nspots
colData(summed_DE)$nspots <- colData(summed_DE)$ncells
colData(summed_DE)$ncells <- NULL  # Remove the old column
colnames(summed_DE) <- summed_DE$sample_id

summed_DE$diagnosis <- factor(summed_DE$diagnosis, levels = c("Control", "Autism"))
colData(summed_DE)$sample_processing <- ifelse(colData(summed_DE)$sample_id %in% problematic_samples, "batch_2", "batch_1")
colData(summed_DE)$sample_processing <- as.factor(summed_DE$sample_processing)

# Define the k values to process
k_values <- c(11)

# Loop over each k value and calculate the number of cells per (sample_id + BayesSpace cluster)
for (k in k_values) {
    k_nice <- sprintf("%02d", k)  # Format k value

    # Get BayesSpace cluster assignments for the current k
    cluster_ids <- spe[[paste0("BayesSpace_PCA_Harmony_k", k_nice)]]

    # Create a data frame with sample_id and cluster_ids
    df <- data.frame(sample_id = spe$sample_id, cluster_ids = cluster_ids)

    # Create a table between sample_id and cluster_ids
    k_table <- table(df$sample_id, df$cluster_ids)

    # Add a 'Total' column to the table by summing across rows (sum of cells for each sample_id)
    k_table <- cbind(k_table, Total = rowSums(k_table))

    # Add a ncells from summed_DE
    k_table <- cbind(k_table, nspots = summed_DE$nspots)
    k_table_subset <- k_table[colnames(summed_DE), grepl("^Sp", colnames(k_table))]

    ## Compute ILR
    k_table_ilr <- ilr(k_table_subset)
    ## Note that this is basically the same as
    ## ilr(k_table_subset / rowSums(k_table_subset))
    ##rowSums(k_table_subset / rowSums(k_table_subset))  equal to 1
    colnames(k_table_ilr) <- paste0("ILR_SpD", k_nice, "_", seq_len(ncol(k_table_ilr)))

    colData(summed_DE) <- cbind(colData(summed_DE), k_table_subset, as.data.frame(k_table_ilr))

    # Print the table of cell counts per sample_id and cluster
    message("Cell counts per sample_id and cluster for k=", k_nice)
    print(k_table)
    message("-------------------------------------------------------------")
}

library(Polychrome)

# Full set of domains (including the dropped one)
all_domains <- paste0("Sp11D", sprintf("%02d", 1:11))

# Fixed palette
pal_all <- palette36.colors(length(all_domains))
names(pal_all) <- all_domains

# order, exlude Sp11D01
domain_order <- c(
  "Sp11D04",
  "Sp11D08",
  "Sp11D09",
  "Sp11D11",
  "Sp11D02",
  "Sp11D07",
  "Sp11D06",
  "Sp11D10",
  "Sp11D03",
  "Sp11D05"
)

library(dplyr)
library(tidyr)

cd <- as.data.frame(colData(summed_DE))
df_long <- cd |>
    select(sample_id, diagnosis, nspots, all_of(domain_order)) |>
    pivot_longer(
        cols = all_of(domain_order),
        names_to = "Layer",
        values_to = "count"
    ) |>
    mutate(Fraction = count / nspots,
        Layer = factor(Layer, levels = domain_order))

sample_order <- df_long |>
    distinct(sample_id, diagnosis) |>
    mutate(diagnosis = factor(diagnosis, levels = c("Control", "Autism"))) |>
    arrange(diagnosis, sample_id) |>
    pull(sample_id)

df_long <- df_long |>
    mutate(sample_id = factor(sample_id, levels = sample_order))

n_control =8
library(ggtext)

label_colors <-
    setNames((
        df_long |>
            distinct(sample_id, diagnosis) |>
            mutate(label = ifelse(
                diagnosis == "Control",
                paste0("<span style='color:#0000FF'>", sample_id, "</span>"),
                paste0("<span style='color:#d62728'>", sample_id, "</span>")
            )) #apply this style to this piece of text only
    )$label,
        (df_long |>
                distinct(sample_id, diagnosis))$sample_id)
## preserves the order of diagnosis factor

# setdiff(levels(df_long$Layer), names(pal_all))
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
    geom_bar(stat = "identity", position = "stack") +
    #facet_wrap(~ k_value, scales = "free_x") +
    # # subtle divider - doesnt look good
    # geom_vline(
    #   xintercept = n_control + 0.5,
    #   linetype = "dashed",
    #   linewidth = 0.4,
    #   color = "grey40"
    # ) +
    theme_bw() +
    labs(title = "BayesSpace Composition Across Samples", x = "Sample ID", y = "Fraction", fill = "BayesSpace Domain") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
    scale_fill_manual(values = pal_all) +
    scale_x_discrete(labels = label_colors) +
    theme(
        axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1),
        legend.position = "right"
    )
ggsave(p, filename = here(plot_dir,"QC_stacked_barplot.png"))


##version2
sample_order_spd05 <- df_long |>
  filter(Layer == "Sp11D05") |>
  arrange(Fraction) |>
  pull(sample_id)

df_long <- df_long |>
  mutate(sample_id = factor(sample_id, levels = sample_order_spd05))
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_bw() +
  labs(
    title = "BayesSpace Composition Across Samples (ordered by Sp11D05)",
    x = "Sample ID",
    y = "Fraction",
    fill = "BayesSpace Domain"
  ) +
  scale_fill_manual(values = pal_all) +
  scale_x_discrete(labels = label_colors) +
  theme(
    axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1),
    legend.position = "right"
  )

ggsave(p, filename = here(plot_dir,"order_spd05_QC_stacked_barplot.png"))

##
sample_order_spd05 <- df_long |>
  filter(Layer == "Sp11D05") |>
  mutate(diagnosis = factor(diagnosis, levels = c("Control", "Autism"))) |>
  arrange(diagnosis, Fraction) |>
  pull(sample_id)

df_long <- df_long |>
  mutate(sample_id = factor(sample_id, levels = sample_order_spd05))
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_bw() +
  labs(
    title = "BayesSpace Composition Across Samples (ordered by Sp11D05)",
    x = "Sample ID",
    y = "Fraction",
    fill = "BayesSpace Domain"
  ) +
  scale_fill_manual(values = pal_all) +
  scale_x_discrete(labels = label_colors) +
  theme(
    axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1),
    legend.position = "right"
  )

ggsave(p, filename = here(plot_dir,"order_spd05_QC_stacked_barplot_by_Dx.png"))


##############################
####SpD08
#############################

##version3
sample_order_spd08 <- df_long |>
  filter(Layer == "Sp11D08") |>
  arrange(Fraction) |>
  pull(sample_id)

df_long <- df_long |>
  mutate(sample_id = factor(sample_id, levels = sample_order_spd08))
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_bw() +
  labs(
    title = "BayesSpace Composition Across Samples (ordered by Sp11D08)",
    x = "Sample ID",
    y = "Fraction",
    fill = "BayesSpace Domain"
  ) +
  scale_fill_manual(values = pal_all) +
  scale_x_discrete(labels = label_colors) +
  theme(
    axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1),
    legend.position = "right"
  )

ggsave(p, filename = here(plot_dir,"order_spd08_QC_stacked_barplot.png"))

###########
sample_order_spd08 <- df_long |>
  filter(Layer == "Sp11D08") |>
  mutate(diagnosis = factor(diagnosis, levels = c("Control", "Autism"))) |>
  arrange(diagnosis, Fraction) |>
  pull(sample_id)

df_long <- df_long |>
  mutate(sample_id = factor(sample_id, levels = sample_order_spd08))
p <- ggplot(df_long, aes(x = sample_id, y = Fraction, fill = Layer)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_bw() +
  labs(
    title = "BayesSpace Composition Across Samples (ordered by Sp11D08)",
    x = "Sample ID",
    y = "Fraction",
    fill = "BayesSpace Domain"
  ) +
  scale_fill_manual(values = pal_all) +
  scale_x_discrete(labels = label_colors) +
  theme(
    axis.text.x = ggtext::element_markdown(angle = 90, hjust = 1),
    legend.position = "right"
  )

ggsave(p, filename = here(plot_dir,"order_spd08_QC_stacked_barplot_by_Dx.png"))


