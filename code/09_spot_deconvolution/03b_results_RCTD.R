## Script for cell tye proportions
# RCTD returns a SpatialExperiment object containing:
# Three assays (one in full mode):
# weights: Cell type proportions restricted according to the specified mode
# weights_unconfident: Cell type proportions restricted according to the specified mode, including unconfident predictions (not available in full mode)
# weights_full: Unrestricted cell type proportions (not available in full mode, use weights instead)
# NOTE: Weights are transposed compared to the output of the original dmcable/spacexr package on GitHub.

#### set up ####
library("ggplot2")
library("SpatialExperiment")
library("spacexr")
library("HDF5Array")
library("here")
library("sessioninfo")
library("spatialLIBD")
library("tidyverse")
library("scatterpie")
library("patchwork")

cell_type_col <- "cellType_broad_hc"
# cell_type_col <- "cellType_layer"

plot_dir <- here("plots", "09_spot_deconvolution", "03b_results_RCTD", cell_type_col)
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### load results ####
rctd_fn <- list.files(here("processed-data", "09_spot_deconvolution", "02_run_RCTD", cell_type_col), full.names = TRUE)
names(rctd_fn) <- gsub(sprintf("RCTD_%s-|.rds", cell_type_col), "", basename(rctd_fn))

rctd_data <- map(rctd_fn, function(fn){

    rctd_data <- readRDS(fn)

    return(list(coldata = colData(rctd_data), assays = assays(rctd_data)))

})

# rctd_data[[1]]$assays$weights[1:5,1:5]

##transpose to datatype
rctd_data <- list_transpose(rctd_data)
names(rctd_data)

## merge coldata
rcdt_colData <- do.call("rbind", rctd_data$coldata)

rcdt_colData$sample_id <- NULL

dim(rcdt_colData)
head(rcdt_colData)

## merge assays
rctd_assays <- rctd_data$assays
# unique((rctd_data$assays))
# [[1]]
# List of length 3
# names(3): weights weights_unconfident weights_full

rctd_assays <- list("weights" = map(rctd_data$assays, ~.x$"weights"),
                    "weights_unconfident" = map(rctd_data$assays, ~.x$"weights_unconfident"),
                    "weights_full" = map(rctd_data$assays, ~.x$"weights_full"))

rctd_assays <- map(rctd_assays, ~do.call(cbind, .x))
map(rctd_assays, dim)

#### Load HD5F spe  ####
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))
message("spots failed RCDT: ", ncol(spe) - nrow(rcdt_colData)) #1
#0 for layer level
spe <- spe[,rownames(rcdt_colData)]
message("Dimension spe after drppoing failed RCTD spots:")
dim(spe)

#### replace our assays with RCDT results ####
message("replace spe assays with RCDT results")
spe_rctd <- SpatialExperiment(sample_id = spe$sample_id,
                  colData = cbind(colData(spe), rcdt_colData),
                  assays = rctd_assays,
                  spatialCoords = spatialCoords(spe),
                  imgData = imgData(spe)
                  )


# Extract weights (broad or layer)
weights <- assays(spe_rctd)$weights
head(weights)
weights_df <- as.data.frame(as.matrix(weights)) |>
    rownames_to_column(var = "cell_type") |>
    pivot_longer(cols = -cell_type,
        names_to = "spot_id",
        values_to = "proportion")

head(weights_df)

#mere with spot/sample data
coldata_df <- as.data.frame(colData(spe_rctd)) |>
    rownames_to_column("spot_id")

weights_df <- weights_df |>
    left_join(coldata_df, by = "spot_id")

# summary(weights_df$proportion)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.00000 0.00000 0.07083 0.00000 1.00000 
# 
# max(weights_df$proportion, na.rm = TRUE)
# [1] 1

# p <- file.path(plot_dir,"celltype_proportions_plots.pdf")
# pdf(p, width = 12, height = 8)
# 
# weights_df |>
#     ggplot(aes(x = spot_id, y = proportion)) +
#     geom_col() +
#     facet_wrap( ~ cell_type, scales = "free_y") +
#     theme_bw() +
#     theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
#     ylab("Proportion") +
#     xlab("Spots")
# dev.off()


# make tidy weights_df 
# cell_type, spot_id, proportion, sample_id already merged in
sample_props <- weights_df |>
    group_by(sample_id, cell_type) |>
    summarize(mean_prop = mean(proportion, na.rm = TRUE), .groups = "drop")

# Barplot (mean proportion per sample, per cell type)
p_bar <- sample_props |>
    ggplot(aes(x = cell_type, y = mean_prop, fill = sample_id)) +
    geom_col(position = "dodge") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    ylab("Mean cell type proportion per spot") +
    xlab("Cell type")

# Boxplot (distribution of spot-level proportions, grouped by sample) 
p_box <- weights_df |>
    ggplot(aes(x = cell_type, y = proportion, fill = sample_id)) +
    geom_boxplot(outlier.size = 0.3, alpha = 0.7) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    ylab("Spot-level proportion") +
    xlab("Cell type")

# Save plots 
ggsave(filename = here(plot_dir, "barplot_celltype_proportions_by_sample.png"),
       plot = p_bar, width = 7, height = 6, dpi = 300)

ggsave(filename = here(plot_dir, "boxplot_celltype_proportions_by_sample.png"),
       plot = p_box, width = 15, height = 6, dpi = 300)

class(weights_df$BayesSpace_PCA_Harmony_k12)
#[1] "factor"

# Split data by cell type
p <- lapply(split(weights_df, weights_df$cell_type), function(df) {
    ggplot(df,
        aes(x = BayesSpace_PCA_Harmony_k12, y = proportion, fill = BayesSpace_PCA_Harmony_k12)) +
        geom_boxplot(outlier.size = 0.3, alpha = 0.7) +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none") +
        ylab("RCTD cell type proportion") +
        xlab("BayesSpace domain") +
        ggtitle(unique(df$cell_type))   # <-- add title from cell type
})
p_pw <- patchwork::wrap_plots(p, ncol = 3)  # 3 plots per row

ggsave(filename = here(plot_dir, "boxplot_celltype_proportions_by_domain.png"),
       plot = p_pw, width = 10, height = 10, dpi = 300)


# Split data by cell type and make violin plots
p_violin <- lapply(split(weights_df, weights_df$cell_type), function(df) {
    ggplot(df, aes(x = BayesSpace_PCA_Harmony_k12, y = proportion, fill = BayesSpace_PCA_Harmony_k12)) +
        geom_violin(trim = FALSE, alpha = 0.6) +          # violin plot
        geom_boxplot(width = 0.15, outlier.size = 0.3,    # overlay boxplot for median/IQR
                 position = position_dodge(width = 0.9),
                 alpha = 0.8, color = "black") +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none") +
        ylab("RCTD cell type proportion") +
        xlab("BayesSpace domain") +
        ggtitle(unique(df$cell_type))   # add cell type name
})

# Arrange with patchwork (3 per row)
p_violin_pw <- wrap_plots(p_violin, ncol = 2)
ggsave(filename = here(plot_dir, "violin_celltype_proportions_by_domain.png"),
       plot = p_violin_pw, width = 15, height = 15, dpi = 300)


class(weights_df$diagnosis)
#[1] "character"

# make diagnosis a factor
weights_df$diagnosis <- factor(weights_df$diagnosis, levels = c("Control", "Autism"))

# Custom color scale
diag_colors <- c("Control" = "#619CFF", "Autism" = "#F8766D")
# library("ggpubr")
# # Compute pairwise stats per cell type for Bonferroni adjustment
# stat_list <- compare_means(
#     proportion ~ diagnosis,
#     group.by = "cell_type",
#     data = weights_df,
#     p.adjust.method = "bonferroni",
#     method = "t.test"
# ) ## does not give t-statistics

# Add region info
weights_df <- weights_df |>
    mutate(region = ifelse(BayesSpace_PCA_Harmony_k12 %in% c("Sp12D09","Sp12D12"), "WM", "GM"))

# Function to create plots per region
plot_by_region <- function(region_name) {
    
    df_region <- weights_df |> filter(region == region_name)
  
    # Compute t-test per cell type
    ttest_res <- df_region |>
        group_by(cell_type) |>
        summarize(t_test = list(t.test(proportion ~ diagnosis)), .groups = "drop") |>
        mutate(
            t_stat = map_dbl(t_test, ~ .$statistic),
            p_value = map_dbl(t_test, ~ .$p.value),
            p_adj = p.adjust(p_value, method = "bonferroni"),
            label = paste0("t=", round(t_stat, 2), "\n", "p=", signif(p_adj, 3))
        )
  
    # Make violin+boxplots per cell type
    plots <- lapply(split(df_region, df_region$cell_type), function(df) {
        lbl <- ttest_res |> filter(cell_type == unique(df$cell_type))
        ggplot(df, aes(x = diagnosis, y = proportion, fill = diagnosis)) +
            geom_violin(trim = FALSE, alpha = 0.6) +
            geom_boxplot(width = 0.2, outlier.size = 0.3, alpha = 0.8, color = "black") +
            scale_fill_manual(values = diag_colors) +
            theme_bw() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1),
                legend.position = "none") +
            ylab("Proportion") +
            xlab("")+
            ggtitle(unique(df$cell_type)) +
            annotate("text", x = 1.5, y = max(df$proportion, na.rm = TRUE) + 0.05,label = lbl$label)
    })
  
    wrap_plots(plots, ncol = 3) +
        plot_annotation(title = paste0("Cell type proportions by diagnosis (", region_name, ")"))
}

# Separate plots
p_WM <- plot_by_region("WM")
p_GM <- plot_by_region("GM")

# Save
ggsave(here(plot_dir,"celltype_proportions_WM.png"), p_WM, width=15, height=25, dpi=300)
ggsave(here(plot_dir,"celltype_proportions_GM.png"), p_GM, width=15, height=25, dpi=300)

# Filter only Sp12D08
df_sp08 <- weights_df |> filter(BayesSpace_PCA_Harmony_k12 == "Sp12D08")

# Compute t-test per cell type
ttest_res <- df_sp08 |>
    group_by(cell_type) |>
    summarize(t_test = list(t.test(proportion ~ diagnosis)), .groups = "drop") |>
    mutate(
        t_stat = map_dbl(t_test, ~ .$statistic),
        p_value = map_dbl(t_test, ~ .$p.value),
        p_adj = p.adjust(p_value, method = "bonferroni"),
        label = paste0("t=", round(t_stat, 2), "\n", "p=", signif(p_adj, 3))
    )

# stat_test <- compare_means(
#     proportion ~ diagnosis,
#     data = df_sp08,
#     group.by = "cell_type",
#     method = "t.test",
#     p.adjust.method = "bonferroni"
# ) same p-adjsted values from ttest_res

# Make violin + boxplots per cell type
plots <- lapply(split(df_sp08, df_sp08$cell_type), function(df) {
    lbl <- ttest_res |> filter(cell_type == unique(df$cell_type))
    ggplot(df, aes(x = diagnosis, y = proportion, fill = diagnosis)) +
        geom_violin(trim = FALSE, alpha = 0.6) +
        geom_boxplot(width = 0.2, outlier.size = 0.3, alpha = 0.8, color = "black") +
        scale_fill_manual(values = diag_colors) +
        theme_bw() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none") +
        ylab("Proportion") +
        xlab("") +
        ggtitle(unique(df$cell_type))+
        annotate("text", x = 1.5, y = max(df$proportion, na.rm = TRUE) + 0.05, label = lbl$label)
})

# Combine plots
plots_sp08 <- wrap_plots(plots, ncol = 3) +
  plot_annotation(title = "Cell type proportions by diagnosis (Sp12D08)")

# Save
ggsave(here(plot_dir, "celltype_proportions_Sp12D08.png"), 
       plot = plots_sp08, width = 15, height = 25, dpi = 300)


########################################################################
library("crumblr")
library("variancePartition")
library("dreamlet")
# ==============================
# Load nuclei counts
# ==============================
nuc_count_fn <- list.files(here("processed-data","08_nuclear_counts"), pattern = ".csv.gz", full.names = TRUE)
nuc_count <- map_dfr(nuc_count_fn, ~read.csv(gzfile(.x), row.names = 1))

# Match nuclei counts to RCTD spots
spe_rctd$key2 <- sub("_Br[0-9]+$", paste0("_", spe_rctd$spaceranger_id), spe_rctd$key)
stopifnot(all(spe_rctd$key2 %in% rownames(nuc_count)))

# Add nuclei counts to spe_rctd
spe_rctd$num_nuclei_within <- nuc_count[spe_rctd$key2, "num_nuclei_within"]
spe_rctd$num_nuclei_intersect <- nuc_count[spe_rctd$key2, "num_nuclei_intersect"]

# ==============================
# Generate integer cell counts per spot
# ==============================
cell_types <- rownames(assays(spe_rctd)$weights)
spots <- colnames(spe_rctd)

counts_mat <- sapply(cell_types, function(ct) {
    round(assays(spe_rctd)$weights[ct, ] * spe_rctd$num_nuclei_intersect)
}) ## crumblr cannot handle sparse matrix; round-to make sure integer counts for crumblr

dim(counts_mat) 
rownames(counts_mat) <- spots
counts_mat <- as.data.frame(counts_mat)

# add Visium_Reagent to spe_rctd
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe_rctd$Visium_Reagent <- ifelse(spe_rctd$sample_id %in% problematic_samples, "lot_2", "lot_1")
spe_rctd$Visium_Reagent <- as.factor(spe_rctd$Visium_Reagent)
spe_rctd$diagnosis <- factor(spe_rctd$diagnosis, levels = c("Control", "Autism"))

# ==============================
# Run CRUMBLR
# ==============================
# Create crumblr object
cobj <- crumblr(counts_mat)
dim(cobj) # 7 67820

# Model formula ## not using nspots
form <- ~ diagnosis * expr_chrM_ratio + Visium_Reagent

# Fit linear mixed model using dream()
fit <- dream(cobj, formula = form, data = colData(spe_rctd)) 
##age error:Design matrix is singular, covariates are very correlated

class(fit)
dim(fit$coefficients)   # genes × covariates
head(fit$coefficients)  # preview top rows
summary(fit) 
## Differential testing
fit <- eBayes(fit)
# Extract results for each cell type
topTable(fit, coef = "diagnosisAutism", number = Inf)
topTable(fit, coef = "diagnosisAutism:expr_chrM_ratio", number = Inf)

# # Extract results
results <- fit$coefficients |>
    as.data.frame() |>
    rownames_to_column("cell_type")

# ==============================
# Summarize variance contribution ##error
# ==============================
# form_vp <- ~ expr_chrM_ratio + (expr_chrM_ratio | diagnosis) + (1 | Visium_Reagent)
# form_vp <- ~ (1 | diagnosis) + (1 | Visium_Reagent) + expr_chrM_ratio
# varPart <- variancePartition::fitExtractVarPartModel(
#     exprObj = cobj, #t(counts_mat),
#     formula = form_vp,#as.formula(form_vp),
#     data = colData(spe_rctd)
# )
# Plot variance fractions
# fig.vp <- plotPercentBars(vp)

# ==============================
# save outputs
# ==============================
saveRDS(fit, file = here("processed-data", "crumblr_fit.rds"))
saveRDS(results, file = here("processed-data", "crumblr_results_celltype.rds"))
# saveRDS(var_summary, file = here("processed-data", "crumblr_varPart.rds")) ##incorrect

# ==============================
# crumblr: visualize cell type proportions
# ==============================
prop_mat <- counts_mat / rowSums(counts_mat)
cluster_id <- apply(prop_mat, 1, function(x) {
    if (all(is.na(x)) || sum(x, na.rm = TRUE) == 0) {
        return("None")   # explicit label for zero/empty spots
        }
    dominant <- names(x)[x > 0]
    if (length(dominant) == 0) {
        return("None")
        }
    paste(dominant, collapse = ",")
})

spe_rctd$cluster_id <- cluster_id

table(unlist(strsplit(spe_rctd$cluster_id, ",")))
total_counts <- rowSums(counts_mat)
sum(total_counts == 0)
sum(table(spe_rctd$cluster_id)) == ncol(spe_rctd)

# pseudobulk object for gene expression
assay(spe_rctd, "counts_mat") <- t(counts_mat) 
# Aggregate counts by sample_id and cluster_id (cell types)
pb <- aggregateToPseudoBulk(
    x = spe_rctd,
    assay = "counts_mat",          # or "counts" if you have raw counts
    sample_id = "sample_id",    # column in colData
    cluster_id = "cluster_id",  # just added to colData
    fun = "sum"                 # sum = typical pseudobulk aggregation
)
pb ## None -> 0 counts included
counts_pb <- assay(pb)
keep <- colSums(counts_pb) > 0
counts_pb <- counts_pb[, keep]
pb <- pb[, keep]

# # Get index of max weight per spot
# max_idx <- max.col(counts_mat, ties.method = "first")  # returns column index per row (spot)
# # Map to cell type names
# cell_type_per_spot <- cell_types[max_idx]
# 
# # Assign to colData
# spe_rctd$cluster_id <- cell_type_per_spot. ###only 5 out 7
# 
# # build hierarchical tree from pseudobulk
#hcl <- buildClusterTreeFromPB(pb)   # returns hclust object # error

# counts_pb: cell types x samples
dist_celltype <- dist(counts_pb)  # Euclidean distance between cell types
hcl_celltype <- hclust(dist_celltype, method = "complete") # or "average", "ward.D2"
# check labels
hcl_celltype$labels #7 cell tyes
# 
# # Perform multivariate test across the hierarchy
# res <- treeTest(fit, cobj, hcl_celltype, coef = "diagnosisAutism")
res <- treeTest(fit, cobj, hcl_celltype, coef = "diagnosisAutism:expr_chrM_ratio")

### plots
p_tree_test <- plotTreeTest(res)
# Tree plot with customized legend
p_tree <- plotTreeTestBeta(res) +
    theme(
        axis.text.y = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        legend.position = "bottom",
        legend.box = "vertical"
    )

# Forest plot for the same results
# p_forest <- plotForest(res, hide = FALSE) +
#     theme(legend.position = "bottom", legend.box = "vertical") ##error: treetype missing

# 1) Build a forest-data.frame from your res object
# `res@phylo$tip.label` are tip labels (cell types)
phy <- res@phylo
tip_labels <- phy$tip.label
n_tips <- length(tip_labels)

# res@data is a tibble-like; coerce to data.frame for safe indexing
res_df <- as.data.frame(res@data)

# Keep only leaf (tip) nodes and map node -> tip label
# tip nodes numbered 1..n_tips (standard phylo convention)
forest_df <- res_df |>
    mutate(node = as.integer(node)) |>
    filter(node >= 1 & node <= n_tips) |>
    mutate(label = tip_labels[node]) |> 
    # compute 95% CI (optional; change multiplier for different intervals)
    mutate(ci_low = beta - 1.96 * se,
        ci_high = beta + 1.96 * se,
        sig = ifelse(FDR < 0.05, "FDR<0.05", "ns"))

# 2) Order factor exactly as tree tip order so forest aligns with tree
forest_df$label <- factor(forest_df$label, levels = tip_labels)

# 3) Make the forest ggplot (horizontal)
p_forest <- ggplot(forest_df, aes(x = label, y = beta, color = sig)) +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), fatten = 1.2) +
    geom_hline(yintercept = 0,linetype = "dashed", color = "grey50") +
    coord_flip() +
    scale_color_manual(values = c("FDR<0.05" = "red", "ns" = "black")) +
    theme_bw() +
    theme(
        axis.title.y = element_blank(),
        axis.text.y = element_text(size = 12),
        axis.text.x = element_text(size = 12),
        legend.position = "bottom",
        axis.text = element_text(size = 10)
    ) +
    ylab("Estimated coefficient (beta)")


# Combine plots side by side or stacked
p_combined <- p_tree | p_forest  # side by side
# p_tree | p_forest   # stacked vertically

# Save plots
# ggsave(filename = here(plot_dir, "tree_test.pdf"),
#        plot = p_tree, width = 15, height = 25, dpi = 300)

ggsave(filename = here(plot_dir, "i_tree_forest.pdf"),
       plot = p_combined, width = 15, height = 10, dpi = 300)


