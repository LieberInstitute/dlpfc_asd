library("spatialLIBD")
library("SingleCellExperiment")
library("scater")
library("edgeR")
library("batchelor")
library("here")
library("purrr")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k=11
k_nice <- sprintf("%02d", k)
message("k:", k_nice)

## load spe data
spe_pseudo <-
    readRDS(
        file.path(
            data_dir,
            paste0("final_dataset_summed_k", k_nice, ".rds")
        )
    )

#spe_pseudo <- logNormCounts(spe_pseudo, size.factors = NULL)
assays(spe_pseudo)

logcounts_pseudobulk <- cpm(calcNormFactors(spe_pseudo), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pseudo)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pseudo)$counts)
assays(spe_pseudo)$logcounts <- logcounts_pseudobulk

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
#add to colData()
colData(spe_pseudo)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe_pseudo)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])

# Subset pseudobulk object to one domain
spe_pseudo_sub <- spe_pseudo[, spe_pseudo$SpD_11 == "L5/4~Sp11D07"]

options(width = 400)

pca_sub <- prcomp(t(assays(spe_pseudo_sub)$logcounts))
metadata(spe_pseudo_sub)$PCA_var_explained <- jaffelab::getPcaVars(pca_sub)[seq_len(10)]
# Save top 20 PC coordinates
pca_coords <- pca_sub$x[, seq_len(10)]
colnames(pca_coords) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_coords))))
reducedDims(spe_pseudo_sub) <- list(PCA = pca_coords)

##Make PCA plot
vars <- c(
    "sample_id",
    "sample_processing",
    "RIN",
    "slide",
    "diagnosis",
    "SpD_11",#"BayesSpace",
    "round",
    "nspots",
    "expr_chrM_ratio",
    "age",
    "pmi",
    "sum_umi"
)

library("Polychrome")
colors_bayesSpace <- Polychrome::palette36.colors(28)
names(colors_bayesSpace) <- levels(spe_pseudo$BayesSpace_PCA_Harmony_k11)
# Extract mapping from SpD_21 -> cluster
layer_to_cluster <- lookup$cluster
names(layer_to_cluster) <- lookup$layer_combo  # SpD_11 label -> cluster ID

# Assign colors for SpD_11 using the cluster mapping
colors_spd <- colors_bayesSpace[layer_to_cluster[levels(spe_pseudo$SpD_11)]]

# Name it by SpD_21 levels
names(colors_spd) <- levels(spe_pseudo$SpD_11)

## Plot PCs with different colors
## Each point here is a sample
pdf(file = file.path(plot_dir, paste0("PCA_plot_Sp11D07_PC10.pdf")), width = 10, height = 10)
for (var in vars) {
    p <- plotPCA(
        spe_pseudo_sub,#batch_2,
        #dimred = "multiBatchPCA",
        colour_by = var,
        ncomponents = 10, #2
        point_size = 1, #5,
        label_format = c("%s %02i", " (%i%%)"),
        percentVar = metadata(spe_pseudo_sub)$PCA_var_explained
    )
    if (var == "SpD_11") {
        p <- p + scale_color_manual("SpD_11", values = colors_spd)
    }
    # if (var == "Visium_Reagent") {
    #     p <- p + scale_color_manual("Visium Reagent", values = colors_visium_reagent, aesthetics = "colour")
    # }
    print(p)
}
dev.off()


##Extract PC scores and metadata
pca_df <- data.frame(colData(spe_pseudo_sub), reducedDims(spe_pseudo_sub)$PCA)

library(ggplot2)
library(ggpubr)  # for easy correlation display (stat_cor)

#Boxplot of PC1 (Y) by sample_processing (X)
p <- ggplot(pca_df,
    aes(x = sample_processing, y = PC01, fill = sample_processing)) +
    geom_boxplot(outlier.shape = 21, alpha = 0.7) +
    theme_minimal() +
    labs(title = "L5/4~Sp11D07 PC1 vs sample_processing", x = "Sample processing", y = "PC1") +
    theme(axis.text.x = element_text(angle = 0, hjust = 1))+
    stat_compare_means(method = "t.test",
                     label = "p.format", # p.signif shows *, **, *** depending on p-value
                     label.y = max(pca_df$PC01) * 1.05)+  # position above the boxplot
    theme_bw()
ggsave(p, filename = here(plot_dir, "boxplot_PC1_sample_processing.png"))

#Boxplot of PC1 (Y) by round (X)
p2 <- ggplot(pca_df, aes(x = round, y = PC01, fill = round)) +
    geom_boxplot(outlier.shape = 21, alpha = 0.7) +
    labs(title = "L5/4~Sp11D07 PC1 vs round", x = "Round", y = "PC1") +
    theme_bw()+
    stat_compare_means(method = "anova", #4 rounsds
                     label = "p.format", # p.signif shows *, **, *** depending on p-value
                     label.y = max(pca_df$PC01) * 1.05)  # position above the boxplot
ggsave(p2, filename = here(plot_dir, "boxplot_PC1_round.png"))

#Scatterplot of PC1 (Y) vs expr_chrM_ratio (X)
p3 <- ggplot(pca_df, aes(x = expr_chrM_ratio, y = PC01)) +
    geom_point(size = 2, alpha = 0.7) +
    geom_smooth(method = "lm", color = "red", se = TRUE) +
    stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top",
        size = 4, color = "blue") +   # displays r and p-value
    theme_bw() +
    labs(title = "L5/4~Sp11D07 PC1 vs expr_chrM_ratio", x = "expr_chrM_ratio", y = "PC1")
ggsave(p3, filename = here(plot_dir, "scatterplot_PC1_expr_chrM_ratio.png"))

#Boxplot of PC3 (Y) by diagnosis (X)
p4 <- ggplot(pca_df, aes(x = diagnosis, y = PC03, fill = diagnosis)) +
  geom_boxplot(outlier.shape = 21, alpha = 0.7) +
  theme_bw() +
  stat_compare_means(method = "t.test",
                     label = "p.format", # p.signif shows *, **, *** depending on p-value
                     label.y = max(pca_df$PC03) * 1.05)+  # position above the boxplot
  labs(title = "L5/4~Sp11D07 PC3 vs diagnosis",
       x = "Diagnosis",
       y = "PC3")
ggsave(p4, filename = here(plot_dir, "boxplot_PC3_diagnosis.png"))

#Scatterplots of each PC vs continuous covariates (RIN, nspots, age, sum_umi)
continuous_vars <- c("RIN", "nspots", "age", "sum_umi")
pcs <- paste0("PC0", 1:5)

pdf(file.path(plot_dir, "PCA_covariate_scatterplots.pdf"), width = 8, height = 6)
for (pc in pcs) {
    for (var in continuous_vars) {
        print(
            ggplot(pca_df, aes(x = !!sym(var), y = !!sym(pc))) +
                geom_point(size = 2, alpha = 0.7) +
                geom_smooth(method = "lm", color = "red", se = TRUE) +
                stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top",
                    size = 4, color = "blue") +   # displays r and p-value
                theme_bw() +
                labs(title = paste(pc, "vs", var, "L5/4~Sp11D07"), x = var, y = pc)
        )
    }
}
dev.off()


