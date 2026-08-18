library("variancePartition")
library("scater")
library("edgeR")
library("pheatmap")
library("dplyr")
library("ggplot2")
library("ggpubr")
library("ggrepel")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### load data ####
pb_data <- readRDS(here(data_dir,"offset_summed_k09.rds"))
colData(pb_data)
pb_data$expr_chrM_ratio <- scale(pb_data$expr_chrM_ratio)
pb_data$nspots <- scale(pb_data$nspots)
pb_data$sum_umi <- scale(pb_data$sum_umi)
pb_data$age <- scale(pb_data$age)
pb_data$RIN <- scale(pb_data$RIN)
## Plot heatmap of correlations
## Define all variables to examine; remove those with single values
formula <- ~ diagnosis + sample_processing + round + slide + nspots + expr_chrM_ratio + age + RIN + sum_umi + diagnosis * expr_chrM_ratio

## Measure correlations
CCA <- canCorPairs(formula, colData(pb_data))

CCA
#                              diagnosis Visium_Reagent      round        slide
# diagnosis                 1.000000e+00    0.000000000 0.13944334 2.828602e-16
# Visium_Reagent            0.000000e+00    1.000000000 0.63828474 1.000000e+00
# round                     1.394433e-01    0.638284739 1.00000000 9.603240e-01
# slide                     2.828602e-16    1.000000000 0.96032402 1.000000e+00
# nspots                    5.561154e-04    0.058700299 0.03958108 9.669110e-02
# expr_chrM_ratio           2.925688e-01    0.426829605 0.33516822 5.616501e-01
# age                       2.940297e-01    0.033543429 0.40615434 5.973799e-01
# pmi                       8.200960e-02    0.002761929 0.50698899 8.429917e-01
# sum_umi                   7.264130e-02    0.243615891 0.27534772 3.528204e-01
# diagnosis:expr_chrM_ratio 2.350258e-01    0.334707172 0.31234701 4.352217e-01
#                                 nspots expr_chrM_ratio        age         pmi
# diagnosis                 0.0005561154       0.2925688 0.29402975 0.082009595
# Visium_Reagent            0.0587002989       0.4268296 0.03354343 0.002761929
# round                     0.0395810760       0.3351682 0.40615434 0.506988992
# slide                     0.0966911005       0.5616501 0.59737987 0.842991727
# nspots                    1.0000000000       0.3870501 0.00932224 0.013138252
# expr_chrM_ratio           0.3870500859       1.0000000 0.26550982 0.340095886
# age                       0.0093222400       0.2655098 1.00000000 0.715976623
# pmi                       0.0131382522       0.3400959 0.71597662 1.000000000
# sum_umi                   0.6651582599       0.2404449 0.08972380 0.003959146
# diagnosis:expr_chrM_ratio 0.3180810165       0.6567990 0.13792014 0.028210622
#                               sum_umi diagnosis:expr_chrM_ratio
# diagnosis                 0.072641300                0.23502583
# Visium_Reagent            0.243615891                0.33470717
# round                     0.275347721                0.31234701
# slide                     0.352820448                0.43522173
# nspots                    0.665158260                0.31808102
# expr_chrM_ratio           0.240444856                0.65679901
# age                       0.089723795                0.13792014
# pmi                       0.003959146                0.02821062
# sum_umi                   1.000000000                0.14476737
# diagnosis:expr_chrM_ratio 0.144767367                1.00000000

## Heatmap
png(filename = here(plot_dir, "CCA_k09.png"), width = 12, height = 8, units = "in", res = 300)
pheatmap(
    CCA,
    color = hcl.colors(50, "YlOrRd", rev = TRUE),
    fontsize = 8,
    border_color = "black",
    cellwidth = 15,  # use numbers not unit()
    cellheight = 15 , # same
    angle_col = 90   # rotate x-axis labels vertically
)
dev.off()




## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()



# ##########################################################
#look for correlation between important experimental design variables
# Convert factor to numeric 0/1
# pb_data$diagnosis_num <- ifelse(pb_data$diagnosis == "Control", 0, 1)
# 
# # Now create interaction
# pb_data$diag_expr_interact <- pb_data$diagnosis_num * pb_data$expr_chrM_ratio
#  #interaction(pb_data$diagnosis, pb_data$expr_chrM_ratio)
# covars <- c("sample_id", "age", "diagnosis", "BayesSpace", "nspots", "sum_umi", "expr_chrM_ratio","RIN",  "sample_processing", "diag_expr_interact","slide", "round")
# logcounts_pseudobulk <- cpm(calcNormFactors(pb_data), log = TRUE, prior.count = 1)
# rownames(logcounts_pseudobulk) <- rownames(assays(pb_data)$counts)
# colnames(logcounts_pseudobulk) <- colnames(assays(pb_data)$counts)
# assays(pb_data)$logcounts <- logcounts_pseudobulk
# 
# var.m = getVarianceExplained(pb_data, variables=covars)
# #par(mfrow=c(4,3))
# #for(i in colnames(var.m)) {
# #  qqnorm(var.m[,i], pch = 1, frame = FALSE, main=i)
# #  qqline(var.m[,i], col = "steelblue", lwd = 2)
# #}
# #decidedly not normal distribution
# cor.var.m = cor(var.m, method="spearman")
# col_annot = data.frame(colMeans(var.m))
# colnames(col_annot) = "percVar"
# ann_colors = list(
#   percVar = colorRampPalette(c("white", "purple3", "black"), bias=1)(10)
# )
# # Output file
# outfile <- here(plot_dir, "variance-explained_covars_heatmap.png")
# 
# # Open PNG device
# png(filename = outfile, height = 7, width = 9, units = "in", res = 300, bg = "white")
# 
# # Plot heatmap
# pheatmap(
#   cor.var.m,
#   annotation_col = col_annot,
#   annotation_colors = ann_colors,
#   annotation_names_col = FALSE,
#   annotation_legend = TRUE
# )
# 
# dev.off()
# 
# #### filter data ##
# #filter by expression before recalculating norm counts
# rowData(pb_data)$high_expr_group_sample_id <- filterByExpr(pb_data, group = pb_data$sample_id)
# rowData(pb_data)$high_expr_group_cluster <- filterByExpr(pb_data, group = pb_data$SpD_11)
# 
# with(rowData(pb_data), table(high_expr_group_sample_id, high_expr_group_cluster))
# spe_keep.genes = rownames(pb_data)[rowData(pb_data)$high_expr_group_sample_id & rowData(pb_data)$high_expr_group_cluster]
# 
# pb_data <- pb_data[spe_keep.genes, ]
# dim(pb_data) #14177   176
# 
# logcounts_pseudobulk <- cpm(calcNormFactors(pb_data), log = TRUE, prior.count = 1)
# rownames(logcounts_pseudobulk) <- rownames(assays(pb_data)$counts)
# colnames(logcounts_pseudobulk) <- colnames(assays(pb_data)$counts)
# assays(pb_data)$logcounts <- logcounts_pseudobulk
# 
# var.m = getVarianceExplained(pb_data, variables=covars)
# 
# cor.var.m = cor(var.m, method="spearman")
# col_annot = data.frame(colMeans(var.m))
# colnames(col_annot) = "percVar"
# ann_colors = list(
#   percVar = colorRampPalette(c("white", "purple3", "black"), bias=1)(10)
# )
# # Output file
# outfile <- here(plot_dir, "variance-explained_covars_heatmap_filtered.png")
# 
# png(filename = outfile, height = 7, width = 9, units = "in", res = 300, bg = "white")
# 
# pheatmap(
#   cor.var.m,
#   annotation_col = col_annot,
#   annotation_colors = ann_colors,
#   annotation_names_col = FALSE,
#   annotation_legend = TRUE
# )
# 
# dev.off()
# 
# plot_data <- as.data.frame(colData(pb_data)) |>
#   select(sample_id, age, diagnosis, BayesSpace, nspots, sum_umi, expr_chrM_ratio, pmi)
# 
# plot_data_summary <- plot_data |>
#   select(sample_id, age, diagnosis, expr_chrM_ratio, pmi) |>
#   distinct(sample_id, .keep_all = TRUE)
# 
# pdf(here(plot_dir, "age_vs_pmi_by_diagnosis.pdf"), width = 8, height = 6)
# ggplot(plot_data_summary, aes(x = age, y = pmi, color = diagnosis)) +
#   geom_point(size = 3, alpha = 0.8) +
#   #geom_smooth(method = "lm", se = TRUE, aes(fill = diagnosis), alpha = 0.2) +
#   stat_smooth(method = "lm", geom = "line", alpha = 0.6, linewidth = 0.6, span = 0.25, color = "orangered3") +
#   geom_text_repel(aes(label = sample_id), size = 3, max.overlaps = 15) +
#   scale_color_manual(values = c("Control" = "blue", "Autism" = "red")) +
#   #scale_fill_manual(values = c("Control" = "blue", "Autism" = "red")) +
#   labs(subtitle = paste0("Corr: ", signif(CCA["age", "pmi"], digits = 3)), x = "Age", y = "PMI", color = "Diagnosis") +
#   theme_bw() +
#   theme(legend.position = "bottom")
# dev.off()
# 
# 
# plot_data_summary$diagnosis_expr_chrM_ratio <- model.matrix(~ diagnosis * expr_chrM_ratio, data = plot_data_summary)[, "diagnosisAutism:expr_chrM_ratio"]
# 
# pdf(here(plot_dir, "diagnosis_vs_diagexprchrMratio.pdf"), width = 8, height = 6)
# ggplot(plot_data_summary, aes(x = diagnosis, y = diagnosis_expr_chrM_ratio, color = diagnosis)) +
#   geom_boxplot(size = 0.25, width = 0.32, color = "black", outlier.color = NA) +
#   geom_jitter(width = 0.15, alpha = 1, size = 1.5) +
#   geom_text_repel(aes(label = sample_id), size = 3, max.overlaps = 15) +
#   scale_color_manual(values = c("Control" = "blue", "Autism" = "red")) +
#   labs(
#     subtitle = paste0("Corr: ", signif(CCA["diagnosis", "diagnosis:expr_chrM_ratio"], digits = 3)),
#     x = "Diagnosis",
#     y = "diagnosis:expr_chrM_ratio",
#     color = "Diagnosis"
#   ) +
#   theme_bw() +
#   theme(legend.position = "bottom")
# dev.off()
