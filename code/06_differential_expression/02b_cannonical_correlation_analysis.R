library("variancePartition")
library("scater")
library("edgeR")
library("pheatmap")
library("dplyr")
library("tidyverse")
library("ggplot2")
library("ggpubr")
library("ggrepel")
library("variancePartition")
library("lme4")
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

# Extract phenotype data
pd <- as.data.frame(colData(pb_data))

## Plot heatmap of correlations
## Define all variables to examine; remove those with single values
formula <- ~ diagnosis + sample_processing + round + slide + nspots + age + RIN + sum_umi + layer+ sample_id

## Measure correlations
CCA <- canCorPairs(formula, colData(pb_data))

CCA

## Heatmap
png(filename = here(plot_dir, "CCA_k09_LAM.png"), width = 7, height = 7, units = "in", res = 300)
pheatmap(
    CCA,
    color = hcl.colors(50, "YlOrRd", rev = TRUE),
    fontsize = 10,
    border_color = "black",
    cellwidth = 15,  # use numbers not unit()
    cellheight = 15 , # same
    angle_col = 90   # rotate x-axis labels vertically
)
dev.off()

message("Variance Partiton LAM")
assays(pb_data)
message("add logcounts to prepare data for variance partition")
logcounts_pseudobulk <- cpm(calcNormFactors(pb_data), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(pb_data)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(pb_data)$counts)
assays(pb_data)$logcounts <- logcounts_pseudobulk

ncol(pb_data) == nrow(pd) #[1] TRUE
colnames(pb_data) <- rownames(pd)

#### Variance Partition ####
# adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/f0e09193752848f869fb138cd7faf0d8ef2cd02e/code/09_pseudoBulkDGE_Visium/02_VariancePartition_Visium.R#L55-L82
# pd$diagnosis <- factor(pd$diagnosis)

my_forms <- list(
    covars = ~ (1 | diagnosis) + (1 | sample_processing) + nspots + age + RIN +sum_umi + (1|layer)+ (1 | sample_id),
    covars_noSID = ~ (1 | diagnosis) + (1 | sample_processing) + nspots + age + RIN +sum_umi + (1|layer)+ (1 | sample_id),
    covars_mito = ~ (1 | diagnosis) + (1 | sample_processing) + expr_chrM_ratio + nspots + age + RIN +sum_umi+ (1|layer)+ (1 | sample_id)
)

args(variancePartition::fitExtractVarPartModel)
# lmer_model <- lmer((1|diagnosis) ~  expr_chrM_ratio + nspots + sum_umi + (1 | Visium_Reagent) + age + pmi, data = pd)
# summary(lmer_model)
# required_vars <- c("diagnosis", "expr_chrM_ratio", "Visium_Reagent", "slide", "round", "nspots", "age", "pmi", "sum_umi")
#

options(warnPartialMatchArgs = FALSE)
options(warn = 0)  # Show warnings normally, don't treat them as errors

# target_covar <- "sample_processing" # for outlier genes
varPart_summary <- map2_dfr(my_forms, names(my_forms), function(formula, form_name){

    message(Sys.time(), " - VarPart: ", form_name)
    formula <- as.formula(formula)
    varPart <- fitExtractVarPartModel(logcounts(pb_data), formula, pd)

    varPart_summary <- as.data.frame(apply(varPart, 2, summary)) |>
        rownames_to_column("metric") |>
        pivot_longer(!metric) |>
        mutate(form = form_name)

    vp <- sortCols(varPart)

    # violin plot
    vp_violin <- plotVarPart(vp, ) + labs(title = "LAM")+#, subtitle = form_name)+
  theme(
      plot.title = element_text(size = 22, hjust = 0.5, face = "bold"),
      axis.title.y = element_text(size = 22),  # y-axis title font size
      axis.text.x = element_text(vjust = 0.5, hjust = 1,
          angle = 90, size = 18),  # rotate x-axis labels
      axis.text.y = element_text(size = 18)   # increase y-axis tick labels
  )
    ggsave(vp_violin, filename = here(plot_dir, sprintf("violin_LAM_%s.pdf", form_name)))

    return(varPart_summary)
})

write_csv(varPart_summary, file = here(data_dir, "LAM_varPartition_summary.csv"))
errors <- attr(varPart_summary, "errors")
length(errors)
head(errors, 10)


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
