library("SummarizedExperiment")
library("tidyverse")
library("jaffelab")
library("edgeR")
library("ggplot2")
library("ggpubr")
library("here")
library("sessioninfo")

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
plot_dir <- here("plots", "06_differential_expression", "10_boxplots_cleaningY", "test_probeset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#load data
pb_data <- readRDS(here(data_dir,"test_probeset_summed_k12.rds"))
dim(pb_data)
# [1] 16782   192

counts <- assays(pb_data)$counts
# Calculate CPM and apply log2 transformation with pseudocount
# find("cpm")
# [1] "package:SingleCellExperiment" "package:edgeR"
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)

# Store log2 CPM in the assays list
assays(pb_data)$log2_cpm <- log2_cpm

# logcounts <- edgeR::cpm(calcNormFactors(pb_data), log = TRUE, prior.count = 1)
# rownames(logcounts) <- rownames(assays(pb_data)$counts)
# colnames(logcounts) <- colnames(assays(pb_data)$counts)
# assays(pb_data)$logcounts <- logcounts

## residualize expression
gexprs = assays(pb_data)$log2_cpm
#gexprs = assays(pb_data)$logcounts


# define model
pd <- colData(pb_data)
mod <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + nspots + age, data= pd)
# desired order of column names
desired_order <- c("(Intercept)",
                   "diagnosisAutism",
                   "expr_chrM_ratio",
                   "diagnosisAutism:expr_chrM_ratio",
                   "Visium_Reagentlot_2",
                   "nspots",
                   "age")

# Reorder the columns of the model matrix
mod <- mod[, desired_order]
gene_name <- "MTX2" #up BP model4 fdr2
#"BMI1" #all CC model4 fdr2
#"ACAP3" #intersect_up6_down4
p_val= 4 #preserve the first 4 columns, cleanout the VisiumReagent, age and nspots
gene_id=which(rowData(pb_data)$gene_name == gene_name)

# Clean expression matrix
y_clean <- cleaningY(gexprs, mod, P = p_val)

# Extract expression for selected gene
gene_expr <- y_clean[gene_id, ]

# Add expression to phenotype data
pd$gene_expr <- gene_expr

# Compute stats
pd<-as.data.frame(pd)

## Fit model: Y ~ diagnosis + expr_chrM_ratio + diagnosis:expr_chrM_ratio
fit_gene <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
summary_fit <- summary(fit_gene)

# example gene_name = "MTX2"
# lm(formula = gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
#
# Residuals:
#     Min      1Q  Median      3Q     Max
# -5.9287 -0.3214  0.1725  0.5879  3.1715
#
# Coefficients:
#                                 Estimate Std. Error t value Pr(>|t|)
# (Intercept)                       3.3379     0.3510   9.510   <2e-16 ***
# diagnosisAutism                   0.8813     0.4919   1.792   0.0748 .
# expr_chrM_ratio                   2.9490     2.7470   1.074   0.2844
# diagnosisAutism:expr_chrM_ratio  -7.9640     4.3420  -1.834   0.0682 .
# ---
# Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#
# Residual standard error: 1.158 on 188 degrees of freedom
# Multiple R-squared:  0.018,     Adjusted R-squared:  0.002325
# F-statistic: 1.148 on 3 and 188 DF,  p-value: 0.3309

# Extract t-statistics
t_beta1 <- summary_fit$coefficients["diagnosisAutism", "t value"]
t_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "t value"]

# Create label text
label_text <- paste0("t(beta1) = ", round(t_beta1, 2), "\n",
                     "t(beta3) = ", round(t_beta3, 2))

# Create plot
p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
  geom_point(size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, fullrange = TRUE) +
  annotate("text", x = max(pd$expr_chrM_ratio, na.rm = TRUE) - 0.1,
            y = max(pd$gene_expr, na.rm = TRUE) +0.5,
           label = label_text, hjust = 0, size = 3) +
  labs(
    title = paste("Gene", gene_name," (P =", p_val, ")"),
    y = "Gene Expression (log2cpm)",
    x = "Mitochondrial Expression Ratio"
  ) +
  theme_bw()

# # Create plot with p-value and t-stat
# p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
#   geom_point(size = 2, alpha = 0.7) +
#   geom_smooth(method = "lm", se = TRUE, fullrange = TRUE) +
#   labs(
#     title = paste("Gene ACAP3 (P =", p_val, ")"),
#     y = "Gene Expression (log2cpm)",
#     x = "Mitochondrial Expression Ratio"
#   ) +
#   theme_bw()


plot_path <- file.path(plot_dir, paste0("gene",gene_name, "_P", p_val, ".png"))
ggsave(plot_path, plot = p, width = 6, height = 4)


#################################################################
# mod1 <- model.matrix(~ diagnosis + Visium_Reagent, data= pd)
# mod2 <- model.matrix(~ diagnosis + Visium_Reagent + expr_chrM_ratio + age, data= pd)
# mod3 <- model.matrix(~ diagnosis + Visium_Reagent + expr_chrM_ratio + age + pmi, data= pd)
# mod4 <- model.matrix(~ diagnosis + Visium_Reagent + expr_chrM_ratio + age +nspots, data= pd)
# mod5 <- model.matrix(~ diagnosis + Visium_Reagent + expr_chrM_ratio + age + pmi +nspots, data= pd)
# mod6 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent, data= pd)
# mod7 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age, data= pd)
# mod8 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + pmi, data= pd)
# mod9 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age +nspots, data= pd)
# mod10 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + pmi +nspots, data= pd)
# # mod5_7 <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age + nspots + pmi + sum_umi, data= pd)
# # Error in solve.default(t(mod) %*% mod) : system is computationally singular: reciprocal condition number = 1.07879e-17
# ## cannot include expr_chrM_ratio and sum_umi together- singularity error: Error in solve.default(t(mod) %*% mod) :
# ## system is computationally singular: reciprocal condition number = 4.95427e-17
#
# # Choose gene index
# gene_id <- 1 # MT-CO3 gene_id: 16776
# p_val= 2 # 5 for mod6, 6 for mod7... check model.matrix to see the col number
# mod_list <- list(mod1 = mod1, mod2 = mod2, mod3 = mod3, mod4 = mod4, mod5 = mod5, mod6 = mod6, mod7 = mod7, mod8 = mod8, mod9 = mod9, mod10 = mod10)
# pd<-as.data.frame(pd)
# for (mod_name in names(mod_list)) {
#     mod <- mod_list[[mod_name]]
#
#     # Clean expression matrix
#     y_clean <- cleaningY(gexprs, mod, P = p_val)
#
#     # Extract expression for selected gene
#     gene_expr <- y_clean[gene_id, ]
#
#     # Add expression to phenotype data
#     pd$gene_expr <- gene_expr
#
#     # Compute stats
#     stat_res <- compare_means(gene_expr ~ diagnosis, data = pd, method = "t.test")
#
#     # Create plot with p-value and t-stat
#     p <- ggplot(pd, aes(x = diagnosis, y = gene_expr)) +
#         geom_boxplot(fill = "lightblue", color = "black") +
#         geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
#         stat_compare_means(method = "t.test", label = "p.format",
#                            aes(label = paste0("p = ", ..p.format.., "\nt = ", round(..statistic.., 2)))) +
#         labs(title = paste("Gene", gene_id, "- Expression by Diagnosis (P =", p_val, ")"),
#              y = "Log2 CPM (cleaned)", x = "Diagnosis") +
#         theme_bw()
#
#     # Save to plot directory
#     plot_path <- file.path(plot_dir, paste0("gene", gene_id, "_", mod_name, "_P", p_val, "_boxplot.png"))
#     ggsave(plot_path, plot = p, width = 6, height = 4)
# }

