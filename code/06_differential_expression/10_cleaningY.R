library("SummarizedExperiment")
library("tidyverse")
library("jaffelab")
library("edgeR")
library("ggplot2")
library("readr")
library("ggpubr")
library("here")
library("sessioninfo")

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit","final_dataset")
plot_dir <- here("plots", "06_differential_expression", "10_boxplots_cleaningY", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Define domains to analyze
# domains_to_analyze <- c("L3~Sp11D11", "L4~Sp11D02", "L5_4~Sp11D07")

# --- Get command-line argument from SLURM ---
args <- commandArgs(trailingOnly = TRUE)
dom <- args[1]  # Domain comes from SLURM array job
cat("Processing domain:", dom, "\n")

#load data
#dom <-"L3~Sp11D11"
# rds_file <- here(data_dir_DEGs, paste0("i_vlmf_", dom, ".rds"))
# pb_data <- readRDS(rds_file)
#load data
pb_data <- readRDS(here(data_dir,"final_dataset_summed_k11.rds"))
dim(pb_data)

counts <- assays(pb_data)$counts
# Calculate CPM and apply log2 transformation with pseudocount
# find("cpm")
# [1] "package:SingleCellExperiment" "package:edgeR"
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)

# Store log2 CPM in the assays list
assays(pb_data)$log2_cpm <- log2_cpm


table(colData(pb_data)$BayesSpace)
if (dom=="L5_4~Sp11D07") {
    colData(pb_data)$BayesSpace <- factor(gsub(
        "L5/4~Sp11D07", "L5_4~Sp11D07", colData(pb_data)$BayesSpace
    ))
}
domain_of_interest <- dom #all DEGs from the domain
keep <- colData(pb_data)$BayesSpace == domain_of_interest
pb_domain <- pb_data[, keep]

## residualize expression
gexprs = assays(pb_domain)$log2_cpm #gene expression for domain of interest
#gexprs = assays(pb_data)$logcounts

# define model
pd <- colData(pb_domain)
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)
mod <- model.matrix(~ diagnosis * expr_chrM_ratio + sample_processing + nspots + age +RIN, data= pd)
# desired order of column names
desired_order <- c("(Intercept)",
                   "diagnosisAutism",
                   "expr_chrM_ratio",
                   "diagnosisAutism:expr_chrM_ratio",
                   "sample_processingbatch_2",
                   "nspots",
                   "age",
                   "RIN")

# Reorder the columns of the model matrix
mod <- mod[, desired_order]
n_terms_protect = 4 #preserve the first 4 columns, cleanout the sample_procesing, age, nspots and RIN

# read the DEGs csv 10% FDR
deg_model <- read.csv(file = here(data_dir_DEGs, paste0("i_DEG_",dom,"_FDR0.05.csv")), stringsAsFactors = FALSE)
deg_model$Regulation <- ifelse(deg_model$logFC < 0, "Downregulated", "Upregulated")
# gene_name <- "MTX2" #up BP model4 fdr2
# #"BMI1" #all CC model4 fdr2
# #"ACAP3" #intersect_up6_down4

# Set PDF output path
plot_path <- file.path(plot_dir, paste0("i_DEG_",dom,"_FDR0.05.pdf"))
pdf(plot_path, width = 6, height = 4)

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

# Loop through DEGs
for (i in seq_len(nrow(deg_model))) {
    gene_name <- trimws(deg_model$gene_name[i])
    regulation <- trimws(deg_model$Regulation[i])

    gene_id <- which(rowData(pb_domain)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    # Extract gene expression
    gene_expr <- y_clean[gene_id, ]

    # Add to metadata
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod[, "expr_chrM_ratio"]
    pd$diagnosis <- as.factor(pd$diagnosis)

    # Fit model
    fit_gene <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
    summary_fit <- summary(fit_gene)

    # Extract coefficients and p-values
    beta1 <- summary_fit$coefficients["diagnosisAutism", "Estimate"]
    p_beta1 <- summary_fit$coefficients["diagnosisAutism", "Pr(>|t|)"]
    t_beta1 <- summary_fit$coefficients["diagnosisAutism", "t value"]
    beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "Estimate"]
    p_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "Pr(>|t|)"]
    t_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "t value"]

  # Label text
    label_text <- paste0(
        "intercept: ", round(beta1, 2),
        ", p_val = ", signif(p_beta1, 2),
        ", t = ", signif(t_beta1, 2),"\n",
        "slope diff: ", round(beta3, 2),
        ", p_val = ", signif(p_beta3, 2),
        ", t = ", signif(t_beta3, 2)
    )

    max_x <- max(pd$expr_chrM_ratio, na.rm = TRUE)

  # Create plot
    p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
        scale_color_manual(values = c("Autism" = "#F8766D", "Control" = "#00BFC4")) +
        geom_point(size = 2, alpha = 0.7) +
        geom_smooth(method = "lm", se = TRUE, fullrange = TRUE) +  # extend lines across plot
        scale_x_continuous(limits = c(0, max_x)) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
        annotate(
            "text",
            x = 0.01,
            y = min(pd$gene_expr, na.rm = TRUE) - 4,
            label = label_text,
            hjust = 0,
            size = 3
        )+
        labs( ##add Slope Difference for model6, Intercept for model4
            title = paste("Gene:", gene_name, "(",regulation,": Slope Difference)"),
            y = "Gene Expression (log2 CPM) \n - Covariates",
            x = "Mitochondrial Expression Ratio"
        ) +
        theme_bw()

    # Print to PDF
    print(p)
}

dev.off()


# ########### check expr_chrM vs expr_chrM_ratio :Sp12D08 #############
# plot_path <- file.path(plot_dir, "pseudobulk_level_expr_chrM_vs_expr_chrM_ratio.pdf")
# pdf(plot_path, width = 8, height = 8)
# p <- ggplot(as.data.frame(colData(pb_domain)),
#     aes(x = expr_chrM_ratio, y = expr_chrM, color = diagnosis)) +
#     scale_color_manual(values = c("Autism" = "#F8766D", "Control" = "#00BFC4")) +
#     geom_point(size = 1) +
#     geom_text_repel(aes(label = sample_id), size = 3) +
#     geom_smooth(method = "lm", se = FALSE) +
#     labs(title = "Mitochondrial Expression Ratio vs Total Mitochondrial UMIs",
#          x = "expr_chrM_ratio (Mito UMI / Total UMI)",
#          y = "expr_chrM (Total Mitochondrial UMIs)") +
#     theme_bw()
#     print(p)
#
# dev.off()
#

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

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
