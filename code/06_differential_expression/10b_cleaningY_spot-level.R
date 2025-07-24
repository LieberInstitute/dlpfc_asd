library("SummarizedExperiment")
library("tidyverse")
library("jaffelab")
library("edgeR")
library("ggplot2")
library("readr")
library("ggpubr")
library("here")
library("sessioninfo")

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
plot_dir <- here("plots", "06_differential_expression", "10_boxplots_cleaningY", "test_probeset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#load data
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "test_probeset", "spe_ASD"))
problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
pb_data <- spe
pb_data$Visium_Reagent <- ifelse(spe$sample_id %in% problematic_samples, "lot_2", "lot_1")
pb_data$Visium_Reagent <- as.factor(pb_data$Visium_Reagent)

# pb_data <- readRDS(here(data_dir,"test_probeset_summed_k12.rds"))
dim(pb_data)
# [1] 16782 67821 spot-level

counts <- assays(pb_data)$counts
# Calculate CPM and apply log2 transformation with pseudocount
# find("cpm")
# [1] "package:SingleCellExperiment" "package:edgeR"
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)

# Store log2 CPM in the assays list
assays(pb_data)$log2_cpm <- log2_cpm

table(colData(pb_data)$BayesSpace_PCA_Harmony_k12)
#table(colData(pb_data)$BayesSpace)
domain_of_interest <- "Sp12D08" # all DEGs
keep <- colData(pb_data)$BayesSpace_PCA_Harmony_k12 == domain_of_interest
pb_domain <- pb_data[, keep]

## residualize expression
gexprs = assays(pb_domain)$log2_cpm #gene expression for domain 8


# define model
pd <- colData(pb_domain)
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)
mod <- model.matrix(~ diagnosis * expr_chrM_ratio + Visium_Reagent + age, data= pd) #dont use nspots at spot level.
# desired order of column names
desired_order <- c("(Intercept)",
                   "diagnosisAutism",
                   "expr_chrM_ratio",
                   "diagnosisAutism:expr_chrM_ratio",
                   "Visium_Reagentlot_2",
                   #"nspots",
                   "age")

# Reorder the columns of the model matrix
mod <- mod[, desired_order]
n_terms_protect = 4 #preserve the first 4 columns, cleanout the VisiumReagent, age

# read the DEGs csv 10% FDR
deg_model4 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model4_k12_fdr1.csv"), stringsAsFactors = FALSE)
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr1.csv"), stringsAsFactors = FALSE)

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

# Set PDF output path
plot_path <- file.path(plot_dir, "spot_level_model4_Sp12D08_DEGs_fdr1.pdf")
pdf(plot_path, width = 8, height = 8) #(6,4) for DEGs
# plot_path <- file.path(plot_dir, "model4_gene_plots_by_sample_4x4.pdf")
# pdf(plot_path, width = 10, height = 10)

# Loop through DEGs
for (i in seq_len(nrow(deg_model4))) {
    gene_name <- trimws(deg_model4$gene_name[i])
    regulation <- trimws(deg_model4$Regulation[i])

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
        geom_point(size = 0.5, alpha = 0.7) + ## size= 1 for spot-level
        geom_smooth(method = "lm", se = TRUE, fullrange = TRUE) +  # extend lines across plot
        scale_x_continuous(limits = c(0, max_x)) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
        annotate(
            "text",
            x = 0.01,
            y = min(pd$gene_expr, na.rm = TRUE) - 4,
            label = label_text,
            hjust = 0,
            size = 3 ## 3for spot plots, 2 for facet
        )+
        labs( ##add Slope Difference for model6, Intercept for model4
            title = paste("Gene:", gene_name, "(",regulation,": Intercept)"),
            y = "Gene Expression (log2 CPM) \n - Covariates",
            x = "Mitochondrial Expression Ratio"
        ) +
        theme_bw() #+
        #facet_wrap(~ sample_id, ncol = 4)

    # Print to PDF
    print(p)
}

dev.off()

#####################################################################
########### check expr_chrM vs expr_chrM_ratio :Sp12D08 #############
#####################################################################
plot_path <- file.path(plot_dir, "spot_level_expr_chrM_vs_expr_chrM_ratio.pdf")
pdf(plot_path, width = 8, height = 8)
p <- ggplot(as.data.frame(colData(pb_domain)),
    aes(x = expr_chrM_ratio, y = expr_chrM, color = diagnosis)) +
    geom_point(size = 1) +
    geom_smooth(method = "lm", se = FALSE) +
    labs(title = "Mitochondrial Expression Ratio vs Total Mitochondrial UMIs",
        x = "expr_chrM_ratio (Mito UMI / Total UMI)",
        y = "expr_chrM (Total Mitochondrial UMIs)") +
    theme_bw()
    print(p)

dev.off()

#############################################################
######### spot level expr_chrM regression plots #############
#############################################################
head(pd$expr_chrM)
# [1] 2143 2027 3103 1256 1195 1547
class(pd$expr_chrM)
# [1] "numeric"

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

plot_path <- file.path(plot_dir, "MT_UMI_spot_level_model4_Sp12D08_DEGs_fdr1.pdf")
pdf(plot_path, width = 8, height = 8)

# Loop through DEGs
for (i in seq_len(nrow(deg_model4))) {
    gene_name <- trimws(deg_model4$gene_name[i])
    regulation <- trimws(deg_model4$Regulation[i])

    gene_id <- which(rowData(pb_domain)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    # Extract gene expression
    gene_expr <- y_clean[gene_id, ]

    # Add to metadata
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod[, "expr_chrM_ratio"]# not used here
    pd$diagnosis <- factor(pd$diagnosis)

    # Fit model
    fit_gene <- lm(gene_expr ~ diagnosis * expr_chrM, data = pd)
    summary_fit <- summary(fit_gene)

    # Extract coefficients and p-values
    beta1 <- summary_fit$coefficients["diagnosisAutism", "Estimate"]
    p_beta1 <- summary_fit$coefficients["diagnosisAutism", "Pr(>|t|)"]
    t_beta1 <- summary_fit$coefficients["diagnosisAutism", "t value"]
    beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM", "Estimate"]
    p_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM", "Pr(>|t|)"]
    t_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM", "t value"]


  # Label text
    label_text <- paste0(
        "intercept: ", signif(beta1, 2),
        ", p_val = ", signif(p_beta1, 2),
        ", t = ", signif(t_beta1, 2),"\n",
        "slope diff: ", signif(beta3, 2),
        ", p_val = ", signif(p_beta3, 2),
        ", t = ", signif(t_beta3, 2)
    )

    max_x <- max(pd$expr_chrM, na.rm = TRUE)

  # Create plot
    p <- ggplot(pd, aes(x = expr_chrM, y = gene_expr, color = diagnosis)) +
        scale_color_manual(values = c("Autism" = "#F8766D", "Control" = "#00BFC4")) +
        geom_point(size = 0.5, alpha = 0.7) + ## size= 1 for spot-level
        geom_smooth(method = "lm", se = TRUE, fullrange = TRUE) +  # extend lines across plot
        scale_x_continuous(limits = c(0, max_x)) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
        annotate(
            "text",
            x = 0.01,
            y = min(pd$gene_expr, na.rm = TRUE) - 4,
            label = label_text,
            hjust = 0,
            size = 3 ## 3for spot plots, 2 for facet
        )+
        labs( ##add Slope Difference for model6, Intercept for model4
            title = paste("Gene:", gene_name, "(",regulation,": Intercept )"),
            y = "Gene Expression (log2 CPM) \n - Covariates",
            x = "expr_chrM (Total Mitochondrial UMIs)"
        ) +
        theme_bw()

    print(p)
}

dev.off()


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
