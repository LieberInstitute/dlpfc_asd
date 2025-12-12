##layer restricted model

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
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03f_layer_restricted","final_dataset")
plot_dir <- here("plots", "06_differential_expression", "10b_cleaningY_LR", "final_dataset")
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
gexprs = assays(pb_data)$log2_cpm

table(colData(pb_data)$BayesSpace)

colData(pb_data)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", 
    colData(pb_data)$BayesSpace))
domain <- "WM~Sp11D03"
domain_of_interest <- domain #all DEGs from the domain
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
pd$group <- interaction(pd$diagnosis, pd$BayesSpace, drop=TRUE) ## else there n_terms_protect>10

## interaction model
mod_i <- model.matrix(~ 0 + group * expr_chrM_ratio + sample_processing + nspots + age +RIN, data= pd)
# colnames(mod_i)


# Get current column names of the model matrix
current_cols <- colnames(mod_i)

# columns at the end
end_cols <- c("sample_processingbatch_2", "nspots", "age", "RIN")

# Keep other columns in the same order
front_cols <- setdiff(current_cols, end_cols)

# Combine front columns + end columns
desired_order <- c(front_cols, end_cols)

# Reorder the columns of the model matrix
mod_i <- mod_i[, desired_order]
# Number of terms to protect (P)
P_inter <- length(front_cols) #preserve the front columns, cleanout the sample_procesing, age, nspots and RIN
##4
# colnames(mod_i) <- make.names(colnames(mod_i))

y_clean_inter <- cleaningY(gexprs, mod_i, P = P_inter)
# read the DEGs csv 5% FDR
dom="WM_Sp11D03"
deg_model <- read.csv(file = here(data_dir_DEGs,"interaction_with_MTratio", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)
#deg_model$Regulation <- ifelse(deg_model$logFC < 0, "Downregulated", "Upregulated")
# gene_name <- "MTX2" #up BP model4 fdr2
# #"BMI1" #all CC model4 fdr2
# #"ACAP3" #intersect_up6_down4

# Set PDF output path
dir.create(here(plot_dir, "interaction_with_MTratio"))
plot_inter <- here(plot_dir, "interaction_with_MTratio")
plot_path <- file.path(plot_inter, paste0("DEG_",dom,"_FDR0.05.pdf"))
pdf(plot_path, width = 6, height = 4)

# Loop through DEGs
for (i in seq_len(nrow(deg_model))) {
    gene_name <- trimws(deg_model$gene_name[i]) #LSS
    regulation <- trimws(deg_model$Regulation[i]) #Downregulated

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    # Extract gene expression
    gene_expr <- y_clean_inter[gene_id, ]

    # Add to metadata
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod_i[, "expr_chrM_ratio"]
    pd$diagnosis <- as.factor(pd$diagnosis)
    #pd$group <- as.factor(pd$group)

    # Fit model
    fit_gene <- lm(gene_expr ~ group * expr_chrM_ratio, data = pd)
    #coefs <- coef(fit_gene)
    #print(coefs)
    summary_fit <- summary(fit_gene)

    # Extract coefficients and p-values
    beta3 <- summary_fit$coefficients["groupAutism.WM~Sp11D03:expr_chrM_ratio", "Estimate"]
    p_beta3 <- summary_fit$coefficients["groupAutism.WM~Sp11D03:expr_chrM_ratio", "Pr(>|t|)"]
    t_beta3 <- summary_fit$coefficients["groupAutism.WM~Sp11D03:expr_chrM_ratio", "t value"]

  # Label text
    label_text <- paste0(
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
            title = paste("Gene:", gene_name, "(",regulation,": diagnosisAutism.SpD:MT_ratio )"),
            y = "Gene Expression (log2 CPM) \n - Covariates",
            x = "Mitochondrial Expression Ratio"
        ) +
        theme_bw()

    # Print to PDF
    print(p)
}

dev.off()

###############################################
mod_no_inter <- model.matrix(
    ~ 0 + group + expr_chrM_ratio + sample_processing + nspots + age + RIN,
    data = pd
)
colnames(mod_no_inter)
end_cols <- c("sample_processingbatch_2", "nspots", "age", "RIN")
front_cols <- setdiff(colnames(mod_no_inter), end_cols)
desired_order <- c(front_cols, end_cols)
mod_no_inter <- mod_no_inter[, desired_order]

P_no_inter <- length(front_cols)
y_clean_no_inter <- cleaningY(gexprs, mod_no_inter, P = P_no_inter)

dir.create(here(plot_dir, "no_interaction_with_MTratio"))
plot_no_inter <- here(plot_dir, "no_interaction_with_MTratio")

# read the DEGs csv 5% FDR

deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"no_interaction_with_MTratio", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)
pd<-as.data.frame(pd)
plot_path_no_inter <- file.path(plot_no_inter, paste0("DEG_",dom,"_FDR0.05-compare-means.pdf"))
pdf(plot_path_no_inter, width = 6, height = 4)

# Loop through DEGs
for (i in seq_len(nrow(deg_model_no_inter))) {
    gene_name <- trimws(deg_model_no_inter$gene_name[i]) #"CHST2"
    regulation <- trimws(deg_model_no_inter$Regulation[i]) #Downregulated

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    # Extract gene expression
    gene_expr <- y_clean_no_inter[gene_id, ]

    # Add to metadata
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod_no_inter[, "expr_chrM_ratio"]
    pd$diagnosis <- as.factor(pd$diagnosis)
    
    # Compute stats
    stat_res <- compare_means(gene_expr ~ diagnosis, data = pd, method = "t.test")

    # Create plot with p-value and t-stat
    p <- ggplot(pd, aes(x = diagnosis, y = gene_expr)) +
        geom_boxplot() +
        geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
        stat_compare_means(method = "t.test", label = "p.format",
                           aes(label = paste0("p = ", ..p.format.., "\nt = ", round(..statistic.., 2)))) +
        labs(title = paste("Gene", gene_name),
             y = "Gene Expression (log2 CPM) - Covariates", x = "Diagnosis") +
        theme_bw()
    # Print to PDF
    print(p)
}

dev.off()    


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
