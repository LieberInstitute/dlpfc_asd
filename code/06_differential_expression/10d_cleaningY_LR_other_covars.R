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
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03f_layer_restricted","post_drop","blockby-sample_id_other_covars")
plot_dir <- here("plots", "06_differential_expression", "10b_cleaningY_LR", "post_drop", "blockby-sample_id_other_covars")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Define domains to analyze
# domains_to_analyze <- c("L3~Sp11D11", "L4~Sp11D02", "L5_4~Sp11D07")

# --- Get command-line argument from SLURM ---
args <- commandArgs(trailingOnly = TRUE)
dom <- args[1]  # Domain comes from SLURM array job
cat("Processing domain:", dom, "\n")

#load data
## -----------------------------
# Setup: pseudobulk data
# -----------------------------
pb_data <- readRDS(here(data_dir,"QC_final_dataset_summed_k11.rds"))
dim(pb_data)
# to match the LR and LA models
# revised genes, recalculated on filtered samples
rowData(pb_data)$high_expr_group_sample_id <- filterByExpr(pb_data, group = pb_data$sample_id)
rowData(pb_data)$high_expr_group_cluster <- filterByExpr(pb_data, group = pb_data$BayesSpace)
pb_data <- pb_data[rowData(pb_data)$high_expr_group_sample_id==T & rowData(pb_data)$high_expr_group_cluster==T,]
dim(pb_data) ##14177   176

with(rowData(pb_data), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(pb_data)[rowData(pb_data)$high_expr_group_sample_id & rowData(pb_data)$high_expr_group_cluster]

pb_data <- pb_data[spe_keep.genes, ]
dim(pb_data) #[1] 14177   176

counts <- assays(pb_data)$counts
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)
assays(pb_data)$log2_cpm <- log2_cpm
gexprs <- assays(pb_data)$log2_cpm # gexprs: full log2 CPM
colData(pb_data)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", 
    colData(pb_data)$BayesSpace))
# colData
pd <- as.data.frame(colData(pb_data))
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)
pd$group <- interaction(pd$diagnosis, pd$BayesSpace)
# Domains
domains <- unique(pd$BayesSpace)
# # -----------------------------
# # Model matrices
# # -----------------------------
# # Non-interaction model
# mod_no_inter <- model.matrix(
#     ~ 0 + group + expr_chrM_ratio + sample_processing
#     data = pd
# )
# 
# # Interaction model
# mod_inter <- model.matrix(
#     ~ 0 + group * expr_chrM_ratio + sample_processing,
#     data = pd
# )
dx = pd$diagnosis
clus = pd$BayesSpace
group = interaction(dx, clus)
table(group)
dom="WM_Sp11D05"#"L1_Sp11D01"#"WM_Sp11D05"## specifying the domain-wise DEGs and to protect terms
# -------------------------------
# Loop through domains
# -------------------------------
for (dom in domains) { ## specifying the domain-wise DEGs and terms to protect terms

    message("Processing domain: ", dom)

    # Identify domain-specific columns to protect
    #    group interaction with expr_chrM_ratio
    mod_inter <- model.matrix(
        ~ 0 + group + group:expr_chrM_ratio + sample_processing+ nspots+age+RIN,
        data = pd
    )
    colnames(mod_inter) <- make.names(colnames(mod_inter)) # ensure valid names

    # Columns corresponding to this domain
    dom_clean <- gsub("_", ".", dom)  # replace _ with . for matching
    domain_cols <- grep(paste0("\\.", dom_clean, "(\\.|:|$)"), colnames(mod_inter), value = TRUE)
    #expr_col <- "expr_chrM_ratio"
    #domain_cols <- unique(c(domain_cols, expr_col))

    # Reorder: domain-specific terms at the front, other covariates at the end
    other_cols <- setdiff(colnames(mod_inter), domain_cols)
    desired_order <- c(domain_cols, other_cols)
    mod_inter <- mod_inter[, desired_order]

    P_inter <- length(domain_cols)  # protect only domain-specific terms

    # Residualize expression
    y_clean <- cleaningY(gexprs, mod_inter, P = P_inter)

    # Read DEGs for this domain
    deg_file <- here(data_dir_DEGs, "interaction_with_MTratio", paste0("DEGs_", dom, "_FDR05.csv"))
    if (!file.exists(deg_file)) {
        message("No DEGs file for domain ", dom, ", skipping")
        next
    }
    deg_model <- read.csv(deg_file, stringsAsFactors = FALSE)
    # deg_model$Regulation <- ifelse(deg_model$logFC > 0, "Upregulated",
    #                                ifelse(deg_model$logFC < 0, "Downregulated", "no_change")) #added in csv

    # Prepare plotting folder
    plot_path <- here(plot_dir, "interaction_with_MTratio")
    if (!dir.exists(plot_path)) dir.create(plot_path, recursive = TRUE)
    pdf(file.path(plot_path, paste0("DEG_", dom, "_FDR0.05.pdf")), width = 6, height = 4)

    # Loop through DEGs and plot
    for (i in seq_len(nrow(deg_model))) {
        gene_name <- trimws(deg_model$gene_name[i])
        regulation <- trimws(deg_model$Regulation[i])

        gene_id <- which(rowData(pb_data)$gene_name == gene_name)
        if (length(gene_id) == 0) {
            message("Gene not found: ", dQuote(gene_name))
            next
        }

        # Extract residualized expression
        gene_expr <- y_clean[gene_id, ]
        pd$gene_expr <- gene_expr
        dom_SpD <- gsub("_", "~", dom) ### will need to fix if L5_4_Sp11D07

        # Construct label for plot (interaction slope for Autism vs Control)
        # fit <- lmFit(y_clean, mod_inter)      # cleaningY gene expression or raw gene expression
        # fit <- eBayes(fit)
        # int_term <- paste0("groupAutism.", dom_clean, ".expr_chrM_ratio")
        # beta3 <- coef(fit)[gene_id, int_term]
        # logFC <- deg_model$logFC[i]
        # p_beta3 <- fit$p.value[gene_id, int_term]
        fit <- lm(gene_expr ~ 0 + group + group:expr_chrM_ratio, data = pd)
        int_term_autism  <- paste0("groupAutism.", dom_SpD, ":expr_chrM_ratio")
        int_term_control <- paste0("groupControl.", dom_SpD, ":expr_chrM_ratio")
        summary_fit <- summary(fit)
        if (all(c(int_term_autism, int_term_control) %in% rownames(summary_fit$coefficients))) {
            slope_autism <- summary_fit$coefficients[int_term_autism, "Estimate"]
            p_autism <- summary_fit$coefficients[int_term_autism, "Pr(>|t|)"]
            slope_control <- summary_fit$coefficients[int_term_control, "Estimate"]
            p_control <- summary_fit$coefficients[int_term_control, "Pr(>|t|)"]
            beta_diff <- slope_autism - slope_control
            label_text <- paste0(
                "Slope diff: ", round(slope_autism-slope_control, 2), "\n",
                "Autism.SpD slope: ", round(slope_autism, 2), " (p=", signif(p_autism, 2), ")\n",
                "Control.SpD slope: ", round(slope_control, 2), " (p=", signif(p_control, 2),")"
                )
        } else {
            beta_diff <- NA
            label_text <- ""
        }

        # Regression plot
        # Identify spots belonging to the domain
        spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD
        
        # Subset pd and y_clean columns
        pd_domain <- pd[spots_in_domain, ]
        gene_expr_domain <- y_clean[gene_id, spots_in_domain]
        
        pd_domain$gene_expr <- gene_expr_domain
        
        # Plot only these points
        p <- ggplot(pd_domain,
            aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
            geom_point(size = 2, alpha = 0.7) +
            geom_smooth(method = "lm",se = TRUE, fullrange = TRUE) +
            scale_color_manual(values = c("Autism" = "#F8766D", "Control" = "#00BFC4")) +
            annotate( "text",x = 0.01,
                y = min(pd_domain$gene_expr, na.rm = TRUE) - 3,
                label = label_text, hjust = 0, size = 2) +
            labs(
                title = paste("Gene:", gene_name, "(", regulation, ") in ", dom_SpD),
                y = "Gene Expression (log2 CPM) - Covariates",
                x = "Mitochondrial Expression Ratio") +
            theme_bw()
        print(p)
    }
    dev.off()

}  # end domain loop

###############################################
#######  LR Dx*SpD+expr_chrM_ratio model ######
###############################################
dom <- "L6_Sp11D10" #"WM_Sp11D05", "WM_Sp11D03" "L1_Sp11D04" "L1_Sp11D08" "L2_Sp11D09" "L5_4_Sp11D07" "L5_Sp11D06"
mod_no_inter <- model.matrix(
    ~ 0 + group + expr_chrM_ratio + sample_processing + nspots+age+RIN,
    data = pd
)
colnames(mod_no_inter)
# Columns corresponding to this domain
dom_clean <- gsub("_", ".", dom)  # replace _ with . for matching
domain_cols <- grep(paste0("\\.", dom_clean), colnames(mod_no_inter), value = TRUE)
# expr_col <- "expr_chrM_ratio"
# domain_cols <- unique(c(domain_cols, expr_col)) ## we're looking at differences in the dx.SpD

# Reorder: domain-specific terms at the front, other covariates at the end
other_cols <- setdiff(colnames(mod_no_inter), domain_cols)
desired_order <- c(domain_cols, other_cols)
mod_no_inter <- mod_no_inter[, desired_order]

P_no_inter <- length(domain_cols)
y_clean_no_inter <- cleaningY(gexprs, mod_no_inter, P = P_no_inter)

#dir.create(here(plot_dir, "no_interaction_with_MTratio"))
plot_no_inter <- here(plot_dir, "no_interaction_with_MTratio")
if (!dir.exists(plot_no_inter)) dir.create(plot_no_inter, recursive = TRUE)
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
    stat_res <- compare_means(gene_expr ~ group, data = pd, method = "t.test")
    # Identify spots belonging to the domain
    dom_SpD <- gsub("_", "~", dom)  # domain name conversion if needed
    spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD
    
    # Subset metadata and gene expression
    pd_domain <- pd[spots_in_domain, ]
    gene_expr_domain <- y_clean_no_inter[gene_id, spots_in_domain]
    pd_domain$gene_expr <- gene_expr_domain
    # Create plot with p-value and t-stat
    p <- ggplot(pd_domain, aes(x = diagnosis, y = gene_expr)) +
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


###############################################
#######  LR Dx*SpD only model ######
###############################################
dom <- "L6_Sp11D10" #L6_Sp11D10 L1_Sp11D04 L1_Sp11D08 L2_Sp11D09 L5_4_Sp11D07 L5_Sp11D06 L6_Sp11D10
mod_no_inter <- model.matrix(
    ~ 0 + group + sample_processing + nspots+age+RIN,
    data = pd
)
colnames(mod_no_inter)
# Columns corresponding to this domain
dom_clean <- gsub("_", ".", dom)  # replace _ with . for matching
domain_cols <- grep(paste0("\\.", dom_clean), colnames(mod_no_inter), value = TRUE)
# expr_col <- "expr_chrM_ratio"
# domain_cols <- unique(c(domain_cols, expr_col)) ## we're looking at differences in the dx.SpD

# Reorder: domain-specific terms at the front, other covariates at the end
other_cols <- setdiff(colnames(mod_no_inter), domain_cols)
desired_order <- c(domain_cols, other_cols)
mod_no_inter <- mod_no_inter[, desired_order]

P_no_inter <- length(domain_cols)
y_clean_no_inter <- cleaningY(gexprs, mod_no_inter, P = P_no_inter)

#dir.create(here(plot_dir, "dx_spd_only"))
plot_no_inter <- here(plot_dir, "dx_spd_only")
if (!dir.exists(plot_no_inter)) dir.create(plot_no_inter, recursive = TRUE)
# read the DEGs csv 5% FDR

deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"dx_spd_only", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)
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
    #pd$expr_chrM_ratio <- mod_no_inter[, "expr_chrM_ratio"]
    pd$diagnosis <- as.factor(pd$diagnosis)
    
    # Compute stats
    stat_res <- compare_means(gene_expr ~ group, data = pd, method = "t.test")
    # Identify spots belonging to the domain
    dom_SpD <- gsub("_", "~", dom)  # domain name conversion if needed
    spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD
    
    # Subset metadata and gene expression
    pd_domain <- pd[spots_in_domain, ]
    gene_expr_domain <- y_clean_no_inter[gene_id, spots_in_domain]
    pd_domain$gene_expr <- gene_expr_domain
    # Create plot with p-value and t-stat
    p <- ggplot(pd_domain, aes(x = diagnosis, y = gene_expr)) +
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
