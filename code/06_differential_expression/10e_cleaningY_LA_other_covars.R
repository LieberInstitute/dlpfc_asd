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
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
plot_dir <- here("plots", "06_differential_expression", "10b_cleaningY_LA", "post_drop", "blockby-sample_id_other_covars")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# Define domains to analyze
# domains_to_analyze <- c("L3~Sp11D11", "L4~Sp11D02", "L5_4~Sp11D07")

# # --- Get command-line argument from SLURM ---
# args <- commandArgs(trailingOnly = TRUE)
# dom <- args[1]  # Domain comes from SLURM array job
# cat("Processing domain:", dom, "\n")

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
#pd$group <- interaction(pd$diagnosis, pd$BayesSpace)
# Domains
domains <- unique(pd$BayesSpace)



# -------------------------------
# Loop through domains
# -------------------------------
mod_inter <- model.matrix(~ 0 + diagnosis*expr_chrM_ratio + BayesSpace + sample_processing, data = pd)
#colnames(mod_inter) <- make.names(colnames(mod_inter)) # ensure valid names

# Columns to protect
protect_cols <- c("diagnosisControl",
                   "diagnosisAutism",
                   "expr_chrM_ratio",
                   "diagnosisAutism:expr_chrM_ratio")
#expr_col <- "expr_chrM_ratio"
#domain_cols <- unique(c(domain_cols, expr_col))

# Reorder: domain-specific terms at the front, other covariates at the end
other_cols <- setdiff(colnames(mod_inter), protect_cols)
desired_order <- c(protect_cols, other_cols)
mod_inter <- mod_inter[, desired_order]

P_inter <- length(protect_cols)  # protect only domain-specific terms

# Residualize expression
y_clean <- cleaningY(gexprs, mod_inter, P = P_inter)


# Read DEGs for this domain
deg_file <- here(data_dir_DEGs, "i_DE_interaction_chrM_slope_FDR0.05.csv")
deg_model <- read.csv(deg_file, stringsAsFactors = FALSE)
    # deg_model$Regulation <- ifelse(deg_model$logFC > 0, "Upregulated",
    #                                ifelse(deg_model$logFC < 0, "Downregulated", "no_change")) #added in csv

# Prepare plotting folder
plot_path <- here(plot_dir, "interaction_with_MTratio")
#dir.create(here(plot_dir, "interaction_with_MTratio"))
if (!dir.exists(plot_path)) dir.create(plot_path, recursive = TRUE)

library("Polychrome")
n_samples <- length(unique(pd$sample_id))
sample_cols <- createPalette(n_samples, seedcolors = c("#F8766D", "#00BFC4"))
names(sample_cols) <- levels(factor(pd$sample_id))

pdf(file.path(plot_path, paste0("colored_sample_DEG_interaction_chrM_slope_FDR0.05.pdf")), width = 6, height = 4)

# Loop through DEGs
for (i in seq_len(nrow(deg_model))) {
    gene_name <- trimws(deg_model$gene_name[i])
    regulation <- trimws(deg_model$Regulation[i])

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    # Extract gene expression
    gene_expr <- y_clean[gene_id, ]

    # Add to metadata
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod_inter[, "expr_chrM_ratio"]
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
    p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr)) +
        
        ## Points: colored by sample_id
        geom_point(aes(color = sample_id, shape = diagnosis),
            size = 2,
            alpha = 0.8) +
        
        ## Lines: colored by diagnosis
        geom_smooth(
            aes(color = diagnosis, group = diagnosis),
            method = "lm",
            se = TRUE,
            fullrange = TRUE,
            linewidth = 1
        ) +
        
        ## Sample colors (16 distinct, no repeats)
        scale_color_manual(
            values = c(
                sample_cols,
                Autism = "#F8766D",
                Control = "#00BFC4"
            ),
            breaks = c("Autism", "Control"),
            # legend only for diagnosis
            guide = guide_legend(override.aes = list(shape = 15))
        ) +
        
        ## Shape by diagnosis
        scale_shape_manual(values = c("Control" = 16, "Autism" = 17)) +
        
        scale_x_continuous(limits = c(0, max_x)) +
        geom_vline(xintercept = 0,
            linetype = "dashed",
            color = "gray30") +
        
        annotate(
            "text",
            x = 0.01,
            y = min(pd$gene_expr, na.rm = TRUE) - 4,
            label = label_text,
            hjust = 0,
            size = 3
        ) +
        
        labs(
            title = paste("Gene:", gene_name, "(", regulation, ": Slope Difference)"),
            y = "Gene Expression (log2 CPM)\n- Covariates",
            x = "Mitochondrial Expression Ratio",
            color = "Diagnosis",
            shape = "Diagnosis"
        ) +
        
        theme_bw()

    # Print to PDF
    print(p)
}

dev.off()
###############################################
#######  LA Dx +expr_chrM_ratio model ######
###############################################
n_spd <- length(unique(pd$BayesSpace))
spd_cols <- Polychrome::palette36.colors(n_spd)
levels_var <- levels(pd$BayesSpace)
# sort levels by the last 2 characters
levels_var_sorted <- levels_var[order(as.numeric(substr(levels_var, nchar(levels_var)-1, nchar(levels_var))))]

names(spd_cols) <- levels_var_sorted#levels(factor(pd$BayesSpace))

mod_no_inter <- model.matrix(
    ~ 0 + diagnosis + expr_chrM_ratio +BayesSpace + sample_processing +nspots+age+RIN,
    data = pd
)
colnames(mod_no_inter)
protect_cols <- c("diagnosisControl", "diagnosisAutism")
# Reorder: domain-specific terms at the front, other covariates at the end
other_cols <- setdiff(colnames(mod_no_inter), protect_cols)
desired_order <- c(protect_cols, other_cols)
mod_no_inter <- mod_no_inter[, desired_order]

P_no_inter <- length(protect_cols)
y_clean_no_inter <- cleaningY(gexprs, mod_no_inter, P = P_no_inter)

#dir.create(here(plot_dir, "no_interaction_with_MTratio"))
plot_no_inter <- here(plot_dir, "no_interaction_with_MTratio")
if (!dir.exists(plot_no_inter)) dir.create(plot_no_inter, recursive = TRUE)
# read the DEGs csv 5% FDR

deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"no_interaction_chrM_slope_FDR0.05.csv"), stringsAsFactors = FALSE)
pd<-as.data.frame(pd)
plot_path_no_inter <- file.path(plot_no_inter, "color_by_SpD_chrM_slope_FDR0.05.pdf")
pdf(plot_path_no_inter, width = 6, height = 4)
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
        geom_boxplot(aes(group = diagnosis), outlier.shape = NA) +
        geom_jitter(
            aes(color = BayesSpace),
            width = 0.2,
            height = 0,
            size = 1.2#,
            #alpha = 0.6
        ) +
        scale_color_manual(values = spd_cols) +
        stat_compare_means(method = "t.test", label = "p.format", aes(label = paste0(
            "p = ", ..p.format.., "\nt = ", round(..statistic.., 2)
        ))) +
        labs(
            title = paste("Gene", gene_name),
            y = "Gene Expression (log2 CPM) - Covariates",
            x = "Diagnosis",
            color = "Layer~Sp11D"
        ) +
        theme_bw()
    
    p <- p+guides(
        color = guide_legend(
            ncol = 2,
            byrow = TRUE,
            title.theme = element_text(size = 6),
            label.theme = element_text(size = 6)
        )
    ) +
    theme(
        legend.key.height = unit(0.2, "cm"),
        legend.key.width  = unit(0.35, "cm")
    ) #theme(legend.title = element_text(size = 6),
        #legend.text = element_text(size = 6))
    # Print to PDF
    print(p)
}

dev.off()   



###############################################
#######  LA Dx only model ######
###############################################

mod_no_inter <- model.matrix(
    ~ 0 + diagnosis +BayesSpace + sample_processing +nspots+age+RIN,
    data = pd
)
colnames(mod_no_inter)


# Reorder
# Columns to protect
protect_cols <- c("diagnosisControl", "diagnosisAutism")

    # Reorder: domain-specific terms at the front, other covariates at the end
    other_cols <- setdiff(colnames(mod_no_inter), protect_cols)
    desired_order <- c(protect_cols, other_cols)
mod_no_inter <- mod_no_inter[, desired_order]

P_no_inter <- length(protect_cols)
y_clean_no_inter <- cleaningY(gexprs, mod_no_inter, P = P_no_inter)

#dir.create(here(plot_dir, "dx_only"))
plot_no_inter <- here(plot_dir, "dx_only")
if (!dir.exists(plot_no_inter)) dir.create(plot_no_inter, recursive = TRUE)
# read the DEGs csv 5% FDR

deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)
pd<-as.data.frame(pd)
plot_path_no_inter <- file.path(plot_no_inter, "color_by_SpD_FDR0.05.pdf")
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
    stat_res <- compare_means(gene_expr ~ diagnosis, data = pd, method = "t.test")

 
    # Create plot with p-value and t-stat
    p <- ggplot(pd, aes(x = diagnosis, y = gene_expr)) +
        geom_boxplot(aes(group = diagnosis), outlier.shape = NA) +
        geom_jitter(
            aes(color = BayesSpace),
            width = 0.2,
            height = 0,
            size = 1.2#,
            #alpha = 0.6
        ) +
        scale_color_manual(values = spd_cols) +
        stat_compare_means(method = "t.test", label = "p.format", aes(label = paste0(
            "p = ", ..p.format.., "\nt = ", round(..statistic.., 2)
        ))) +
        labs(
            title = paste("Gene", gene_name),
            y = "Gene Expression (log2 CPM) - Covariates",
            x = "Diagnosis",
            color = "Layer~Sp11D"
        ) +
        theme_bw()
    
    p <- p+guides(
        color = guide_legend(
            ncol = 2,
            byrow = TRUE,
            title.theme = element_text(size = 6),
            label.theme = element_text(size = 6)
        )
    ) +
    theme(
        legend.key.height = unit(0.2, "cm"),
        legend.key.width  = unit(0.35, "cm")
    ) #theme(legend.title = element_text(size = 6),
        #legend.text = element_text(size = 6))
    # Print to PDF
    print(p)
}

dev.off()   







# # Identify domain-specific columns to protect
# #    group interaction with expr_chrM_ratio
# mod_inter <- model.matrix(~ 0 + diagnosis*expr_chrM_ratio + BayesSpace + sample_processing, data = pd)
# #colnames(mod_inter) <- make.names(colnames(mod_inter)) # ensure valid names
# 
# # Columns to protect
# protect_cols <- c("diagnosisControl",
#                    "diagnosisAutism",
#                    "expr_chrM_ratio",
#                    "diagnosisAutism:expr_chrM_ratio")
# #expr_col <- "expr_chrM_ratio"
# #domain_cols <- unique(c(domain_cols, expr_col))
# 
# # Reorder: domain-specific terms at the front, other covariates at the end
# other_cols <- setdiff(colnames(mod_inter), protect_cols)
# desired_order <- c(protect_cols, other_cols)
# mod_inter <- mod_inter[, desired_order]
# 
# P_inter <- length(protect_cols)  # protect only domain-specific terms
# 
# # Residualize expression
# y_clean <- cleaningY(gexprs, mod_inter, P = P_inter)
# 
# 
# 
# 
# # Read DEGs for this domain
# deg_file <- here(data_dir_DEGs, "i_DE_interaction_chrM_slope_FDR0.05.csv")
# deg_model <- read.csv(deg_file, stringsAsFactors = FALSE)
#     # deg_model$Regulation <- ifelse(deg_model$logFC > 0, "Upregulated",
#     #                                ifelse(deg_model$logFC < 0, "Downregulated", "no_change")) #added in csv
# 
# # Prepare plotting folder
# plot_path <- here(plot_dir, "interaction_with_MTratio")
# if (!dir.exists(plot_path)) dir.create(plot_path, recursive = TRUE)
# pdf(file.path(plot_path, paste0("DEG_interaction_chrM_slope_FDR0.05.pdf")), width = 6, height = 4)
# 
# # Loop through DEGs
# for (i in seq_len(nrow(deg_model))) {
#     gene_name <- trimws(deg_model$gene_name[i])
#     regulation <- trimws(deg_model$Regulation[i])
# 
#     gene_id <- which(rowData(pb_data)$gene_name == gene_name)
#     if (length(gene_id) == 0) {
#         message("Gene not found: ", dQuote(gene_name))
#         next
#     }
# 
#     # Extract gene expression
#     gene_expr <- y_clean[gene_id, ]
# 
#     # Add to metadata
#     pd$gene_expr <- gene_expr
#     pd$expr_chrM_ratio <- mod_inter[, "expr_chrM_ratio"]
#     pd$diagnosis <- as.factor(pd$diagnosis)
# 
#     # Fit model
#     fit_gene <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
#     summary_fit <- summary(fit_gene)
# 
#     # Extract coefficients and p-values
#     beta1 <- summary_fit$coefficients["diagnosisAutism", "Estimate"]
#     p_beta1 <- summary_fit$coefficients["diagnosisAutism", "Pr(>|t|)"]
#     t_beta1 <- summary_fit$coefficients["diagnosisAutism", "t value"]
#     beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "Estimate"]
#     p_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "Pr(>|t|)"]
#     t_beta3 <- summary_fit$coefficients["diagnosisAutism:expr_chrM_ratio", "t value"]
# 
#   # Label text
#     label_text <- paste0(
#         "intercept: ", round(beta1, 2),
#         ", p_val = ", signif(p_beta1, 2),
#         ", t = ", signif(t_beta1, 2),"\n",
#         "slope diff: ", round(beta3, 2),
#         ", p_val = ", signif(p_beta3, 2),
#         ", t = ", signif(t_beta3, 2)
#     )
# 
#     max_x <- max(pd$expr_chrM_ratio, na.rm = TRUE)
# 
#   # Create plot
#     p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
#         scale_color_manual(values = c("Autism" = "#F8766D", "Control" = "#00BFC4")) +
#         geom_point(size = 2, alpha = 0.7) +
#         geom_smooth(method = "lm", se = TRUE, fullrange = TRUE) +  # extend lines across plot
#         scale_x_continuous(limits = c(0, max_x)) +
#         geom_vline(xintercept = 0, linetype = "dashed", color = "gray30") +
#         annotate(
#             "text",
#             x = 0.01,
#             y = min(pd$gene_expr, na.rm = TRUE) - 4,
#             label = label_text,
#             hjust = 0,
#             size = 3
#         )+
#         labs( ##add Slope Difference for model6, Intercept for model4
#             title = paste("Gene:", gene_name, "(",regulation,": Slope Difference)"),
#             y = "Gene Expression (log2 CPM) \n - Covariates",
#             x = "Mitochondrial Expression Ratio"
#         ) +
#         theme_bw()
# 
#     # Print to PDF
#     print(p)
# }
# 
# dev.off()



#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
