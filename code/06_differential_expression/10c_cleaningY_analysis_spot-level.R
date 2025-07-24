## script for ananlysis expr_chrM vs expr_chrM_ratio spot-level results

library("SummarizedExperiment")
library("tidyverse")
library("jaffelab")
library("edgeR")
library("ggplot2")
library("here")
library("sessioninfo")

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "test_probeset")
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
out_dir <- here("processed-data", "06_differential_expression", "10_cleaningY", "test_probeset")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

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

#######################################
###########      model4     ###########
#######################################
genes_model4 <- deg_model4$gene_name
pd$expr_chrM <- pb_domain$expr_chrM
pd$expr_chrM_ratio <- pb_domain$expr_chrM_ratio
pval_chrM <- c()
pval_chrMratio <- c()

# prep results table
results <- data.frame(
    gene = character(),
    logFC_chrM = numeric(),
    logFC_chrMratio = numeric(),
    stringsAsFactors = FALSE
)

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

for (i in seq_len(nrow(deg_model4))) {
    gene_name <- trimws(deg_model4$gene_name[i])

    gene_id <- which(rowData(pb_domain)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    gene_expr <- y_clean[gene_id, ]
    pd$gene_expr <- gene_expr
    pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))

    # Model with expr_chrM
    fit_chrM <- lm(gene_expr ~ diagnosis * expr_chrM, data = pd)
    beta_chrM <- coef(summary(fit_chrM))["diagnosisAutism", "Estimate"]
    coef_chrM <- summary(fit_chrM)$coefficients
    p_chrM <- coef_chrM["diagnosisAutism", "Pr(>|t|)"]
    pval_chrM <- c(pval_chrM, p_chrM)

    # Model with expr_chrM_ratio
    fit_chrMratio <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
    beta_chrMratio <- coef(summary(fit_chrMratio))["diagnosisAutism", "Estimate"]
    coef_ratio <- summary(fit_chrMratio)$coefficients
    p_ratio <- coef_ratio["diagnosisAutism", "Pr(>|t|)"]
    pval_chrMratio <- c(pval_chrMratio, p_ratio)

    results <- rbind(
        results,
        data.frame(
            gene = gene_name,
            logFC_chrM = beta_chrM,
            logFC_chrMratio = beta_chrMratio
        )
    )
}

# Logical vector for significance
sig_chrM <- pval_chrM < 0.05
sig_ratio <- pval_chrMratio < 0.05
pval_sig_table <- table(expr_chrM = sig_chrM, expr_chrM_ratio = sig_ratio)
print("2x2 Table: p < 0.05 comparison of interaction terms")
print(pval_sig_table)


# Convert to signs
results$sign_chrM <- ifelse(results$logFC_chrM > 0, "+", "-")
results$sign_chrMratio <- ifelse(results$logFC_chrMratio > 0, "+", "-")
table_model4 <- table(expr_chrM = results$sign_chrM, expr_chrM_ratio = results$sign_chrMratio)

cat("2x2 table comparing diagnosis effect sign (model4) with expr_chrM vs expr_chrM_ratio:\n")
print(table_model4)

########################################
####### write to the txt file ##########
########################################
output_file <- "model4_combined_2x2_gene_results.txt"
con <- file(output_file, open = "wt")

write_block <- function(df, group_name) {
  writeLines(paste0("\n### Group: ", group_name, " ###\n"), con)

  if (nrow(df) == 0) {
    writeLines("No genes in this category.\n", con)
  } else {
    # Write the table with tab delimiter, no row names
    write.table(df, con, sep = "\t", row.names = FALSE, quote = FALSE)
    writeLines("\n", con)
  }
}

# Select columns
cols_to_keep <- c("gene", "logFC_chrM", "logFC_chrMratio", "pval_chrM", "pval_chrMratio")

# Subset and add group column for reporting (no group column in final output)
negative_chrM_positive_ratio_report <- negative_chrM_positive_ratio[, cols_to_keep, drop = FALSE]
positive_chrM_negative_ratio_report <- positive_chrM_negative_ratio[, cols_to_keep, drop = FALSE]
chrM_TRUE_chrMratio_FALSE_report <- chrM_TRUE_chrMratio_FALSE[, cols_to_keep, drop = FALSE]
chrM_FALSE_chrMratio_TRUE_report <- chrM_FALSE_chrMratio_TRUE[, cols_to_keep, drop = FALSE]

write_block(negative_chrM_positive_ratio_report, "neg_chrM_pos_ratio")
write_block(positive_chrM_negative_ratio_report, "pos_chrM_neg_ratio")
write_block(chrM_TRUE_chrMratio_FALSE_report, "sig_chrM_only")
write_block(chrM_FALSE_chrMratio_TRUE_report, "sig_ratio_only")

close(con)


#######################################
###########      model6     ###########
#######################################
genes_model6 <- deg_model6$gene_name
pd$expr_chrM <- pb_domain$expr_chrM
pd$expr_chrM_ratio <- pb_domain$expr_chrM_ratio
pval_chrM <- c()
pval_chrMratio <- c()

# prep results table
results <- data.frame(
    gene = character(),
    logFC_chrM = numeric(),
    logFC_chrMratio = numeric(),
    stringsAsFactors = FALSE
)

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

for (i in seq_len(nrow(deg_model6))) {
    gene_name <- trimws(deg_model6$gene_name[i])

    gene_id <- which(rowData(pb_domain)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    gene_expr <- y_clean[gene_id, ]
    pd$gene_expr <- gene_expr
    pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))

    # Model with expr_chrM
    fit_chrM <- lm(gene_expr ~ diagnosis * expr_chrM, data = pd)
    beta_chrM <- coef(summary(fit_chrM))["diagnosisAutism:expr_chrM", "Estimate"]
    coef_chrM <- summary(fit_chrM)$coefficients
    p_chrM <- coef_chrM["diagnosisAutism:expr_chrM", "Pr(>|t|)"]
    pval_chrM <- c(pval_chrM, p_chrM)

    # Model with expr_chrM_ratio
    fit_chrMratio <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
    beta_chrMratio <- coef(summary(fit_chrMratio))["diagnosisAutism:expr_chrM_ratio", "Estimate"]
    coef_ratio <- summary(fit_chrMratio)$coefficients
    p_ratio <- coef_ratio["diagnosisAutism:expr_chrM_ratio", "Pr(>|t|)"]
    pval_chrMratio <- c(pval_chrMratio, p_ratio)

    results <- rbind(
        results,
        data.frame(
            gene = gene_name,
            logFC_chrM = beta_chrM,
            logFC_chrMratio = beta_chrMratio
        )
    )
}

# Logical vector for significance
sig_chrM <- pval_chrM < 0.05
sig_ratio <- pval_chrMratio < 0.05
pval_sig_table <- table(expr_chrM = sig_chrM, expr_chrM_ratio = sig_ratio)
print("2x2 Table: p < 0.05 comparison of interaction terms")
print(pval_sig_table)
results$pval_chrM <- pval_chrM
results$pval_chrMratio <- pval_chrMratio

# Convert to signs
results$sign_chrM <- ifelse(results$logFC_chrM > 0, "+", "-")
results$sign_chrMratio <- ifelse(results$logFC_chrMratio > 0, "+", "-")
table_model6 <- table(expr_chrM = results$sign_chrM, expr_chrM_ratio = results$sign_chrMratio)

cat("2x2 table comparing beta3 for model6 (diagnosisAutism:expr_chrM vs diagnosisAutism:expr_chrM_ratio):\n")
print(table_model6)

negative_chrM_positive_ratio <- results[results$sign_chrM == "-" & results$sign_chrMratio == "+", ]
positive_chrM_negative_ratio <- results[results$sign_chrM == "+" & results$sign_chrMratio == "-", ]

chrM_TRUE_chrMratio_FALSE <- results[results$pval_chrM < 0.05 & results$pval_chrMratio >= 0.05, ]
chrM_FALSE_chrMratio_TRUE <- results[results$pval_chrM >= 0.05 & results$pval_chrMratio < 0.05, ]
# chrM_TRUE_chrMratio_FALSE <- results[(pval_chrM < 0.05) & (pval_chrMratio >= 0.05), ]
# chrM_FALSE_chrMratio_TRUE <- results[(pval_chrM >= 0.05) & (pval_chrMratio < 0.05), ]

########################################
####### write to the txt file ##########
########################################
output_file <- "model6_combined_2x2_gene_results.txt"
con <- file(output_file, open = "wt")

write_block <- function(df, group_name) {
  writeLines(paste0("\n### Group: ", group_name, " ###\n"), con)

  if (nrow(df) == 0) {
    writeLines("No genes in this category.\n", con)
  } else {
    # Write the table with tab delimiter, no row names
    write.table(df, con, sep = "\t", row.names = FALSE, quote = FALSE)
    writeLines("\n", con)
  }
}

# Select columns
cols_to_keep <- c("gene", "logFC_chrM", "logFC_chrMratio", "pval_chrM", "pval_chrMratio")

# Subset and add group column for reporting (no group column in final output)
negative_chrM_positive_ratio_report <- negative_chrM_positive_ratio[, cols_to_keep, drop = FALSE]
positive_chrM_negative_ratio_report <- positive_chrM_negative_ratio[, cols_to_keep, drop = FALSE]
chrM_TRUE_chrMratio_FALSE_report <- chrM_TRUE_chrMratio_FALSE[, cols_to_keep, drop = FALSE]
chrM_FALSE_chrMratio_TRUE_report <- chrM_FALSE_chrMratio_TRUE[, cols_to_keep, drop = FALSE]

write_block(negative_chrM_positive_ratio_report, "neg_chrM_pos_ratio")
write_block(positive_chrM_negative_ratio_report, "pos_chrM_neg_ratio")
write_block(chrM_TRUE_chrMratio_FALSE_report, "sig_chrM_only")
write_block(chrM_FALSE_chrMratio_TRUE_report, "sig_ratio_only")

close(con)


#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
