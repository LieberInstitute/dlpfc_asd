##################################################
################    vmf models      ###############
##################################################
dom = "L5_4~Sp11D07"#"L3~Sp11D11" "L5_4~Sp11D07" "L4~Sp11D02"
    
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

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)


beta3_pvals <- numeric(nrow(deg_model))

for (i in seq_len(nrow(deg_model))) {
    gene_name <- trimws(deg_model$gene_name[i])
    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    gene_expr <- y_clean[gene_id, ]
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod[, "expr_chrM_ratio"]
    pd$diagnosis <- factor(pd$diagnosis)

    fit_gene <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
    sm <- summary(fit_gene)

    beta3_pvals[i] <-
        sm$coefficients["diagnosisAutism:expr_chrM_ratio", "Pr(>|t|)"]
}

## summary
n_sig  <- sum(beta3_pvals < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / sum(!is.na(beta3_pvals))
sum(!is.na(beta3_pvals))
n_sig
pct_sig



##################################################
################    LA models      ###############
##################################################
#Finding sig pval from regression plots for models with formula: ~ Dx * expr_chrM_ratio + sample_processing + nspots+ age + RIN
## applies to voomLmFit and LA models (with and w/o nspots+age+RIN)
beta3_pvals <- numeric(nrow(deg_model))

for (i in seq_len(nrow(deg_model))) {
    gene_name <- trimws(deg_model$gene_name[i])
    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    gene_expr <- y_clean[gene_id, ]
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod_inter[, "expr_chrM_ratio"]
    pd$diagnosis <- factor(pd$diagnosis)

    fit_gene <- lm(gene_expr ~ diagnosis * expr_chrM_ratio, data = pd)
    sm <- summary(fit_gene)

    beta3_pvals[i] <-
        sm$coefficients["diagnosisAutism:expr_chrM_ratio", "Pr(>|t|)"]
}

## summary
n_sig  <- sum(beta3_pvals < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / sum(!is.na(beta3_pvals))

pct_sig


###########################################
#~ Dx + expr_chrM_ratio + sample_processing + nspots+ age + RIN
pvals_no_inter <- numeric(nrow(deg_model_no_inter))

for (i in seq_len(nrow(deg_model_no_inter))) {

    gene_name <- trimws(deg_model_no_inter$gene_name[i])
    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    # extract expression
    gene_expr <- y_clean_no_inter[gene_id, ]

    # metadata (same as plots)
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod_no_inter[, "expr_chrM_ratio"]
    pd$diagnosis <- factor(pd$diagnosis)

    # same test as stat_compare_means(method = "t.test")
    tt <- t.test(gene_expr ~ diagnosis, data = pd)

    pvals_no_inter[i] <- tt$p.value
}

n_total <- sum(!is.na(pvals_no_inter))
n_sig   <- sum(pvals_no_inter < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / n_total

######################################################
#~ Dx + sample_processing + nspots+ age + RIN
pvals_no_inter <- numeric(nrow(deg_model_no_inter))

for (i in seq_len(nrow(deg_model_no_inter))) {

    gene_name <- trimws(deg_model_no_inter$gene_name[i])
    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    # extract expression
    gene_expr <- y_clean_no_inter[gene_id, ]

    # metadata (same as plots)
    pd$gene_expr <- gene_expr
   # pd$expr_chrM_ratio <- mod_no_inter[, "expr_chrM_ratio"]
    pd$diagnosis <- factor(pd$diagnosis)

    # same test as stat_compare_means(method = "t.test")
    tt <- t.test(gene_expr ~ diagnosis, data = pd)

    pvals_no_inter[i] <- tt$p.value
}

n_total <- sum(!is.na(pvals_no_inter))
n_sig   <- sum(pvals_no_inter < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / n_total



#####################
