data_dir_DEGs <- here("processed-data", "06_differential_expression", "03f_layer_restricted","final_dataset")

dom="L6_Sp11D10"#"L1_Sp11D01"
    #    group -dx only
mod_no_inter <- model.matrix(
    ~ 0 + group + sample_processing,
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
deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"dx_spd_only", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)


pvals_domain <- numeric(nrow(deg_model_no_inter))

for (i in seq_len(nrow(deg_model_no_inter))) {

    gene_name <- trimws(deg_model_no_inter$gene_name[i])

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    ## identify spots in THIS domain
    dom_SpD <- gsub("_", "~", dom) #"L5_4~Sp11D07"
    spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD

    ## subset expression + metadata (same as plots)
    gene_expr_domain <- y_clean_no_inter[gene_id, spots_in_domain]

    pd_domain <- pd[spots_in_domain, ]
    pd_domain$gene_expr <- gene_expr_domain
    pd_domain$diagnosis <- factor(pd_domain$diagnosis)

    ## same test as stat_compare_means(method = "t.test")
    tt <- t.test(gene_expr ~ diagnosis, data = pd_domain)

    pvals_domain[i] <- tt$p.value
}

n_total <- sum(!is.na(pvals_domain))
n_sig   <- sum(pvals_domain < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / n_total
n_total
pct_sig

###    group -no interaction with expr_chrM_ratio
dom="WM_Sp11D03"#"L1_Sp11D01"#,
    #    group -no interaction with expr_chrM_ratio
mod_no_inter <- model.matrix(
    ~ 0 + group + expr_chrM_ratio + sample_processing,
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
deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"no_interaction_with_MTratio", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)


pvals_domain <- numeric(nrow(deg_model_no_inter))

for (i in seq_len(nrow(deg_model_no_inter))) {

    gene_name <- trimws(deg_model_no_inter$gene_name[i])

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    ## identify spots in THIS domain
    dom_SpD <- gsub("_", "~", dom) #"L5_4~Sp11D07"
    spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD

    ## subset expression + metadata (same as plots)
    gene_expr_domain <- y_clean_no_inter[gene_id, spots_in_domain]

    pd_domain <- pd[spots_in_domain, ]
    pd_domain$gene_expr <- gene_expr_domain
    pd_domain$diagnosis <- factor(pd_domain$diagnosis)

    ## same test as stat_compare_means(method = "t.test")
    tt <- t.test(gene_expr ~ diagnosis, data = pd_domain)

    pvals_domain[i] <- tt$p.value
}

n_total <- sum(!is.na(pvals_domain))
n_sig   <- sum(pvals_domain < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / n_total
n_total
pct_sig




###########################################################
##########   LR models with nspots+age+RIN   ##############
###########################################################
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03f_layer_restricted","final_dataset","blockby-sample_id_other_covars")

dom="WM_Sp11D05"#"L1_Sp11D01"#"WM_Sp11D03", "WM_Sp11D05","L1_Sp11D08"
    #    group -no interaction with expr_chrM_ratio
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
deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"dx_spd_only", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)


pvals_domain <- numeric(nrow(deg_model_no_inter))

for (i in seq_len(nrow(deg_model_no_inter))) {

    gene_name <- trimws(deg_model_no_inter$gene_name[i])

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    ## identify spots in THIS domain
    dom_SpD <- gsub("_", "~", dom) #"L5_4~Sp11D07"
    spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD

    ## subset expression + metadata (same as plots)
    gene_expr_domain <- y_clean_no_inter[gene_id, spots_in_domain]

    pd_domain <- pd[spots_in_domain, ]
    pd_domain$gene_expr <- gene_expr_domain
    pd_domain$diagnosis <- factor(pd_domain$diagnosis)

    ## same test as stat_compare_means(method = "t.test")
    tt <- t.test(gene_expr ~ diagnosis, data = pd_domain)

    pvals_domain[i] <- tt$p.value
}

n_total <- sum(!is.na(pvals_domain))
n_sig   <- sum(pvals_domain < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / n_total
n_total
pct_sig


dom="L6_Sp11D10"#"L1_Sp11D01"#"WM_Sp11D03", "WM_Sp11D05","L1_Sp11D08"
    #    group -no interaction with expr_chrM_ratio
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
deg_model_no_inter <- read.csv(file = here(data_dir_DEGs,"no_interaction_with_MTratio", paste0("DEGs_", dom, "_FDR05.csv")), stringsAsFactors = FALSE)


pvals_domain <- numeric(nrow(deg_model_no_inter))

for (i in seq_len(nrow(deg_model_no_inter))) {

    gene_name <- trimws(deg_model_no_inter$gene_name[i])

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) next

    ## identify spots in THIS domain
    dom_SpD <- gsub("_", "~", dom) #"L5_4~Sp11D07"
    spots_in_domain <- colData(pb_data)$BayesSpace == dom_SpD

    ## subset expression + metadata (same as plots)
    gene_expr_domain <- y_clean_no_inter[gene_id, spots_in_domain]

    pd_domain <- pd[spots_in_domain, ]
    pd_domain$gene_expr <- gene_expr_domain
    pd_domain$diagnosis <- factor(pd_domain$diagnosis)

    ## same test as stat_compare_means(method = "t.test")
    tt <- t.test(gene_expr ~ diagnosis, data = pd_domain)

    pvals_domain[i] <- tt$p.value
}

n_total <- sum(!is.na(pvals_domain))
n_sig   <- sum(pvals_domain < 0.05, na.rm = TRUE)
pct_sig <- 100 * n_sig / n_total
n_total
pct_sig