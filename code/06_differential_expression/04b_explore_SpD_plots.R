library("spatialLIBD")
library("SingleCellExperiment")
library("scater")
library("edgeR")
library("batchelor")
library("here")
library("purrr")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k=11
k_nice <- sprintf("%02d", k)
message("k:", k_nice)

## load spe data
spe_pseudo <-
    readRDS(
        file.path(
            data_dir,
            paste0("final_dataset_summed_k", k_nice, ".rds")
        )
    )

#spe_pseudo <- logNormCounts(spe_pseudo, size.factors = NULL)
assays(spe_pseudo)

logcounts_pseudobulk <- cpm(calcNormFactors(spe_pseudo), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(spe_pseudo)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(spe_pseudo)$counts)
assays(spe_pseudo)$logcounts <- logcounts_pseudobulk

## add lookup table
bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)
#add to colData()
colData(spe_pseudo)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe_pseudo)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])

# Subset pseudobulk object to one domain
spe_pseudo_sub <- spe_pseudo[, spe_pseudo$SpD_11 == "L5/4~Sp11D07"]

options(width = 400)

pca_sub <- prcomp(t(assays(spe_pseudo_sub)$logcounts))
metadata(spe_pseudo_sub)$PCA_var_explained <- jaffelab::getPcaVars(pca_sub)[seq_len(10)]
# Save top 20 PC coordinates
pca_coords <- pca_sub$x[, seq_len(10)]
colnames(pca_coords) <- paste0("PC", sprintf("%02d", seq_len(ncol(pca_coords))))
reducedDims(spe_pseudo_sub) <- list(PCA = pca_coords)

##Make PCA plot
vars <- c(
    "sample_id",
    "sample_processing",
    "RIN",
    "slide",
    "diagnosis",
    "SpD_11",#"BayesSpace",
    "round",
    "nspots",
    "expr_chrM_ratio",
    "age",
    "pmi",
    "sum_umi"
)

library("Polychrome")
colors_bayesSpace <- Polychrome::palette36.colors(28)
names(colors_bayesSpace) <- levels(spe_pseudo$BayesSpace_PCA_Harmony_k11)
# Extract mapping from SpD_21 -> cluster
layer_to_cluster <- lookup$cluster
names(layer_to_cluster) <- lookup$layer_combo  # SpD_11 label -> cluster ID

# Assign colors for SpD_11 using the cluster mapping
colors_spd <- colors_bayesSpace[layer_to_cluster[levels(spe_pseudo$SpD_11)]]

# Name it by SpD_21 levels
names(colors_spd) <- levels(spe_pseudo$SpD_11)

## Plot PCs with different colors
## Each point here is a sample
pdf(file = file.path(plot_dir, paste0("PCA_plot_Sp11D07_PC10.pdf")), width = 10, height = 10)
for (var in vars) {
    p <- plotPCA(
        spe_pseudo_sub,#batch_2,
        #dimred = "multiBatchPCA",
        colour_by = var,
        ncomponents = 10, #2
        point_size = 1, #5,
        label_format = c("%s %02i", " (%i%%)"),
        percentVar = metadata(spe_pseudo_sub)$PCA_var_explained
    )
    if (var == "SpD_11") {
        p <- p + scale_color_manual("SpD_11", values = colors_spd)
    }
    # if (var == "Visium_Reagent") {
    #     p <- p + scale_color_manual("Visium Reagent", values = colors_visium_reagent, aesthetics = "colour")
    # }
    print(p)
}
dev.off()

################################
## PCA EDA across all domains
################################
library("ggplot2")
library("ggpubr")  # for easy correlation display (stat_cor)

# define domains
colData(spe_pseudo)$SpD_11 <- as.character(colData(spe_pseudo)$SpD_11)
colData(spe_pseudo)$SpD_11 <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe_pseudo)$SpD_11)) #to avoid / naming issue
domains <- unique(spe_pseudo$SpD_11)

# Define plot variables
categorical_vars <- c("diagnosis", "sample_processing", "round")
continuous_vars  <- c("RIN", "nspots", "age", "sum_umi", "expr_chrM_ratio")
pcs <- paste0("PC", sprintf("%02d", 1:10))

# Loop through each domain
for (dom in domains) {
    message("Processing domain: ", dom)

    # Subset domain
    spe_pseudo_sub <- spe_pseudo[, spe_pseudo$SpD_11 == dom]
    if (ncol(spe_pseudo_sub) < 3) next

    # Run PCA
    pca_sub <- prcomp(t(assays(spe_pseudo_sub)$logcounts))
    metadata(spe_pseudo_sub)$PCA_var_explained <- jaffelab::getPcaVars(pca_sub)[seq_len(10)]
    pca_coords <- pca_sub$x[, seq_len(10)]
    colnames(pca_coords) <- pcs
    reducedDims(spe_pseudo_sub) <- list(PCA = pca_coords)

    # Combine metadata + PCA
    pca_df <- data.frame(colData(spe_pseudo_sub), reducedDims(spe_pseudo_sub)$PCA)

    # Reshape PCA to long format
    pca_long <- pca_df |>
        pivot_longer(cols = all_of(pcs), names_to = "PC", values_to = "Score")

    # Create domain folder
    dom_dir <- file.path(plot_dir, gsub("[^A-Za-z0-9_]", "_", dom))
    dir.create(dom_dir, showWarnings = FALSE, recursive = TRUE)

    #################################
    # BOX PLOTS for categorical vars
    #################################
    for (var in categorical_vars) {
        if (!var %in% colnames(pca_long)) next

        # Choose test method based on group count
        n_groups <- length(unique(pca_long[[var]]))
        test_method <- ifelse(n_groups == 2, "t.test", "anova")

        p_box <- ggplot(pca_long, aes_string(x = var, y = "Score", fill = var)) +
            geom_boxplot(outlier.shape = 21, alpha = 0.7) +
            stat_compare_means(method = test_method, label = "p.format", size = 3) +
            facet_wrap(~ PC, ncol = 5, scales = "free_y") +
            labs(
                title = paste0(dom, " — PCA vs ", var),
                x = var,
                y = "PC score"
            ) +
            theme_bw(base_size = 12) +
            theme(
                axis.text.x = element_text(angle = 45, hjust = 1),
                strip.background = element_rect(fill = "gray90"),
                plot.title = element_text(size = 14, face = "bold")
            )

        ggsave(
            file.path(dom_dir, paste0("boxplot_", var, "_10PCs_", dom, ".png")),
            plot = p_box,
            width = 14, height = 8, dpi = 300
        )
    }

    ####################################
    # SCATTER PLOTS for continuous vars
    ####################################
    for (var in continuous_vars) {
        if (!var %in% colnames(pca_long)) next

        p_scat <- ggplot(pca_long, aes_string(x = var, y = "Score")) +
            geom_point(size = 2, alpha = 0.6) +
            geom_smooth(method = "lm", color = "red", se = TRUE) +
            stat_cor(
                method = "pearson",
                label.x.npc = 0.05,
                label.y.npc = 0.95,
                size = 3,
                color = "blue"
            ) +
            facet_wrap(~ PC, ncol = 5, scales = "free_y") +
            labs(
                title = paste0(dom, " — PCs vs ", var),
                x = var,
                y = "PC score"
            ) +
            theme_bw(base_size = 12) +
            theme(
                strip.background = element_rect(fill = "gray90"),
                plot.title = element_text(size = 14, face = "bold")
            )

        ggsave(
            file.path(dom_dir, paste0("scatter_", var, "_10PCs_", dom, ".png")),
            plot = p_scat,
            width = 14, height = 8, dpi = 300
        )
    }
}

####################################
# get p-significant and %variance
####################################
# Initialize table to store results
results_list <- list()
var_exp_list <- list()

for (dom in domains) {
    message("Processing domain: ", dom)

    # Subset domain
    spe_sub <- spe_pseudo[, spe_pseudo$SpD_11 == dom]
    if (ncol(spe_sub) < 3) next

    # Run PCA
    pca_sub <- prcomp(t(assays(spe_sub)$logcounts))
    var_exp <- jaffelab::getPcaVars(pca_sub)[seq_len(10)]
    pca_coords <- pca_sub$x[, seq_len(10)]
    colnames(pca_coords) <- pcs
    var_exp_list[[dom]] <- var_exp  # save variance

    # Combine metadata + PCA
    pca_df <- data.frame(colData(spe_sub), pca_coords)

    sig_list <- list()

    # ---- Categorical covariates ----
    for (var in categorical_vars) {
        if (!var %in% colnames(pca_df)) next
        n_groups <- length(unique(pca_df[[var]]))
        test_method <- ifelse(n_groups == 2, "t.test", "anova")
        sig_pcs <- c()

        for (pc in pcs) {
            df_tmp <- pca_df[, c(var, pc)]
            colnames(df_tmp) <- c("covar", "score")

            # Perform test; if it fails, return NA instead of stopping the loop.
            if (test_method == "t.test") {
                res <- try(t.test(score ~ covar, data = df_tmp), silent = TRUE)
                pval <- ifelse(inherits(res, "try-error"), NA, res$p.value)
            } else { # ANOVA- for round covar
                res <- try(aov(score ~ covar, data = df_tmp), silent = TRUE)
                pval <- ifelse(inherits(res, "try-error"), NA, summary(res)[[1]][["Pr(>F)"]][1])
            }

            if (!is.na(pval) & pval < 0.05) {
                sig_pcs <- c(sig_pcs, as.character(as.numeric(gsub("PC", "", pc))))
            }
        }
        sig_list[[var]] <- ifelse(length(sig_pcs) == 0, NA, paste(sig_pcs, collapse = ", "))
    }

    # ---- Continuous covariates ----
    for (var in continuous_vars) {
        if (!var %in% colnames(pca_df)) next
        sig_pcs <- c()

        for (pc in pcs) {
            res <- try(cor.test(pca_df[[pc]], pca_df[[var]], method = "pearson"), silent = TRUE)
            pval <- ifelse(inherits(res, "try-error"), NA, res$p.value)
            if (!is.na(pval) & pval < 0.05) {
                sig_pcs <- c(sig_pcs, as.character(as.numeric(gsub("PC", "", pc))))
            }
        }
        sig_list[[var]] <- ifelse(length(sig_pcs) == 0, NA, paste(sig_pcs, collapse = ", "))
    }

    results_list[[dom]] <- sig_list
}

# ---- Convert results to data.frame ----
results_df <- bind_rows(results_list, .id = "Domain")


# ---- Compute mean PC per covariate using highest ranked (lowest) PC per domain ----
mean_pc <- sapply(results_df[-1], function(x) {
    pcs_split <- strsplit(x, ", ")  # split each domain's PCs
    pcs_num <- lapply(pcs_split, function(p) suppressWarnings(as.numeric(p)))

    # Take only the lowest PC per domain
    pcs_low <- sapply(pcs_num, function(p) if(all(is.na(p))) NA else min(p, na.rm = TRUE))

    mean(pcs_low, na.rm = TRUE)  # average across domains
})

# Format to 4 significant digits and convert to character
mean_pc_df <- cbind(Domain = "Mean_PC", as.data.frame(t(formatC(mean_pc, digits = 4, format = "g"))))
mean_pc_df[] <- lapply(mean_pc_df, as.character)  # make consistent type


# ---- Compute mean % variance explained using highest ranked (lowest) PC per domain ----
var_exp_avg <- sapply(names(results_df)[-1], function(covar) {
    v <- c()
    for (i in seq_len(nrow(results_df))) {
        dom <- results_df$Domain[i]
        pcs_sig <- results_df[[covar]][i]
        if (!is.na(pcs_sig)) {
            pcs_i <- as.numeric(unlist(strsplit(pcs_sig, ", ")))
            pcs_i <- min(pcs_i, na.rm = TRUE)  # take only lowest PC per domain
            v <- c(v, var_exp_list[[dom]][pcs_i])
        }
    }
    mean(v, na.rm = TRUE)
})

# Format to 4 significant digits and convert to character
var_exp_avg_df <- cbind(Domain = "Mean_%Variance", as.data.frame(t(formatC(var_exp_avg, digits = 4, format = "g"))))
var_exp_avg_df[] <- lapply(var_exp_avg_df, as.character)


####### test example###########
# x <- c(1, 1, 1)
# y <- c(1, 1, 1)
# res <- try(t.test(x, y), silent = TRUE)
# class(res)   # "try-error", because t.test cannot compute variance
# inherits(res, "try-error") #TRUE
# pval <- ifelse(inherits(res, "try-error"), NA, res$p.value) #NA




############################################
## test relationship with sample_processing
############################################
# PC01 and PC03 boxplots
for (dom in domains) {
    message("Interaction plot for domain: ", dom)
    spe_sub <- spe_pseudo[, spe_pseudo$SpD_11 == dom]
    if (ncol(spe_sub) < 3) next

    # Run PCA
    pca_sub <- prcomp(t(assays(spe_sub)$logcounts))
    pca_df <- data.frame(colData(spe_sub), pca_sub$x[, 1, drop = FALSE])
    colnames(pca_df)[ncol(pca_df)] <- "PC01"

    # Combined group
    pca_df$group <- with(pca_df, paste0(diagnosis, "_", sample_processing))
    pca_df$group <- factor(pca_df$group) ## make factor
    # Reorder so that within each batch, case and control are next to each other
    pca_df$group <- factor(pca_df$group, levels =
            c("Autism_batch_1", "Control_batch_1", "Autism_batch_2", "Control_batch_2"))

    # Fit linear model with interaction
    fit <- lm(PC01 ~ diagnosis * sample_processing, data = pca_df)
    fit_sum <- summary(fit)

    # Extract p-values
    pvals <- coef(summary(fit))[, "Pr(>|t|)"]
    message("P-values for ", dom, ":")
    print(pvals)

    # p_diag <- signif(pvals["diagnosisAutism"], 4)
    # p_batch <- signif(pvals["sample_processingbatch_2"], 4)
    p_int <- signif(pvals["diagnosisAutism:sample_processingbatch_2"], 4)

    # Combine p-value text for the plot
    p_text <- paste0(
        # "diagnosisAutism: p = ", p_diag, "\n",
        # "SP Batch_2: p = ", p_batch, "\n",
        "Interaction: p = ", p_int
    )
    # Mean per group for slope lines
    group_means <- aggregate(PC01 ~ diagnosis + sample_processing, data = pca_df, mean, na.rm = TRUE)
    group_means$group <- with(group_means, paste0(diagnosis, "_", sample_processing))

    # Reorder so that within each batch, case and control are next to each other
    group_means$group <- factor(group_means$group, levels =
            c("Autism_batch_1", "Control_batch_1", "Autism_batch_2", "Control_batch_2"))
    # Plot
    p_int <- ggplot(pca_df, aes(x = group, y = PC01, fill = diagnosis)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.7) +
        geom_point(position = position_jitter(width = 0.1), alpha = 0.6) +
        geom_line(data = group_means,
                  aes(x = group, y = PC01, group = sample_processing, color = sample_processing),
                  linewidth = 1) +
        geom_point(data = group_means,
                   aes(x = group, y = PC01, color = sample_processing),
                   size = 3) +
        scale_color_manual(values = c("batch_1" = "red", "batch_2" = "blue"))+
        annotate("text", x = 2.5, y = max(pca_df$PC01) * 1.05,
                 label = p_text, size = 2, color = "blue", hjust = 0.5) +
        labs(
            title = paste0(dom, " — PC1 vs diagnosis × sample_processing"),
            x = "Diagnosis × SP Batch",
            y = "PC1 Score"
        ) +
        theme_bw(base_size = 12) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1),
            plot.title = element_text(size = 14, face = "bold")
        )
    interaction_dir <- file.path(plot_dir, "interaction_plots")
    dir.create(interaction_dir, recursive = TRUE, showWarnings = FALSE)

    ggsave(file.path(interaction_dir, paste0("interaction_PC1_", dom, ".png")),
           plot = p_int, width = 8, height = 6, dpi = 300)
}

#### scatterplots ####
## expr_chrM_ratio
for (dom in domains) {
    message("Interaction scatterplot for domain: ", dom)

    # Subset domain
    spe_sub <- spe_pseudo[, spe_pseudo$SpD_11 == dom]
    if (ncol(spe_sub) < 3) next

    # Run PCA
    pca_sub <- prcomp(t(assays(spe_sub)$logcounts))
    pca_df <- data.frame(colData(spe_sub), pca_sub$x[, 1, drop = FALSE])
    colnames(pca_df)[ncol(pca_df)] <- "PC01"

    # Ensure categorical variables are factors
    pca_df$sample_processing <- factor(pca_df$sample_processing)
    pca_df$diagnosis <- factor(pca_df$diagnosis)

    # Fit interaction model
    lm_res <- try(lm(PC01 ~ expr_chrM_ratio * sample_processing, data = pca_df), silent = TRUE)
    if (!inherits(lm_res, "try-error")) {
        print(summary(lm_res))
    }

    # Plot
    p_int_scat <- ggplot(pca_df, aes(x = expr_chrM_ratio, y = PC01, color = diagnosis)) +
        geom_point(alpha = 0.6, size = 2) +
        geom_smooth(aes(linetype = sample_processing), method = "lm", se = TRUE, linewidth = 1) +
        labs(
            title = paste0(dom, " — PC01 vs expr_chrM_ratio × sample_processing"),
            x = "expr_chrM_ratio",
            y = "PC01 Score"
        ) +
        theme_bw(base_size = 12) +
        theme(
            plot.title = element_text(size = 14, face = "bold"),
            legend.position = "right"
        )

    # Save plot
    scatter_dir <- file.path(plot_dir, "interaction_scatterplots_expr_chrM_ratio")
    dir.create(scatter_dir, recursive = TRUE, showWarnings = FALSE)
    ggsave(
        file.path(scatter_dir, paste0("interaction_PC01_expr_chrM_ratio_", dom, ".png")),
        plot = p_int_scat,
        width = 8, height = 6, dpi = 300
    )
}

##nspots

pcs <- paste0("PC", sprintf("%02d", 1:5))

for (dom in domains) {
    message("Interaction scatterplots for domain: ", dom)

    # Subset domain
    spe_sub <- spe_pseudo[, spe_pseudo$SpD_11 == dom]
    if (ncol(spe_sub) < 3) next

    # Run PCA on logcounts
    pca_sub <- prcomp(t(assays(spe_sub)$logcounts))

    for (pc_name in pcs) {
        pc_num <- as.numeric(sub("PC", "", pc_name))  # Extract PC index number
        message("  Processing ", pc_name)

        # Combine metadata with selected PC scores
        pca_df <- data.frame(colData(spe_sub), pca_sub$x[, pc_num, drop = FALSE])
        colnames(pca_df)[ncol(pca_df)] <- pc_name

        # Ensure factors
        pca_df$sample_processing <- factor(pca_df$sample_processing)
        pca_df$diagnosis <- factor(pca_df$diagnosis)

        # Fit interaction model with nspots × sample_processing
        formula_str <- paste0(pc_name, " ~ nspots * sample_processing")
        lm_res <- try(lm(as.formula(formula_str), data = pca_df), silent = TRUE)
        if (!inherits(lm_res, "try-error")) {
            print(summary(lm_res))
        }

        # Plot interaction scatterplot
        p_int_scat <- ggplot(pca_df, aes(x = nspots, y = .data[[pc_name]], color = diagnosis)) +
            geom_point(alpha = 0.6, size = 2) +
            geom_smooth(aes(linetype = sample_processing),
                        method = "lm", se = TRUE, linewidth = 1) +
            labs(
                title = paste0(dom, " — ", pc_name, " vs nspots × sample_processing"),
                x = "nspots",
                y = paste0(pc_name, " Score")
            ) +
            theme_bw(base_size = 12) +
            theme(
                plot.title = element_text(size = 14, face = "bold"),
                legend.position = "right"
            )

        # Save plot
        scatter_dir <- file.path(plot_dir, "interaction_scatterplots_nspots")
        dir.create(scatter_dir, recursive = TRUE, showWarnings = FALSE)
        ggsave(
            file.path(scatter_dir, paste0("interaction_", pc_name, "_nspots_", dom, ".png")),
            plot = p_int_scat,
            width = 8, height = 6, dpi = 300
        )
    }
}
