library("dplyr")
library("ggplot2")
library("patchwork")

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

y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

# Create PDF to save all genes
plot_path <- file.path(plot_dir, "model4_gene_plots_4x4_by_intercept.pdf")
pdf(plot_path, width = 15, height = 10)


for (i in seq_len(nrow(deg_model4))) {
    gene_name <- trimws(deg_model4$gene_name[i])
    regulation <- trimws(deg_model4$Regulation[i])

    gene_id <- which(rowData(pb_domain)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", gene_name)
        next
    }

    gene_expr <- y_clean[gene_id, ]
    pd$gene_expr <- gene_expr
    pd$expr_chrM_ratio <- mod[, "expr_chrM_ratio"]

    facet_plots <- list()
    sample_stats <- data.frame()

    for (s in unique(pd$sample_id)) {
        pd_s <- pd[pd$sample_id == s, ]
        if (nrow(pd_s) < 3 ||   ## atleast 2 points to fit a model
                var(pd_s$expr_chrM_ratio) == 0)
            next  # skip flat lines

        # Fit within-sample model: 1sample - 1diagnosis
        fit <- lm(gene_expr ~ expr_chrM_ratio, data = pd_s)
        coef <- summary(fit)$coefficients

        intercept <- coef["(Intercept)", "Estimate"]
        slope <- coef["expr_chrM_ratio", "Estimate"]
        p_val <- coef["expr_chrM_ratio", "Pr(>|t|)"]
        t_val <- coef["expr_chrM_ratio", "t value"]

        # Save stats for ordering
        sample_stats <- rbind(sample_stats,
            data.frame(sample_id = s, intercept, slope, p_val, t_val))

        # Label
        label_text <- paste0(
            "intercept: ",
            round(intercept, 2),
            ", slope: ",
            round(slope, 2),
            ", p=",
            signif(p_val, 2),
            ", t=",
            signif(t_val, 2)
        )

        # Plot
        diagnosis_color <- ifelse(pd_s$diagnosis[1] == "Autism", "#F8766D", "#00BFC4")
        p <- ggplot(pd_s, aes(x = expr_chrM_ratio, y = gene_expr)) +
            geom_point(
                size = 0.6,
                alpha = 0.7,
                color = diagnosis_color
            ) +
            geom_smooth(method = "lm",
                se = TRUE,
                color = diagnosis_color) +
            labs(title = s) +
            annotate(
                "text",
                x = min(pd_s$expr_chrM_ratio),
                y = max(pd_s$gene_expr, na.rm = TRUE),
                label = label_text,
                hjust = 0,
                vjust = 0,
                size = 2.8
            ) +
            theme_bw(base_size = 10)

        facet_plots[[s]] <- p
    }

    # Order by intercept
    sample_stats <- sample_stats|> arrange(desc(intercept))
    ordered_ids <- sample_stats$sample_id

    facet_plots_ordered <- facet_plots[ordered_ids]

    # Fill in blank plots if < 16
    while (length(facet_plots_ordered) < 16) {
        facet_plots_ordered[[length(facet_plots_ordered) + 1]] <- ggplot() + them
    }

    # Patchwork 4x4 layout
    final_plot <- wrap_plots(facet_plots_ordered, ncol = 4) +
        plot_annotation(
            title = paste0("Gene: ", gene_name, " (", regulation, ": Intercept)"),
            theme = theme(plot.title = element_text(size = 14, face = "bold"))
        )

    print(final_plot)
}

dev.off()



###############################
######### model 6 #############
###############################

# Create PDF to save all genes
#plot_path <- file.path(plot_dir, "model6_gene_plots_4x4_by_slope.pdf")
plot_path <- file.path(plot_dir, "model6_try_4x4_by_slope.pdf")
pdf(plot_path, width = 15, height = 10)


for (i in seq_len(nrow(deg_model6))) {
    gene_name <- trimws(deg_model6$gene_name[i])
    regulation <- trimws(deg_model6$Regulation[i])

    gene_id <- which(rowData(pb_domain)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", gene_name)
        next
    }

    gene_expr <- y_clean[gene_id, ]
    pd$gene_expr <- gene_expr
    #pd$expr_chrM_ratio <- mod[, "expr_chrM_ratio"]

    facet_plots <- list()
    sample_stats <- data.frame()

    for (s in unique(pd$sample_id)) {
        pd_s <- pd[pd$sample_id == s, ]
        if (nrow(pd_s) < 3 ||   ## atleast 2 points to fit a model
                var(pd_s$expr_chrM_ratio) == 0)
            next  # skip flat lines

        # Fit within-sample model: 1sample - 1diagnosis
        fit <- lm(gene_expr ~ expr_chrM_ratio, data = pd_s)
        coef <- summary(fit)$coefficients

        intercept <- coef["(Intercept)", "Estimate"]
        slope <- coef["expr_chrM_ratio", "Estimate"]
        p_val <- coef["expr_chrM_ratio", "Pr(>|t|)"]
        t_val <- coef["expr_chrM_ratio", "t value"]

        # Save stats for ordering
        sample_stats <- rbind(sample_stats,
            data.frame(sample_id = s, intercept, slope, p_val, t_val))

        # Label
        label_text <- paste0(
            "intercept: ",
            round(intercept, 2),
            ", slope: ",
            round(slope, 2),
            ", p=",
            signif(p_val, 2),
            ", t=",
            signif(t_val, 2)
        )

        # Plot
        diagnosis_color <- ifelse(pd_s$diagnosis[1] == "Autism", "#F8766D", "#00BFC4")
        p <- ggplot(pd_s, aes(x = expr_chrM_ratio, y = gene_expr)) +
            geom_point(
                size = 0.6,
                alpha = 0.7,
                color = diagnosis_color
            ) +
            geom_smooth(method = "lm",
                se = TRUE,
                color = diagnosis_color) +
            labs(title = s) +
            annotate(
                "text",
                x = min(pd_s$expr_chrM_ratio),
                y = max(pd_s$gene_expr, na.rm = TRUE),
                label = label_text,
                hjust = 0,
                vjust = 0,
                size = 2.8
            ) +
            theme_bw(base_size = 10)

        facet_plots[[s]] <- p
    }

    # Order by slope
    sample_stats <- sample_stats|> arrange(desc(slope))
    ordered_ids <- sample_stats$sample_id

    facet_plots_ordered <- facet_plots[ordered_ids]

    # Fill in blank plots if < 16
    while (length(facet_plots_ordered) < 16) {
        facet_plots_ordered[[length(facet_plots_ordered) + 1]] <- ggplot() + them
    }

    # Patchwork 4x4 layout
    final_plot <- wrap_plots(facet_plots_ordered, ncol = 4) +
        plot_annotation(
            title = paste0("Gene: ", gene_name, " (", regulation, ": Slope Difference)"),
            theme = theme(plot.title = element_text(size = 14, face = "bold"))
        )

    print(final_plot)
}

dev.off()
