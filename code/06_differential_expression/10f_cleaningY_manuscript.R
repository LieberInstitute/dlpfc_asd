library("SummarizedExperiment")
library("spatialLIBD")
library("tidyverse")
library("jaffelab")
library("edgeR")
library("ggplot2")
library("readr")
library("ggpubr")
library("here")
library("sessioninfo")

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset")
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit","offset")
plot_dir <- here("plots", "06_differential_expression", "10_boxplots_cleaningY", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)



#load data
pb_data <- readRDS(here(data_dir,"offset_summed_k09.rds"))
dim(pb_data) ##[1] 18019   144


counts <- assays(pb_data)$counts
# Calculate CPM and apply log2 transformation with pseudocount
# find("cpm")
# [1] "package:SingleCellExperiment" "package:edgeR"
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)

# Store log2 CPM in the assays list
assays(pb_data)$log2_cpm <- log2_cpm
dom = "L4"
domain_of_interest <- dom #all DEGs from the domain
keep <- colData(pb_data)$layer == domain_of_interest
pb_domain <- pb_data[, keep]

## residualize expression
gexprs = assays(pb_domain)$log2_cpm #gene expression for domain of interest
#gexprs = assays(pb_data)$logcounts

# define model
pd <- colData(pb_domain)
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)

## LSIM ######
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
deg_model <- read.csv(file = here(data_dir_DEGs, paste0("DEG_",dom,"_FDR0.05.csv")), stringsAsFactors = FALSE)
deg_model$Regulation <- ifelse(deg_model$logFC < 0, "Negative", "Positive")

# plot_path <- file.path(plot_dir, paste0("iDEG_SHANK3_",dom,"_FDR0.05.pdf"))
# pdf(plot_path, width = 6, height = 4)

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)

gene_name <- "SHANK3"#trimws(deg_model$gene_name[i])
regulation <- trimws(deg_model$Regulation[deg_model$gene_name == gene_name])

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

label_text <- paste0(
    "atop(",
    "Delta*log[2]*FC~(per~\"1%\"~increase~label):~",
    round(beta3 / 100, 3),
    ",",
    "p_value==", signif(p_beta3, 2),
    "~~t==", signif(t_beta3, 2),
    ")"
)

max_x <- max(pd$expr_chrM_ratio, na.rm = TRUE)

plot_path <- file.path(plot_dir, paste0("iDEG_SHANK3_",dom,"_FDR0.05-2.pdf"))
pdf(plot_path, width = 8, height = 5)
  # Create plot
p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
    scale_color_manual(values = c("#4F6980", "#B66353"),
        labels = c("NTC", "ASD")) +
    geom_point(size = 3)+#, alpha = 0.7)+
    geom_smooth(method = "lm",  se = TRUE, fullrange = TRUE) +  # extend lines across plot
    scale_x_continuous(limits = c(0, max_x)) +
    geom_vline(xintercept = 0,
        linetype = "dashed", color = "gray30")+
        annotate(
            "text",
            x = 0.02,
            y = min(pd$gene_expr, na.rm = TRUE) -0.6,
            label = label_text,
            hjust = 0,
            size = 6, parse = TRUE
        )+
 # coord_cartesian(clip = "off") +
    labs(
        title = paste("L3 iDEG:", gene_name, "(", regulation, "Slope Difference)"),
        y = "Gene Expression (log2 CPM) \n - Covariates",
        x = "MitoRatio"
    )+
    theme_bw() +
    theme(legend.position = "right", #for version 2
        plot.margin = margin(10, 20, 10, 10), #for version 2
        #legend.position = c(0.7, 0.87),  ## legend position inside the box
        #plot.margin = margin(10, 10, 10, 10),
        axis.title.x = element_text(size = 18),
        axis.title.y = element_text(size = 18),
        axis.text.x = element_text(size = 18, color = "black"),
        axis.text.y = element_text(size = 18, colour = "black"),
        panel.border = element_rect(
            color = "black",
            fill = NA,
            linewidth = 1.2)
 )
# Print to PDF
print(p)

dev.off()


######## LAM ##############
##**check postdrop pseudobulk
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
plot_no_inter <- here("plots", "06_differential_expression", "10c_cleaningY_LA", "offset", "blockby-sample_id_other_covars")
if (!dir.exists(plot_no_inter)) dir.create(plot_dir, recursive = TRUE)
#load data
pb_data <- readRDS(here(data_dir,"offset_summed_k09.rds"))
dim(pb_data) ##[1] 18019   160

# to match the LR and LA models: revised genes, recalculated on filtered samples
rowData(pb_data)$high_expr_group_sample_id <- filterByExpr(pb_data, group = pb_data$sample_id)
rowData(pb_data)$high_expr_group_cluster <- filterByExpr(pb_data, group = pb_data$layer)
pb_data <- pb_data[rowData(pb_data)$high_expr_group_sample_id==T & rowData(pb_data)$high_expr_group_cluster==T,]
dim(pb_data) ##14220   160

with(rowData(pb_data), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(pb_data)[rowData(pb_data)$high_expr_group_sample_id & rowData(pb_data)$high_expr_group_cluster]

pb_data <- pb_data[spe_keep.genes, ]
dim(pb_data) #[1] 14220   160

counts <- assays(pb_data)$counts
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)
assays(pb_data)$log2_cpm <- log2_cpm
gexprs <- assays(pb_data)$log2_cpm # gexprs: full log2 CPM

# ## add layer names
# domain_to_layer <- c(
#   "L1~Sp11D04" = "Vasc",
#   "L1~Sp11D08" = "L1",
#   "L2~Sp11D09" = "L2",
#   "L3~Sp11D11" = "L3",
#   "L4~Sp11D02" = "L4",
#   "L5/4~Sp11D07" = "L5a",
#   "L5~Sp11D06" = "L5b",
#   "L6~Sp11D10" = "L6",
#   "WM~Sp11D05" = "SWM",
#   "WM~Sp11D03" = "DWM"
# )
# 
# pb_data$layer <- domain_to_layer[as.character(pb_data$layer)]
# 
# pb_data$layer <- factor(pb_data$layer,
# levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM"))
levels(pb_data$layer)

# colData
pd <- as.data.frame(colData(pb_data))
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)

# Domains
domains <- unique(pd$BayesSpace)


mod_no_inter <- model.matrix(
    ~ 0 + diagnosis +layer + sample_processing +nspots+age+RIN,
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

pd$diagnosis <- factor(
    pd$diagnosis,
    levels = c("Control", "Autism"),
    labels = c("NTC", "ASD")
)

domain_levels <- c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM","DWM")
spd_cols <- c(
    "#B00068",
    "#3283FE",
    "#5A5156",
    "#16FF32",
    "#FE00FA",
    "#FEAF16",
    "#E4E1E3",
    "#F6222E",
    "#1CFFCE"
)
names(spd_cols) <- domain_levels

plot_path_no_inter <- file.path(plot_no_inter, "PRODH_FDR0.05.pdf")
pdf(plot_path_no_inter, width = 5, height = 4)

    gene_name <- "PRODH" #trimws(deg_model_no_inter$gene_name[i]) 
    regulation <- trimws(deg_model_no_inter$Regulation[deg_model_no_inter$gene_name==gene_name]) #Downregulated

    gene_id <- which(rowData(pb_data)$gene_name == gene_name)
    if (length(gene_id) == 0) {
        message("Gene not found: ", dQuote(gene_name))
        next
    }

    # Extract gene expression
    gene_expr <- y_clean_no_inter[gene_id, ]

    # Add to metadata
    pd$gene_expr <- gene_expr
    pd$diagnosis <- as.factor(pd$diagnosis)
    
    # Compute stats
    stat_res <- compare_means(gene_expr ~ diagnosis, data = pd, method = "t.test")

 
    # Create plot with p-value and t-stat
    p <- ggplot(pd, aes(x = diagnosis, y = gene_expr)) +
        geom_boxplot(aes(group = diagnosis), outlier.shape = NA) +
        geom_jitter(
            aes(color = layer),
            width = 0.2,
            height = 0,
            size = 1.2
        ) +
        scale_color_manual(values = spd_cols) +
        stat_compare_means(method = "t.test", label = "p.format", 
            label.x = 2,                         # diagnosis groups are at x = 1 and 2
            label.y = max(pd$gene_expr) * 1.05,  # slightly above the data
            hjust =1,
            aes(label = paste0(
            "p = ", ..p.format.., "\nt = ", round(..statistic.., 2)
        ))) +
        labs(
            title = paste("LAM DEG:", gene_name, "(",regulation,")"),
            y = "Gene Expression (log2 CPM) \n - Covariates",
            x = "Diagnosis",
            color = "Layer"
        ) +
        theme_bw()
    
    p <- p+guides(
        color = guide_legend(
            ncol = 1,
            byrow = TRUE,
            title.theme = element_text(size = 10),
            label.theme = element_text(size = 10)
        )
    )# +
    # theme(
    #     # legend.title = element_text(size = 25),
    #     # legend.text  = element_text(size = 25),
    #     legend.key.height = unit(0.2, "cm"),
    #     legend.key.width  = unit(0.35, "cm")
    # )
    # theme(legend.title = element_text(size =  6),
    #     legend.text = element_text(size = 6))
    # Print to PDF
    print(p)


dev.off()   

#######spot level SHANK3 regression plot #####

spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))
message("Column names in spe:")
colnames(colData(spe))

## drop image data for pseudobulked objects
spatialCoords(spe) <- NULL
imgData(spe) <- NULL


problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$sample_processing <- ifelse(spe$sample_id %in% problematic_samples, "batch_2", "batch_1")

library("readxl")
## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))
# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

ncol(spe)
 dim(spe) # 18019 65631

pb_data <- spe
counts <- assays(pb_data)$counts
# Calculate CPM and apply log2 transformation with pseudocount
# find("cpm")
# [1] "package:SingleCellExperiment" "package:edgeR"
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)

# Store log2 CPM in the assays list
assays(pb_data)$log2_cpm <- log2_cpm

table(colData(pb_data)$BayesSpace_PCA_Harmony_k09)
# Sp09D01 Sp09D02 Sp09D03 Sp09D04 Sp09D05 Sp09D06 Sp09D07 Sp09D08 Sp09D09 
#    5649    9046    8941    6446   10776    5674    9164    9092    1309 

domain_of_interest <- "Sp09D07" # L5a iDEGs
keep <- colData(pb_data)$BayesSpace_PCA_Harmony_k09 == domain_of_interest #BayesSpace
pb_domain <- pb_data[, keep]

## residualize expression
gexprs = assays(pb_domain)$log2_cpm #gene expression for  SpD_07

# define model
pd <- colData(pb_domain)
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)
mod <- model.matrix(~ diagnosis * expr_chrM_ratio + sample_processing + age +RIN, data= pd) #dont use nspots at spot level.
# desired order of column names
desired_order <- c("(Intercept)",
                   "diagnosisAutism",
                   "expr_chrM_ratio",
                   "diagnosisAutism:expr_chrM_ratio",
                   "sample_processingbatch_2",
                   "age",
                   "RIN")

# Reorder the columns of the model matrix
mod <- mod[, desired_order]
n_terms_protect = 4 #preserve the first 4 columns, cleanout the VisiumReagent, age and nspots

# Clean expression matrix only once
y_clean <- cleaningY(gexprs, mod, P = n_terms_protect)
# deg_model <- read.csv(file = here(data_dir_DEGs, paste0("DEG_",dom,"_FDR0.05.csv")), stringsAsFactors = FALSE)
# deg_model$Regulation <- ifelse(deg_model$logFC < 0, "Negative", "Positive")

gene_name <- "SHANK3"#trimws(deg_model$gene_name[i])
regulation <- "Positive" #trimws(deg_model$Regulation[deg_model$gene_name == gene_name])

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

label_text <- paste0(
    "Delta*log[2]*FC~(per~\"1%\"~increase~label):", signif(beta3, 3),
    "~~p==", signif(p_beta3, 3),
    "~~t==", signif(t_beta3, 3)
)

max_x <- max(pd$expr_chrM_ratio, na.rm = TRUE)
plot_dir <- here("plots", "06_differential_expression", "10_boxplots_cleaningY", "offset")
plot_path <- file.path(plot_dir, paste0("spot_level_L4_iDEG_SHANK3_FDR0.05.pdf"))
pdf(plot_path, width = 6, height = 4)
  # Create plot
p <- ggplot(pd, aes(x = expr_chrM_ratio, y = gene_expr, color = diagnosis)) +
    scale_color_manual(values = c("#4F6980", "#B66353"),
        labels = c("NTC", "ASD")) +
    geom_point(size = 0.2, alpha = 0.7)+
    geom_smooth(method = "lm",  se = TRUE, fullrange = TRUE) +  # extend lines across plot
    scale_x_continuous(limits = c(0, max_x)) +
    geom_vline(xintercept = 0,
        linetype = "dashed", color = "gray30")+
        annotate(
            "text",
            x = 0.05,
            y = min(pd$gene_expr, na.rm = TRUE) - 1,
            label = label_text,
            hjust = 0,
            size = 3, parse = TRUE
        )+
 # coord_cartesian(clip = "off") +
    labs(
        title = paste("Spot-level L4 iDEG:", gene_name, "(", regulation, "Slope Difference)"),
        y = "Gene Expression (log2 CPM) \n - Covariates",
        x = "MitoRatio"
    )+
    theme_bw() +
    theme(legend.position = c(0.9, 0.2),  ## legend position inside the box
        plot.margin = margin(10, 15, 15, 10)
 )
# Print to PDF
print(p)

dev.off()


