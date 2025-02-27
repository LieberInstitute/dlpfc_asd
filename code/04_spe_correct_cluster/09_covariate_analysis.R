# Load required libraries
library("spatialLIBD")
library("SingleCellExperiment")
library("scran")
library("edgeR")
library("limma")  
library("BayesSpace")
library("ggplot2")
library("ggpubr")
library("ggrepel")
library("EnhancedVolcano")
library("dplyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
# data_dir <- here("processed-data", "04_spe_correct_cluster", "09_covariate_analysis")
# if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "04_spe_correct_cluster", "09_covariate_analysis")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))

## pseudobulk for BayesSpace k=09
summed_k09 <- aggregateAcrossCells(
    spe,
    DataFrame(
        BayesSpace = spe$BayesSpace_PCA_Harmony_k09,
        reg_sample_id = spe$sample_id
    )
)

colData(summed_k09)$nspots <- colData(summed_k09)$ncells
colData(summed_k09)$ncells <- NULL  # remove the old column 

colnames(colData(summed_k09))

# Prepare data for exploring nspots as covariate
min_nspots = 10
sum(summed_k09$nspots) #60390
sum(summed_k09$nspots < min_nspots) #0
summary(summed_k09$nspots)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 27.0   274.5   499.0   479.3   683.2   980.0 

logcounts_pseudobulk <- cpm(calcNormFactors(summed_k09), log = TRUE, prior.count = 1)
rownames(logcounts_pseudobulk) <- rownames(assays(summed_k09)$counts)
colnames(logcounts_pseudobulk) <- colnames(assays(summed_k09)$counts)
assays(summed_k09)$logcounts <- logcounts_pseudobulk



## Prepare data for exploring expr_chrM_ratio as covariate
# Identify mitochondrial genes again
is_mito <- which(seqnames(summed_k09) == "chrM")

# Recalculate the total mitochondrial expression after pseudobulking
summed_k09$expr_chrM <- colSums(counts(summed_k09)[is_mito, , drop = FALSE])

# Recalculate the sum of all UMIs after pseudobulking
summed_k09$sum_umi <- colSums(counts(summed_k09))

# Compute the mitochondrial expression ratio
summed_k09$expr_chrM_ratio <- summed_k09$expr_chrM / summed_k09$sum_umi

# Convert diagnosis to factor
summed_k09$diagnosis <- factor(summed_k09$diagnosis,levels = c("Control", "Autism"))

summed_k09$age <- as.numeric(summed_k09$age)

## PMI
pmi_values <- spe$pmi
summed_k09$pmi <- pmi_values[match(summed_k09$reg_sample_id, spe$sample_id)]
summed_k09$pmi <- as.numeric(summed_k09$pmi)

# ease visualization
summed_k09$BayesSpace <- as.factor(as.numeric(summed_k09$BayesSpace))

plot_data <- as.data.frame(colData(summed_k09)) %>%
    select(sample_id, age, diagnosis, BayesSpace, nspots, sum_umi, expr_chrM_ratio, pmi)

summary(plot_data$sum_umi)
#     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#   102558  1351492  3983782  5333734  8052998 21564868 

# > plot_data$nspots
#   [1] 656 612 576 553 765 980 749 546 502 723 461 739 771 882 397 811 769 657
#  [19] 595 718 886 792 757 304 661 474 626 648 440 713 611 581 574 718 642 359
#  [37] 592 370 478 540 578 753 427 851 812 641 602 746 832 473 747 432 570 675
#  [55] 644 686 649 313 285 496 645 691 494 536 373 724 165 701 784 688 171 311
#  [73] 435 220 332 368 656 514 778  98 837 265 454 273 661  99 125 351 327 279
#  [91] 165 404 367 615 138 421 256 234 833 222 198 350 261 246 224 784 399 699
# [109] 192 520 464 409  27 105 126  37  63  56 129  56 266  28  80 106  68  47


plot_name <- "nspots_by_bayesspace.pdf"
pdf(here(plot_dir, plot_name), width = 8, height = 6)
# Iterate through unique BayesSpace domains and create a plot for each
for (domain in unique(plot_data$BayesSpace)) {
  y_max_nspots <- max(plot_data$nspots) + 20
  # Subset the data for the current domain
  domain_data <- plot_data %>% filter(BayesSpace == domain)
  
  # Create the box plot by BayesSpace domains and diagnosis
  plot <- ggboxplot(
    domain_data, x = "diagnosis", y = "nspots", 
    color = "diagnosis", palette = c("blue", "red"), 
    add = "jitter", shape = 19, 
    xlab = "Diagnosis", ylab = "Number of Spots"
  ) + 
      geom_text(
          aes(label = sample_id),
          position = position_jitter(width = 0.1, height = 0.2),
          hjust = 0.5, vjust = 1,
          size = 3
      ) + 
    ggtitle(paste("BayesSpace Domain:", domain)) +
    theme_bw() + 
    theme(legend.position = "none")+
    stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max_nspots)

  print(plot)
}

dev.off()


# sum_umiboxplots with all spatial domains
p_values_sum_umi <- compare_means(sum_umi ~ diagnosis, data = plot_data, group.by = "BayesSpace", method = "t.test")
p_values_sum_umi$fdr <- p.adjust(p_values_sum_umi$p, method = "fdr")
y_max_sum_umi <- max(plot_data$sum_umi) + 600000
plot <- ggboxplot(
    plot_data, x = "BayesSpace", y = "sum_umi", 
    color = "diagnosis", palette = c("blue", "red"), 
    add = "jitter", shape = 19, 
    xlab = "BayesSpace Domain", ylab = "sum_umi"
) + 
    geom_text(aes(label = sample_id, color = diagnosis), position = position_jitter(width = 0.1, height = 0.2), size = 1.75, hjust = 0.5, vjust = 1) + 
    theme_bw() + 
    theme(legend.position = "bottom") +
    stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max_sum_umi, method = "t.test")+
    geom_text(data = p_values_sum_umi, aes(x = BayesSpace, y = y_max_sum_umi - 200000, label = paste0("FDR = ", signif(fdr, 3))), size = 3, color = "black")
plot_name <- "sum_umi_boxplot.png"  
ggsave(filename = here(plot_dir, plot_name), plot = plot, width = 12, height = 8)


## nspots boxplots with all spatial domains in 1 plot
p_values_nspots <- compare_means(nspots ~ diagnosis, data = plot_data, group.by = "BayesSpace", method = "t.test")
p_values_nspots$fdr <- p.adjust(p_values_nspots$p, method = "fdr")
y_max_nspots <- max(plot_data$nspots) + 50
plot <- ggboxplot(
    plot_data, x = "BayesSpace", y = "nspots", 
    color = "diagnosis", palette = c("blue", "red"), 
    add = "jitter", shape = 19, 
    xlab = "BayesSpace Domain", ylab = "Number of Spots"
) + 
    geom_text(aes(label = sample_id, color = diagnosis), position = position_jitter(width = 0.1, height = 0.2), size = 1.75, hjust = 0.5, vjust = 1) + 
    theme_bw() + 
    theme(legend.position = "bottom") +
    stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max_nspots, method = "t.test")+
    geom_text(data = p_values_nspots, aes(x = BayesSpace, y = y_max_nspots - 20, label = paste0("FDR = ", signif(fdr, 3))), size = 3, color = "black")
plot_name <- "full_nspots_boxplot.png"  # specify your plot name
ggsave(filename = here(plot_dir, plot_name), plot = plot, width = 12, height = 8)


## expr_chrM_ratio boxplots with all spatial domains in 1 plot
p_values_mito <- compare_means(expr_chrM_ratio ~ diagnosis, data = plot_data, group.by = "BayesSpace", method = "t.test")
p_values_mito$fdr <- p.adjust(p_values_mito$p, method = "fdr")
y_max_mito <- max(plot_data$expr_chrM_ratio) + 0.02
plot <- ggboxplot(
    plot_data, x = "BayesSpace", y = "expr_chrM_ratio", 
    color = "diagnosis", palette = c("blue", "red"), 
    add = "jitter", shape = 19,
    xlab = "BayesSpace Domain", ylab = "expr_chrM_ratio"
) + 
    geom_text(aes(label = sample_id, color = diagnosis), position = position_jitter(width = 0, height = 0), size = 1.75, hjust = 0, vjust = 1) + 
    theme_bw() + 
    theme(legend.position = "bottom") + 
    stat_compare_means(aes(group = diagnosis,label = paste0("\nt-Test\np = ", after_stat(p.format))),label.y = y_max_mito, method = "t.test")+
    geom_text(data = p_values_mito, aes(x = BayesSpace, y = y_max_mito - 0.005, label = paste0("FDR = ", signif(fdr, 3))), size = 3, color = "black")
plot_name <- "expr_chrM_ratio_boxplot.png"  
ggsave(filename = here(plot_dir, plot_name), plot = plot, width = 12, height = 8)

## Age distribution
y_max_age <- max(plot_data$age) + 2
plot <- ggboxplot(
    plot_data, x = "BayesSpace", y = "age", 
    color = "diagnosis", palette = c("blue", "red"), 
    add = "jitter", shape = 19, 
    xlab = "BayesSpace Domain", ylab = "Age"
) + 
    geom_text(aes(label = sample_id, color = diagnosis), position = position_jitter(width = 0.1, height = 0.2), size = 1.75, hjust = 0.5, vjust = 1) + 
    theme_bw() + 
    theme(legend.position = "bottom")+
    stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max_age, method = "t.test")
plot_name <- "age_boxplot.png"  
ggsave(filename = here(plot_dir, plot_name), plot = plot, width = 12, height = 8)


## Effect of PMI
y_max <- max(plot_data$pmi) + 5 
plot <- ggboxplot(
    plot_data, x = "BayesSpace", y = "pmi", 
    color = "diagnosis", palette = c("blue", "red"), 
    add = "jitter", shape = 19, 
    xlab = "BayesSpace Domain", ylab = "PMI"
) + 
    geom_text(aes(label = sample_id, color = diagnosis), position = position_jitter(width = 0.1, height = 0.2), size = 1.75, hjust = 0.5, vjust = 0.5) + 
    theme_bw() + 
    theme(legend.position = "bottom")+
    stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max, method = "t.test")
plot_name <- "pmi_boxplot.png"  
ggsave(filename = here(plot_dir, plot_name), plot = plot, width = 12, height = 8)


###### Aggregate data by sample_id ##########
plot_data_summary <- plot_data %>% 
    select(sample_id, age, diagnosis, expr_chrM_ratio, pmi) %>%
    distinct(sample_id, .keep_all = TRUE)

## Function for creating and saving boxplots
create_boxplot <- function(data, x, y, y_label, filename) {
  pdf(here(plot_dir, filename), width = 8, height = 6)
  y_max <- max(data[[y]]) + 5 ## 0.05 for expr_chrM_ratio
  #print(y_max)
  print(ggboxplot(
    data, x = x, y = y, 
    color = x, palette = c("blue", "red"), 
    add = "jitter", shape = 19, 
    xlab = "Diagnosis", ylab = y_label
  ) + 
    geom_text_repel(
      aes(label = sample_id),
      size = 3, color = 'black',
      max.overlaps = Inf,
      force_pull = 2,
      show.legend = FALSE
    ) + 
    theme_bw() + 
    theme(legend.position = "bottom")+
    stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max, method = "t.test") 
  )
  dev.off()
}

# Generate boxplots
create_boxplot(plot_data_summary, "diagnosis", "expr_chrM_ratio", "expr_chrM_ratio", "expr_chrM_ratio_distribution.pdf") #set y_max=max(data[[y]]) +0.05
create_boxplot(plot_data_summary, "diagnosis", "pmi", "PMI", "full_pmi_distribution.pdf")
create_boxplot(plot_data_summary, "diagnosis", "age", "Age", "full_age_distribution_by_diagnosis.pdf")

## Function for Violin Plots
create_violin_plot <- function(data, x, y,x_label, y_label, filename) {
  pdf(here(plot_dir, filename), width = 8, height = 6)
  y_max <- max(data[[y]]) + 20
  print(
    ggplot(data, aes(x = !!sym(x), y = !!sym(y), fill = diagnosis)) +
      geom_violin(trim = FALSE, alpha = 0.6, drop = FALSE) +
      geom_jitter(aes(color = diagnosis), width = 0.2, alpha = 0.7, size = 2) +
      scale_fill_manual(values = c("blue", "red")) +
      scale_color_manual(values = c("black", "darkgreen")) +
      labs(x = x_label, y = y_label) +
      theme_bw() +
      theme(legend.position = "none")+
      stat_compare_means(aes(group = diagnosis,label = paste0("p = ", after_stat(p.format))),label.y = y_max, method = "t.test")
  )
  dev.off()
}

# Generate Violin Plots
create_violin_plot(plot_data_summary, "diagnosis", "expr_chrM_ratio","Diagnosis", "Mito Ratio", "expr_chrM_violin.pdf") #y_max <- max(data[[y]]) + 0.05
create_violin_plot(plot_data_summary, "diagnosis", "pmi","Diagnosis", "PMI", "pmi_violin.pdf") #y_max = max(data[[y]]) + 20
create_violin_plot(plot_data_summary, "diagnosis", "age","Diagnosis", "AGE", "age_violin.pdf") #y_max <- max(data[[y]]) + 5

plot_data_summary <- plot_data_summary %>%
  mutate(age_group = ifelse(age <= 29, "21-29", "30-38"))
# table(plot_data_summary$age_group)
# 21-29 30-38 
#     9     5 

create_violin_plot(plot_data_summary, "age_group", "expr_chrM_ratio", "Age group", "Mitochondrial Expression Ratio", "age_vs_expr_chrM_violin.pdf")
create_violin_plot(plot_data_summary, "age_group", "pmi", "Age group", "PMI", "age_vs_pmi_violin.pdf")


## Scatter plot
pdf(here(plot_dir, "age_vs_expr_chrM_by_diagnosis.pdf"), width = 8, height = 6)
ggplot(plot_data_summary, aes(x = age, y = expr_chrM_ratio, color = diagnosis)) +
  geom_point(size = 3, alpha = 0.8) +  # Scatter plot points
  geom_smooth(method = "lm", se = TRUE, aes(fill = diagnosis), alpha = 0.2) +  # Regression line with CI
  geom_text_repel(aes(label = sample_id), size = 3, max.overlaps = 15) +  # Avoid overlapping labels
  scale_color_manual(values = c("Control" = "blue", "Autism" = "red")) +
  scale_fill_manual(values = c("Control" = "blue", "Autism" = "red")) +  
  labs(x = "Age", y = "Mitochondrial Expression (expr_chrM_ratio)", color = "Diagnosis") +
  theme_bw() +
  theme(legend.position = "bottom")
dev.off()

#################exploring the mito genes###############

reference_gtf <- "/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2020-A/genes/genes.gtf"
reference_gtf <- reference_gtf[file.exists(reference_gtf)]

gtf <- rtracklayer::import(reference_gtf)
gtf <- gtf[gtf$type == "gene"]
names(gtf) <- gtf$gene_id

# Extract mitochondrial genes from GTF file
mito_genes_gtf <- gtf[seqnames(gtf) == "chrM"]

# Get the gene IDs and gene names of mitochondrial genes from GTF
mito_gene_info <- data.frame(
  gene_id = names(mito_genes_gtf),
  gene_name = mcols(mito_genes_gtf)$gene_name,
  seqnames = seqnames(mito_genes_gtf)
)

# Find which genes in the spe object correspond to mitochondrial genes
mito_genes_spe <- rowData(spe)$gene_id %in% mito_gene_info$gene_id

##########counts data###############################
# Extract the counts assay
counts_data <- assays(spe)$counts
# Mean counts for each mitochondrial gene
mean_counts <- rowMeans(counts_data[mito_genes_spe, , drop = FALSE])
# Sum counts for each mitochondrial gene
sum_counts <- rowSums(counts_data[mito_genes_spe, , drop = FALSE])

# Create a dataframe of mitochondrial gene information in the spe object
mito_genes_spe_info <- data.frame(
    gene_id = rowData(spe)$gene_id[mito_genes_spe],
    gene_name = rowData(spe)$gene_name[mito_genes_spe],
    mean_counts = mean_counts, 
    sum_counts = sum_counts,
    seqnames = seqnames(spe)[mito_genes_spe]
)

# Reset row names to numeric indexing
rownames(mito_genes_spe_info) <- NULL

# Count mitochondrial genes
mito_gene_count <- nrow(mito_genes_spe_info)

mito_gene_count
mito_genes_spe_info

summary(mito_genes_spe_info)


# Find which genes in the summed_k09 object correspond to mitochondrial genes
mito_genes_summed_k09 <- rowData(summed_k09)$gene_id %in% mito_gene_info$gene_id

# Extract the counts assay
counts_data_summed_k09 <- assays(summed_k09)$counts
# Mean counts for each mitochondrial gene
mean_counts_summed_k09 <- rowMeans(counts_data_summed_k09[mito_genes_summed_k09, , drop = FALSE])
# Sum counts for each mitochondrial gene
sum_counts_summed_k09 <- rowSums(counts_data_summed_k09[mito_genes_summed_k09, , drop = FALSE])

# Create a dataframe of mitochondrial gene information in the spe object
mito_genes_summed_k09_info <- data.frame(
    gene_id = rowData(summed_k09)$gene_id[mito_genes_summed_k09],
    gene_name = rowData(summed_k09)$gene_name[mito_genes_summed_k09],
    mean_counts = mean_counts_summed_k09, 
    sum_counts = sum_counts_summed_k09, 
    seqnames = seqnames(summed_k09)[mito_genes_summed_k09]
)

# Reset row names to numeric indexing
rownames(mito_genes_summed_k09_info) <- NULL

# Count mitochondrial genes
mito_gene_count_summed_k09 <- nrow(mito_genes_summed_k09_info)

mito_gene_count_summed_k09
mito_genes_summed_k09_info

summary(mito_genes_summed_k09_info)

############logcounts######################################

# Extract the counts assay
logcounts_data_summed_k09 <- assays(summed_k09)$logcounts
# Mean counts for each mitochondrial gene
mean_logcounts_summed_k09 <- rowMeans(logcounts_data_summed_k09[mito_genes_summed_k09, , drop = FALSE])
# Sum counts for each mitochondrial gene
sum_logcounts_summed_k09 <- rowSums(logcounts_data_summed_k09[mito_genes_summed_k09, , drop = FALSE])

# Create a dataframe of mitochondrial gene information in the summed_test object
mito_genes_summed_k09_info <- data.frame(
    gene_id = rowData(summed_k09)$gene_id[mito_genes_summed_k09],
    gene_name = rowData(summed_k09)$gene_name[mito_genes_summed_k09],
    mean_logcounts = mean_logcounts_summed_k09, 
    sum_logcounts = sum_logcounts_summed_k09, 
    seqnames = seqnames(summed_k09)[mito_genes_summed_k09]
)

# Reset row names to numeric indexing
rownames(mito_genes_summed_k09_info) <- NULL

# Count mitochondrial genes
mito_gene_count_summed_test <- nrow(mito_genes_summed_k09_info)

mito_gene_count_summed_k09
mito_genes_summed_k09_info

summary(mito_genes_summed_k09_info)

# Extract the logcounts assay from spe
logcounts_data <- assays(spe)$logcounts
# Mean counts for each mitochondrial gene
mean_logcounts <- rowMeans(logcounts_data[mito_genes_spe, , drop = FALSE])
# Sum counts for each mitochondrial gene
sum_logcounts <- rowSums(logcounts_data[mito_genes_spe, , drop = FALSE])

# Create a dataframe of mitochondrial gene information in the spe object
mito_genes_spe_info <- data.frame(
    gene_id = rowData(spe)$gene_id[mito_genes_spe],
    gene_name = rowData(spe)$gene_name[mito_genes_spe],
    mean_logcounts = mean_logcounts, 
    sum_logcounts = sum_logcounts,
    seqnames = seqnames(spe)[mito_genes_spe]
)

# Reset row names to numeric indexing
rownames(mito_genes_spe_info) <- NULL

# Count mitochondrial genes
mito_gene_count <- nrow(mito_genes_spe_info)

mito_gene_count
mito_genes_spe_info

summary(mito_genes_spe_info)


# slurmjobs::job_single('09_covariate_analysis', create_shell = TRUE, memory = '25G', command = "Rscript 09_covariate_analysis.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()