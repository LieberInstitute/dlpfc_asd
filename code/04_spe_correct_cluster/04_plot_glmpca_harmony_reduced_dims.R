# Plot glmpca harmony reduced dim plots for Visium data

library("SpatialExperiment")
library("scater")
library("HDF5Array")
library("viridis")
library("purrr")
library("harmony")
library("parallel")
library("BiocParallel")
library("ggplot2")
library("ggpubr")
library("scran")
library("Polychrome")
library("here")
library("sessioninfo")

#### prep dirs ####
plot_dir <- here("plots", "04_spe_correct_cluster", "04_plot_harmony_reduced_dims")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)


#### load data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "03_GLM_Harmony","spe_GLM_Harmony"))
spe

reducedDimNames(spe)
#  [1] "10x_pca"          "10x_tsne"         "10x_umap"         "PCA_p1"
#  [5] "PCA_p2"           "TSNE"             "UMAP"             "HARMONY"
#  [9] "UMAP.HARMONY"     "TSNE.HARMONY"     "GLMPCA_approx_1k" "GLMPCA_approx_2k"
# [13] "GLMPCA_approx_5k"

#code adapted from https://github.com/LieberInstitute/Habenula_Visium/blob/5948e2951adf1e70c20ae82bfd9fe76300631c95/code/04_harmony_BayesSpace/03-preprocess_and_harmony.R#L276-L292

point_size = 0.2
pdf(file.path(plot_dir, 'reduction_dimension.pdf'), useDingbats = FALSE)
plt1 <- plotReducedDim(spe, dimred = "TSNE", colour_by = "sample_id", point_size = point_size) 
plt2 <- plotReducedDim(spe, dimred = "TSNE.HARMONY", colour_by = "sample_id", point_size = point_size)
plt3 <- plotReducedDim(spe, dimred = "UMAP", colour_by = "sample_id", point_size = point_size)  
plt4 <- plotReducedDim(spe, dimred = "UMAP.HARMONY", colour_by = "sample_id", point_size = point_size)
plt5 <- plotReducedDim(spe, dimred = "HARMONY", colour_by = "sample_id", point_size = point_size)
plt6 <- plotReducedDim(spe, dimred = "GLMPCA_approx_1k", colour_by = "sample_id", point_size = point_size) 
plt7 <- plotReducedDim(spe, dimred = "GLMPCA_approx_2k", colour_by = "sample_id", point_size = point_size) 
plt8 <- plotReducedDim(spe, dimred = "GLMPCA_approx_5k", colour_by = "sample_id", point_size = point_size) 
plt_all <- ggarrange(plt1, plt2, plt3, plt4, plt5, plt6, plt7, plt8, 
                     labels = c("A", "B", "C", "D"),
                     ncol = 2, nrow = 2)
plt_all
dev.off()


Harmony_plot <- function(dimred) {
    # Plot 1 GLM-PCA/TSNE/UMAP, coloured by sample
    plot1 <- plotReducedDim(spe, dimred = dimred, colour_by = "sample_id",point_size = point_size) +
        ggtitle(paste(dimred, "- Harmony Visualization Plot")) +
        theme(plot.background = element_rect(fill = "white", color = "white"),  # White background
              panel.background = element_rect(fill = "white", color = "white"))  # White panel background
    
    # Plot 2 GLM-PCA/TSNE/UMAP, coloured by projection and using facet for each level of 'sample'
    plot2 <- plotReducedDim(spe, dimred = dimred, colour_by = "sample_id",point_size = point_size) +
        facet_wrap(~ spe$sample_id) +
        theme(plot.background = element_rect(fill = "white", color = "white"),  # White background
              panel.background = element_rect(fill = "white", color = "white"))  # White panel background
    
    # Create a combined plot
    plt_all <- ggarrange(plot1, plot2, 
                         labels = c("A", "B"),
                         ncol = 1, nrow = 2)
    
    # Save combined plot to a file
    fn <- paste0(dimred, "_glmPCA-ColBySample.png")
    ggsave(plt_all, filename = here(plot_dir, fn), width = 7)
}


# Call the function for Harmony PCA
Harmony_plot("HARMONY")
Harmony_plot("UMAP")
Harmony_plot("TSNE")
Harmony_plot("UMAP.HARMONY")
Harmony_plot("TSNE.HARMONY")

###################################################################
#Code adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/05_spe_correct_cluster/04_plot_harmony_reduced_dims.R
#### source plotting function ####
source(here("code", "04_spe_correct_cluster", "my_plot_reduced_dim.R"))

## swap rownames to gene names for plotting markers
# rownames(spe) <- rowData(spe)$gene_name ##duplicated row name error
# > any(duplicated(rowData(spe)$gene_name))
# [1] TRUE
# > rowData(spe)$gene_name[duplicated(rowData(spe)$gene_name)]
# [1] "TBCE"    "HSPA14"  "TMSB15B"
# So make unique: append a suffix to duplicate names
# rowData(spe)$gene_name <- make.unique(rowData(spe)$gene_name)
# rownames(spe) <- rowData(spe)$gene_name

# Get a unique sample_id per gene (assuming each gene corresponds to a sample uniquely)
sample_id_per_gene <- spe$sample_id[match(rowData(spe)$gene_name, spe$sample_id)]

# Create unique row names
unique_row_names <- paste0(rowData(spe)$gene_name, "_", sample_id_per_gene)

# Assign the unique row names
rownames(spe) <- unique_row_names

#### Establish color schemes ####
load(here("processed-data", "project_colors.Rdata"), verbose = TRUE)

#qc_colors <- c(fold = "#4BA402", out_edge = "#097FE0", vessel ="#BB1EF4", None = "#CCCCCC40")
qc_colors<- c(
    "ss-outliers" = "#FF69B4",
    "scran-edge" = "#1E90FF",
    "scran-edge-high" = "#06F8EC",
    "scran-discard" = "#32CD32",
    "scran-low-lib-size" = "#FFD700",
    "scran-low-n-features" = "#FF8C00",
    "scran-high-mito" = "#8A2BE2",
    "manual-discard" = "brown",
    "out_tissue" ="black",
    "None" = "#CCCCCC40")
scran_colors <- c(`TRUE` = "red", `FALSE` = "#CCCCCC40")


walk(c("UMAP.HARMONY", "TSNE.HARMONY"), function(dim){
    ## categorical
    walk(c("sample_id", "slide"), ~my_plot_reduced_dim(spe, prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = "GLM"))

    ## categorical + color scheme
    walk2(c("qc_anno_all", "scran_discard", "race"),
          list(qc_colors, scran_colors, ancestry_colors),
          ~my_plot_reduced_dim(spe,prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = "GLM", color_pal = .y))

    ## continuous QC metrics
    walk(c("sum_umi", "sum_gene", "expr_chrM_ratio"),
         ~my_plot_reduced_dim(spe, prefix = "spe_QC", var_type = "con", dimred = dim, my_var = .x, sufix = "GLM"))

    ## plot layer marker genes
   # purrr::walk(c("MBP", "PCP4", "RELN", "SNAP25", "RORB"), function(gene){
       ## my_plot_reduced_dim(spe, prefix = "spe_gene", var_type = "express", dimred = dim, my_var = gene, sufix = "GLM")
   # })
})

#### UMAP annotations ####

head(reducedDims(spe)$UMAP.HARMONY)
#            UMAP1      UMAP2
# [1,]  0.37745432  1.5477566
# [2,] -0.01491842  0.7254289
# [3,]  4.29859702  2.2481985
# [4,] -1.00731494  1.6420143
# [5,] -0.45739414  0.1788911
# [6,] -2.61999496 -1.6213338

outliers <- rownames(reducedDims(spe)$UMAP.HARMONY[reducedDims(spe)$UMAP.HARMONY[,"UMAP1"] >5,])
length(outliers)


spe$GLM_outlier <- spe$key %in% outliers

table(spe$GLM_outlier, spe$sample_id)
table(spe$GLM_outlier, spe$scran_discard)
#         TRUE  FALSE
# FALSE   5284 115394
# TRUE    1345    179

sample_ids <- sort(unique(spe$sample_id))
spatialLIBD::vis_grid_clus(
    spe = spe,
    clustervar = "GLM_outlier",
    pdf_file = here(plot_dir, "GLM_outlier_spot_plot-ALL.pdf"),
    sort_clust = FALSE,
    colors = c(`TRUE` = "blue", `FALSE` = "#CCCCCC40"),
    spatial = FALSE,
    point_size = 1,
    sample_order = sample_ids
)

walk(c("UMAP.HARMONY", "TSNE.HARMONY"), function(dim){

    ## categorical + color scheme
    walk2(c("GLM_outlier"),
          list(c(`TRUE` = "blue", `FALSE` = "#CCCCCC40")),
          ~my_plot_reduced_dim(spe,prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = "GLM", color_pal = .y))
    })

# slurmjobs::job_single('04_plot_harmony_reduced_dims', create_shell = TRUE, memory = '25G', command = "Rscript 04_plot_harmony_reduced_dims.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
