# Plot pca harmony reduced dim plots for Visium CytAssist data

library("SpatialExperiment")
library("here")
library("sessioninfo")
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


#### prep dirs ####
plot_dir <- here("plots", "04_spe_correct_cluster", "02_plot_uncorrected_reduced_dims")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# data_dir <- here("processed-data", "02_build_spe", "01_preprocess_Harmony")
# if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### load data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_postQC"))
spe


reducedDimNames(spe)
# [1] "10x_pca"  "10x_tsne" "10x_umap" "PCA_p1"   "PCA_p2"   "TSNE"     "UMAP"

point_size = 0.2
Harmony_plot <- function(dimred) {
    # Plot 1 GLM-PCA/TSNE/UMAP, coloured by sample
    plot1 <- plotReducedDim(spe, dimred = dimred, colour_by = "sample_id",point_size = point_size) +
        ggtitle(paste(dimred, "- Harmony Visualization Plot")) +
        theme(plot.background = element_rect(fill = "white", color = "white"),  # White background
              panel.background = element_rect(fill = "white", color = "white"))  # White panel bg
    
    # Plot 2 GLM-PCA/TSNE/UMAP, coloured by projection and using facet for each level of 'sample'
    plot2 <- plotReducedDim(spe, dimred = dimred, colour_by = "sample_id",point_size = point_size) +
        facet_wrap(~ spe$sample_id) +
        theme(plot.background = element_rect(fill = "white", color = "white"),  # White background
              panel.background = element_rect(fill = "white", color = "white"))  # White panel bg
    
    # Create a combined plot
    plt_all <- ggarrange(plot1, plot2, 
                         labels = c("A", "B"),
                         ncol = 1, nrow = 2)
    
    # Save combined plot to a file
    fn <- paste0(dimred, "_PCA-ColBySample.png")
    ggsave(plt_all, filename = here(plot_dir, fn), width = 7)
}


# Call the function for Harmony
Harmony_plot("HARMONY")
Harmony_plot("UMAP")
Harmony_plot("TSNE")
Harmony_plot("UMAP.HARMONY")
Harmony_plot("TSNE.HARMONY")


###################################################################
#Code adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/05_spe_correct_cluster/02_plot_uncorrected_reduced_dims.R
# Aug, 2024 - Louise Huuki-Myers
#### source plotting function ####
source(here("code", "04_spe_correct_cluster", "my_plot_reduced_dim.R"))
## swap rownames to gene names for plotting markers
rownames(spe) <- rowData(spe)$gene_name

#### Establish color schemes ####
load(here("processed-data", "project_colors.Rdata"), verbose = TRUE)

qc_colors<- c(
    "ss-outliers" = "#FF69B4",
    "scran-edge-low" = "#1E90FF",
    "scran-edge-high" = "#06F8EC",
    "scran-discard" = "#32CD32",
    "scran-low-lib-size" = "#FFD700",
    "scran-low-n-features" = "#FF8C00",
    "scran-high-mito" = "#8A2BE2",
    "manual-discard" = "brown",
    "out_tissue" ="black",
    "None" = "#CCCCCC40")
scran_colors <- c(`TRUE` = "red", `FALSE` = "#CCCCCC40")


walk(c("UMAP", "TSNE", "UMAP.HARMONY", "TSNE.HARMONY"), function(dim){

    sufix = "PCA_p1"

    ## categorical
    walk(c("sample_id", "slide"), ~my_plot_reduced_dim(spe, prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = sufix))

    ## categorical facet
    walk(c("sample_id", "slide"), ~my_plot_reduced_dim(spe, prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = sufix, facet = TRUE))

    ## categorical + color scheme
    walk2(c("qc_anno", "scran_discard"),
          list(qc_colors, scran_colors),
          ~my_plot_reduced_dim(spe,prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = sufix, color_pal = .y))
    
    ## categorical
    walk(c("ManualAnnotation", "BrNum"), ~my_plot_reduced_dim(spe, prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = sufix))
    
    
    ## continuous
    walk(c("Age", "race"),
         ~my_plot_reduced_dim(spe, prefix = "spe", var_type = "con", dimred = dim, my_var = .x, sufix = sufix))


    # ## continuous QC metrics
    walk(c("sum_umi", "sum_gene", "expr_chrM_ratio"),
         ~my_plot_reduced_dim(spe, prefix = "spe_QC", var_type = "con", dimred = dim, my_var = .x, sufix = sufix))

    # ## plot layer marker genes
    purrr::walk(c("MBP", "PCP4", "RELN", "SNAP25"), function(gene){
        my_plot_reduced_dim(spe, prefix = "spe_gene", var_type = "express", dimred = dim, my_var = gene, sufix = sufix)
    })
})


annotations <- unique(map_dfr(list.files(here("processed-data", "04_spe_correct_cluster","reduced_dim_anno"), full.names = TRUE), read.csv))

annotations |> dplyr::count(sample_id, ManualAnnotation)


annotations2 <- annotations |>
    mutate(ManualAnnotation_BrNum = paste(ManualAnnotation, sample_id)) |>
    as_tibble() |>
    column_to_rownames("spot_name") |>
    select(-sample_id)

annotations2 <- annotations2[colnames(spe), ]

colData(spe) <- cbind(colData(spe), annotations2)


walk(c("UMAP", "TSNE", "UMAP.HARMONY", "TSNE.HARMONY"), function(dim){

    sufix = "PCA_p1"

    # ## categorical
    walk(c("ManualAnnotation", "ManualAnnotation_BrNum"), ~my_plot_reduced_dim(spe, prefix = "spe", var_type = "cat", dimred = dim, my_var = .x, sufix = sufix))

})


sample_ids <- sort(unique(spe$sample_id))
spatialLIBD::vis_grid_clus(
    spe = spe,
    clustervar = "qc_anno_all",
    pdf_file = here(plot_dir, "UMAP_outlier_spot_plot-ALL.pdf"),
    sort_clust = FALSE,
    spatial = FALSE,
    point_size = 1,
    sample_order = sample_ids
)

# slurmjobs::job_single('02_plot_reduced_dims', create_shell = TRUE, memory = '25G', command = "Rscript 02_plot_reduced_dims.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
