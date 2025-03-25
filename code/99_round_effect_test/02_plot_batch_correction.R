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
plot_dir <- here("plots", "99_round_effect_test")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

# data_dir <- here("processed-data", "02_build_spe", "01_preprocess_Harmony")
# if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### load data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "99_round_effect_test", "spe_postQC"))
spe

reducedDimNames(spe)

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe$Visium_Reagent <- ifelse(spe$sample_id %in% problematic_samples, "lot_2", "lot_1")
#spe$group <- as.factor(spe$group)
spe$kit
spe$round

colour_by_vars = c("sample_id", "Visium_Reagent", "round")
point_size = 0.2

Harmony_plot <- function(dimred, colour_by_vars, point_size = point_size) {
    # Open PDF file
    pdf_file <- paste0(dimred, "_PCA-ColByVars.pdf")
    pdf(file = here(plot_dir, pdf_file), width = 10, height = 10)

    for (colour_by_var in colour_by_vars) {
        # Create Plot 1: PCA/TSNE/UMAP, coloured by `colour_by_var`
        plot1 <- plotReducedDim(spe, dimred = dimred, colour_by = colour_by_var, point_size = point_size) +
            ggtitle(paste(dimred, "- Visualization (colored by", colour_by_var, ")")) +
            theme(plot.background = element_rect(fill = "white", color = "white"),  # White background
                  panel.background = element_rect(fill = "white", color = "white"))  # White panel bg

        # Create Plot 2: PCA/TSNE/UMAP, coloured by `colour_by_var` and facet by `sample_id`
        plot2_facet <- plotReducedDim(spe, dimred = dimred, colour_by = colour_by_var, point_size = point_size) +
            facet_wrap(~ spe$sample_id) +
            ggtitle(paste(dimred, "- Visualization (facet by sample_id, colored by", colour_by_var, ")")) +
            theme(plot.background = element_rect(fill = "white", color = "white"),  # White background
                  panel.background = element_rect(fill = "white", color = "white"))  # White panel bg

        # Arrange the two plots for the current colour_by variable
        plt_combined <- ggarrange(plot1, plot2_facet,
                  labels = c("A", "B"),
                  ncol = 1, nrow = 2)

        print(plt_combined)
    }

    # Close the PDF device
    dev.off()
}

# Call the function for different dimensions
dims <- c("HARMONY", "UMAP", "TSNE", "UMAP.HARMONY", "TSNE.HARMONY")
for (dim in dims) {
    Harmony_plot(dim, colour_by_vars, point_size)
}
