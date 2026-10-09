# Load required libraries
library(ggplot2)
library(gridExtra)
library(pdftools)
library(magick)
library(grid)

plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "test_probeset")

# List PDF files matching pattern
pdf_files <- list.files(path = plot_dir, pattern = "CCA_Sp12D.*\\.pdf$", full.names = TRUE)

# Sort the file list (optional, if needed)
pdf_files <- sort(pdf_files)

# Output file
output_file <- here(plot_dir,"combined_CCA_Sp12D_plots.pdf")

# Convert each PDF to an image (only first page)
plot_grobs <- lapply(pdf_files, function(file) {
  img <- image_read_pdf(file, density = 150)
  rasterGrob(as.raster(img), interpolate = TRUE)
})
# Open PDF device (adjust size as needed based on number of rows)
num_plots <- length(plot_grobs)
num_rows <- ceiling(num_plots / 4)
# Open PDF device (adjust height per number of rows)
pdf(output_file, width = 8, height = num_rows * 2)  # smaller height per row = less vertical spacing

# Arrange with minimal spacing
grid.arrange(
  grobs = plot_grobs,
  ncol = 4,
  top = NULL,
  bottom = NULL,
  left = NULL,
  right = NULL,
  padding = unit(0.5, "line")  # tighter spacing
)

# Close the PDF device
dev.off()



# List all matching PNG files
png_files <- list.files(path = plot_dir, pattern = "VarPartition_violin_covars_i_Sp12D.*\\.png$", full.names = TRUE)
png_files <- sort(png_files)

# Convert each PNG to rasterGrob
plot_grobs <- lapply(png_files, function(file) {
  img <- png::readPNG(file)
  rasterGrob(img, interpolate = TRUE)
})

# Output PDF file
output_file <- here(plot_dir,"combined_VarPartition_violin_covars_i_Sp12D_plots.pdf")

# Layout: calculate required number of rows
num_plots <- length(plot_grobs)
num_rows <- ceiling(num_plots / 4)

# Open PDF device
pdf(output_file, width = 14, height = num_rows * 2.8)  # Adjust height for tighter layout

# Arrange plots on one page
grid.arrange(
  grobs = plot_grobs,
  ncol = 4,
  padding = unit(0.1, "line")  # minimal spacing between plots
)

# Close PDF device
dev.off()

#################

plot_dir <- here("plots", "06_differential_expression", "04_explore_expr_variability", "test_probeset")

# Regex pattern: Sp12D followed by 2 digits, then the rest of the filename
pattern <- "Sp16D\\d{2}_test_probeset_spe_pseudo_gene_explanatory_vars\\.pdf$"

# List all matching files
pdf_files <- list.files(path = plot_dir, pattern = pattern, full.names = TRUE)
pdf_files <- sort(pdf_files)

# Convert each PDF to a raster image grob
plot_grobs <- lapply(pdf_files, function(file) {
  img <- image_read_pdf(file, density = 150)
  rasterGrob(as.raster(img), interpolate = TRUE)
})

# Output file
output_file <- here(plot_dir,"combined_test_probeset_spe_pseudo_gene_explanatory_vars_k16.pdf")

# Layout settings
num_plots <- length(plot_grobs)
num_rows <- ceiling(num_plots / 4)

# Open PDF device with tighter layout
pdf(output_file, width = 14, height = num_rows * 2.8)  # Adjust height per row

# Arrange all plots in a grid (4 per row)
grid.arrange(
  grobs = plot_grobs,
  ncol = 4,
  padding = unit(0.1, "line")  # Less spacing between plots
)

# Close the device
dev.off()
