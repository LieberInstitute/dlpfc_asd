## adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/962f8dbb3ee7101440263a1f090698118ac2073d/code/09_pseudoBulkDGE_Visium/03_covariate_analysis_Visium.R#L79-L118

library("spatialLIBD")
library("SingleCellExperiment")
library("tidyverse")
library("ggpubr")
library("ggrepel")
library("variancePartition")
library("ComplexHeatmap")
library("circlize")
library("here")
library("sessioninfo")


#### Variance Partition data ####

# List and filter Sp12 files
sp12_files <- list.files(here("processed-data", "06_differential_expression", "02_covariate_analysis", "post_drop"), pattern = "varPartition_summary", full.names = TRUE)

# Define a helper to read and label each file
read_and_label <- function(file) {
  df <- read.csv(file)
  df$SpD <- gsub(".csv", "", gsub("varPartition_summary_", "", basename(file)))
  return(df)
}
sp12_files
# Read and combine with labeling
varPart_sp12 <- map_dfr(sp12_files, read_and_label)


varPart_summary <- varPart_sp12 |> filter(metric == "Mean", name != "Residuals")

plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "post_drop")

varPart_heatmap <- function(my_form = "global", my_metric = "Mean"){

    varPart_summary_matrix <- varPart_summary |>
        filter(metric == my_metric, form == my_form,  name != "Residuals") |>
        select(SpD, name, value) |>
        pivot_wider(values_from = "value", names_from = "SpD") |>
        column_to_rownames("name") |>
        as.matrix()
    ## order by rowSums
    vp_metric_sum <- rowSums(varPart_summary_matrix)
    varPart_summary_matrix <- varPart_summary_matrix[order(vp_metric_sum, decreasing = TRUE), ]

    # return(varPart_summary_matrix)
    col_fun = colorRamp2(c(0, max(varPart_summary_matrix)), c("white", "red"))

    pdf(here(plot_dir,
        sprintf("rowSums_varPart_summary-%s-%s-Sp11.pdf", my_form, my_metric)
    ), height = 5, width = 10)
    print(
        Heatmap(
            varPart_summary_matrix,
            name = my_metric,
            col = col_fun,
            cluster_rows = FALSE,
            cluster_columns = TRUE,
            #column_title = "Variance Partition Summary",
            # Increase font size of row names
            row_names_gp = gpar(fontsize = 25),

            # Increase font size of column names
            column_names_gp = gpar(fontsize = 25),

            # Increase font size of the heatmap title
            #column_title_gp = gpar(fontsize = 22, fontface = "bold"),

            # Increase legend text
            heatmap_legend_param = list(
                title_gp = gpar(fontsize = 25, fontface = "bold"),
                labels_gp = gpar(fontsize = 22)
            ),
            # automatically calculate row name width
    row_names_max_width = max_text_width(rownames(varPart_summary_matrix), gp = gpar(fontsize = 25))
        )
    )
    dev.off()

}

## plot heatmaps
form_list_12 <- unique(varPart_summary$form)
walk(form_list_12, ~varPart_heatmap(my_form = .x, my_metric = "Mean"))

# form_list_16 <- unique(varPart_summary$form)
# walk(form_list_16, ~varPart_heatmap(my_form = .x, my_metric = "Mean"))
