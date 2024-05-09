
library(tidyverse)
library(here)
library(sessioninfo)


################################################################################
##                       1. Explore spaceranger outputs
################################################################################

#-------------------------------------------------------------------------------
#             1.1 Compare probe vs 3' Visium spaceranger outputs
#-------------------------------------------------------------------------------

these_metrics_path = here("processed-data", "01_spaceranger")
## Metrics from spatialDLPFC project to compare
spatial_dlpfc_metrics_path = "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rerun_spaceranger"
plot_dir = here("plots", "01_spaceranger", "compare_metric_plots")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

#   Form a vector of paths to the metrics summaries for each sample in this
#   dataset and the spatialDLPFC dataset
these_metrics_paths = file.path(
    list.files(these_metrics_path, pattern = "^V", full.names = TRUE),
    "outs", "metrics_summary.csv"
)
spatial_dlpfc_metrics_paths = file.path(
    list.files(spatial_dlpfc_metrics_path, pattern = "^DLPFC", full.names = TRUE),
    "outs", "metrics_summary.csv"
)

#   Read in summaries for each sample in this data and merge
these_metrics_list = list()
for (metrics_path in these_metrics_paths) {
    this_sample_id = basename(dirname(dirname(metrics_path)))

    these_metrics_list[[this_sample_id]] = read_csv(metrics_path, show_col_types = FALSE) |>
        mutate(sample_id = this_sample_id)
}
these_metrics = do.call(rbind, these_metrics_list)

#   Read in summaries for each sample in the spatialDLPFC data and merge
spatial_dlpfc_metrics_list = list()
for (metrics_path in spatial_dlpfc_metrics_paths) {
    this_sample_id = basename(dirname(dirname(metrics_path)))

    spatial_dlpfc_metrics_list[[this_sample_id]] = read_csv(metrics_path, show_col_types = FALSE) |>
        mutate(sample_id = this_sample_id)
}
spatial_dlpfc_metrics = do.call(rbind, spatial_dlpfc_metrics_list)

#   Explore how metrics overlap
message("Colnames only in spatialDLPFC:")
message(
    paste(
        setdiff(colnames(spatial_dlpfc_metrics), colnames(these_metrics)),
        collapse = ", "
    )
)
message("Colnames only in this data:")
message(
    paste(
        setdiff(colnames(these_metrics), colnames(spatial_dlpfc_metrics)),
        collapse = ", "
    )
)
message("Shared colnames:")
message(
    paste(
        intersect(colnames(these_metrics), colnames(spatial_dlpfc_metrics)),
        collapse = ", "
    )
)

#   Subset to columns that are shared
these_metrics_merged = these_metrics[
    , colnames(these_metrics)[colnames(these_metrics) %in% colnames(spatial_dlpfc_metrics)]
]
spatial_dlpfc_metrics_merged = spatial_dlpfc_metrics[
    , colnames(these_metrics)[colnames(these_metrics) %in% colnames(spatial_dlpfc_metrics)]
]

#   Merge into a single tibble and add a dataset label
metrics = rbind(
    these_metrics_merged |> mutate(data_source = "new_data"),
    spatial_dlpfc_metrics_merged |> mutate(data_source = "spatialDLPFC")
)

metrics_to_check = c(
    "Mean Reads per Spot", "Median UMI Counts per Spot", "Sequencing Saturation"
)
for (metric_name in metrics_to_check) {
    p = ggplot(metrics, mapping = aes(x = data_source, y = get(metric_name))) +
        geom_boxplot(outlier.shape = NA) +
        geom_jitter() +
        labs(y = metric_name)

    pdf(
        file.path(
            plot_dir,
            paste0(str_replace_all(metric_name, ' ', '_'), '.pdf')
        )
    )
    print(p)
    dev.off()
}

session_info()
