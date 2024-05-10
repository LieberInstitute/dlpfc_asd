
library(tidyverse)
library(here)
library(ggrepel)
library(sessioninfo)


################################################################################
##                       1. Explore SpaceRanger outputs
################################################################################

#-------------------------------------------------------------------------------
#           1.1 Compare probe-based vs 3' Visium spaceranger outputs
#-------------------------------------------------------------------------------

these_metrics_path = here("processed-data", "01_spaceranger")
## Metrics from spatialDLPFC project to compare
spatial_dlpfc_metrics_path = "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rerun_spaceranger"
plot_dir = here("plots", "01_spaceranger", "compare_metrics_plots")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

## Form a vector of paths to the metrics summaries for each sample in this
## dataset and the spatialDLPFC dataset
these_metrics_paths = file.path(
    list.files(these_metrics_path, pattern = "^V", full.names = TRUE),
    "outs", "metrics_summary.csv"
)
spatial_dlpfc_metrics_paths = file.path(
    list.files(spatial_dlpfc_metrics_path, pattern = "^DLPFC", full.names = TRUE),
    "outs", "metrics_summary.csv"
)

## Read in summaries for each sample in this data and merge
these_metrics_list = list()
for (metrics_path in these_metrics_paths) {
    this_sample_id = basename(dirname(dirname(metrics_path)))

    these_metrics_list[[this_sample_id]] = read_csv(metrics_path, show_col_types = FALSE) |>
        mutate(sample_id = this_sample_id)
}
these_metrics = do.call(rbind, these_metrics_list)

## Read in summaries for each sample in the spatialDLPFC data and merge
spatial_dlpfc_metrics_list = list()
for (metrics_path in spatial_dlpfc_metrics_paths) {
    this_sample_id = basename(dirname(dirname(metrics_path)))

    spatial_dlpfc_metrics_list[[this_sample_id]] = read_csv(metrics_path, show_col_types = FALSE) |>
        mutate(sample_id = this_sample_id)
}
spatial_dlpfc_metrics = do.call(rbind, spatial_dlpfc_metrics_list)

## Explore how metrics overlap
message("Colnames only in spatialDLPFC:")
message(
    paste(
        setdiff(colnames(spatial_dlpfc_metrics), colnames(these_metrics)),
        sep = "\n"
    )
)
message("Colnames only in this data:")
message(
    paste(
        setdiff(colnames(these_metrics), colnames(spatial_dlpfc_metrics)),
        sep = "\n"
    )
)
message("Shared colnames:")
message(
    paste(
        intersect(colnames(these_metrics), colnames(spatial_dlpfc_metrics)),
        sep = "\n"
    )
)

## Subset to columns that are shared
these_metrics_merged = these_metrics[
    , colnames(these_metrics)[colnames(these_metrics) %in% colnames(spatial_dlpfc_metrics)]
]
spatial_dlpfc_metrics_merged = spatial_dlpfc_metrics[
    , colnames(these_metrics)[colnames(these_metrics) %in% colnames(spatial_dlpfc_metrics)]
]

## Merge into a single tibble and add a dataset label
metrics = rbind(
    these_metrics_merged |> mutate(data_source = "Probe-based"),
    spatial_dlpfc_metrics_merged |> mutate(data_source = "spatialDLPFC 3\'")
)

## Check all metrics in common
metrics_to_check = colnames(metrics)[-c(1,15,16)]


## Plots

## Label our samples
metrics$label <- apply(metrics, 1, function(x){if(x['data_source'] == "Probe-based"){x['sample_id']} else{NA}})

for (i in 1:length(metrics_to_check)) {
    pos <- position_jitter(width = 0.2, seed = 2)
    print(ggplot(metrics, mapping = aes(x = data_source, y = get(metrics_to_check[i]),
                                        color=data_source, label=label)) +
                    geom_boxplot(size = 0.2, outlier.shape = NA, color='black') +
                    geom_jitter(size = 1.5, position = pos) +
                    scale_color_manual(values = c("Probe-based"="mediumorchid1", "spatialDLPFC 3'"="lightsteelblue3")) +
                    geom_text_repel(size=2, color='black',
                               max.overlaps = Inf,
                               min.segment.length = 0,
                               box.padding = unit(0.55, "lines"),
                               position = pos,
                               point.padding = unit(0.0, "lines"),
                               force_pull = 1,
                               show.legend=FALSE) +
                    theme_bw() +
                    guides(color='none') +
                    labs(y = metrics_to_check[i]))
    ggsave(file.path(plot_dir, paste0(gsub(' ', '_', metrics_to_check[i]), '_3_vs_Probe_metrics.pdf')),
           height = 4, width = 4)
}

#grid.arrange(grobs=p, ncol=6)

# plot_grid(p[[1]], p[[2]], p[[3]], p[[4]], p[[5]], p[[6]],
#           p[[7]], p[[8]], p[[9]], p[[10]], p[[11]], p[[12]], p[[13]],
#           ncol=6, align='vh')







session_info()
