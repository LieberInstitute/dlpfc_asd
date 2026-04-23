#   Create boxplots by sample of each type of nuclear count

library(here)
library(tidyverse)
library(sessioninfo)

sample_path = here(
    'code', '01c_spaceranger_final_dataset', 'sample-map.tsv'
)
#count_path = here('processed-data', '08_nuclear_counts', '%s.csv.gz')
dir_path <- here("processed-data", "08_nuclear_counts")

files <- list.files(
  dir_path,
  pattern = "\\.csv\\.gz$",
  full.names = TRUE
)

file_info <- file.info(files)

# keep latest 16 files
n <- 16
latest_files <- rownames(file_info)[
  order(file_info$mtime, decreasing = TRUE)[1:n]
]

sample_ids_from_files <- basename(latest_files) |>
  str_remove("\\.csv\\.gz$")

# named vector: sample_id -> file path
count_path <- setNames(latest_files, sample_ids_from_files)

plot_dir = here('plots', '08_nuclear_counts')

sample_ids = read_tsv(
    sample_path, col_names = FALSE, show_col_types = FALSE
)[[1]]

sample_boxplot = function(count_df, var_name, filename) {
    #   Get a sensible upper bound for the y-axis
    upper_bound = count_df |>
        group_by(sample_id) |>
        summarize(
            q1 = quantile(!!sym(var_name), 0.25),
            q3 = quantile(!!sym(var_name), 0.75),
            whisker_max = 2.5 * q3 - 1.5 * q1
        ) |>
        pull(whisker_max) |>
        max()

    p = ggplot(count_df, aes(x = sample_id, y = !!sym(var_name))) +
        geom_boxplot(outlier.shape = NA) +
        theme_bw(base_size = 20) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
        coord_cartesian(ylim = c(0, upper_bound)) +
        labs(x = 'Donor ID')

    pdf(file.path(plot_dir, filename), width = 10, height = 4)
    print(p)
    dev.off()
}

#   Read in nuclear counts for all samples
count_df_list <- lapply(names(count_path), function(sample_id) {

  read_csv(
    count_path[[sample_id]],
    show_col_types = FALSE
  ) |>
    mutate(sample_id = sample_id)

})
count_df <- bind_rows(count_df_list)

count_df = do.call(rbind, count_df_list) |>
    mutate(sample_id = paste0('Br', str_extract(sample_id, '[0-9]{4}$')))

#   Boxplots for both types of nuclear counts
sample_boxplot(count_df, 'num_nuclei_within', 'nuclei_within_boxplot.pdf')
sample_boxplot(count_df, 'num_nuclei_intersect', 'nuclei_intersect_boxplot.pdf')

#   Compute some summary statistics by sample for plotting
count_df = count_df |>
    pivot_longer(
        cols = matches('^num_nuclei'), names_to = 'predicate',
        values_to = 'num_nuclei', names_prefix = 'num_nuclei_'
    ) |>
    group_by(sample_id, predicate) |>
    summarize(
        max_nuclei = max(num_nuclei), prop_zero_nuclei = mean(num_nuclei == 0)
    )

#   Boxplot of max nuclei present in each sample
p = ggplot(count_df, aes(x = predicate, y = max_nuclei)) +
    geom_boxplot() +
    theme_bw(base_size = 20) +
    labs(x = 'Nuclear Count Type', y = 'Max Nuclei Count')
pdf(file.path(plot_dir, 'max_nuclei_boxplot.pdf'))
print(p)
dev.off()

#   Boxplot of proportion of zero nuclei present in each sample
p = ggplot(count_df, aes(x = predicate, y = prop_zero_nuclei)) +
    geom_boxplot() +
    coord_cartesian(ylim = c(0, 1)) +
    theme_bw(base_size = 20) +
    labs(x = 'Nuclear Count Type', y = 'Proportion of Zero Nuclei')
pdf(file.path(plot_dir, 'prop_zero_nuclei_boxplot.pdf'))
print(p)
dev.off()

session_info()
