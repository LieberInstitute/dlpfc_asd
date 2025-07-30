library(here)
library(tidyverse)

sample_path = here(
    'code', '01b_spaceranger_clean_probset', 'sample-list-21-03.txt'
)
count_path = here('processed-data', '08_nuclear_counts', '%s.csv.gz')
plot_dir = here('plots', '08_nuclear_counts')

sample_ids = read_tsv(
    sample_path, col_names = FALSE, show_col_types = FALSE
)[[1]]

#   Read in nuclear counts for all samples as one tibble
count_df_list = list()
for (sample_id in sample_ids) {
    count_df_list[[sample_id]] = sprintf(count_path, sample_id) |>
        read_csv(show_col_types = FALSE) |>
        mutate(sample_id = sample_id)
}
count_df = do.call(rbind, count_df_list) |>
    mutate(sample_id = paste0('Br', str_extract(sample_id, '[0-9]{4}$')))

p = count_df |>
    group_by(sample_id) |>
    filter(num_nuclei_within <= quantile(num_nuclei_within, 0.95)) |>
    ungroup() |>
    ggplot(aes(x = sample_id, y = num_nuclei_within)) +
        geom_boxplot(outlier.shape = "none") +
        theme_bw(base_size = 20) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
pdf(file.path(plot_dir, 'nuclei_within_boxplot.pdf'), width = 10, height = 4)
print(p)
dev.off()
