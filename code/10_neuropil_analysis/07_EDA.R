## this script is to check the mito ratio
#adapted from https://github.com/LieberInstitute/dlpfc_asd/blob/main/code/06_differential_expression/02e_covariate_QC_check.R 

library("spatialLIBD")
library("HDF5Array")
library("scater")
library("tidyr")
library("dplyr")
library("scuttle")
library("edgeR")
library("readxl")
library("ggrepel")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "10_neuropil_analysis", "01_pseudobulk_neu_postdrop")

plot_dir <- here("plots", "10_neuropil_analysis", "07_EDA")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)


# Load the rds file and extract relevant data
data <- readRDS(here(input_dir, "summed_k_neuropil.rds"))

    # Extract the relevant columns from the loaded data
plot_data <- as.data.frame(colData(data)) |>
    select(sample_id, age, diagnosis, Layer, nspots, sum_umi, expr_chrM_ratio)

##Mean std error

plot_summary <- plot_data |>
  group_by(Layer, diagnosis) |>
  summarise(
    mean_val = mean(expr_chrM_ratio),
    sd_val = sd(expr_chrM_ratio),
    n = n(),
    se_val = sd_val / sqrt(n),
    .groups = "drop"
  ) |>
  mutate(x = as.numeric(factor(Layer)))
#colorspace
# c("#7F4A4A", "#6B7C8B") ##Burgundy-brown vs Blue-grey
# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
plot_line <- ggplot(plot_summary,
  aes(x = x, y = mean_val, color = diagnosis, fill = diagnosis, group = diagnosis)
) +

  geom_ribbon(
    aes(ymin = mean_val - se_val,
        ymax = mean_val + se_val),
    alpha = 0.25,
    color = NA
  ) +

  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +

  scale_x_continuous(
    breaks = unique(plot_summary$x),
    labels = unique(plot_summary$Layer)
  ) +

  scale_color_manual(values = c("#4F6980", "#B66353"), labels = c("NTC", "ASD")) +
  scale_fill_manual(values = c("#4F6980", "#B66353"), labels = c("NTC", "ASD")) +

  theme_bw() +
  xlab("Layer Label") +
  ylab("Mean Mito Ratio") +

  theme(
    axis.text.x = element_text(size = 28, vjust = 0.5, hjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 28, color = "black"),
    axis.title.x = element_text(size = 30, margin = margin(t = 10)),
    axis.title.y = element_text(size = 30, margin = margin(r = 10)),
    plot.title  = element_text(size = 18),
    legend.title = element_blank(),
    legend.text  = element_text(size = 28),
    legend.position = c(0.9, 0.9) ## legend position inside the box
  )

ggsave(
  filename = here(plot_dir, "neuropil_expr_chrM_ratio_mean_SE.pdf"),
  plot = plot_line, width = 12, height = 8)
