##Manisha Barse March 2026
# QC mito ratio plots


library("spatialLIBD")
library("SingleCellExperiment")
library("scran")
library("BayesSpace")
library("ggplot2")
library("ggpubr")
library("ggrepel")
library("dplyr")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset")
#if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

#### Set up dirs ####
plot_dir <- here("plots", "06_differential_expression", "02_covariate_analysis", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

k=9
k_nice <- sprintf("%02d", k)  # Formatting k as two digits

# Load the data from the .rds file for current value of k
data_file <- file.path(data_dir, paste0("offset_summed_k", k_nice, ".rds"))

# Load the RDS file and extract relevant data
data <- readRDS(data_file)

    # Extract the relevant columns from the loaded data
plot_data <- as.data.frame(colData(data)) |>
    select(sample_id, age, diagnosis, layer_anno, nspots, sum_umi, expr_chrM_ratio, pmi)

##Mean std error

plot_summary <- plot_data |>
    group_by(layer_anno, diagnosis) |>
    summarise(
        mean_val = mean(expr_chrM_ratio),
        sd_val = sd(expr_chrM_ratio),
        n = n(),
        se_val = sd_val / sqrt(n),
        .groups = "drop"
    ) |>
    mutate(x = as.numeric(factor(layer_anno)))
#colorspace
# c("#7F4A4A", "#6B7C8B") ##Burgundy-brown vs Blue-grey
# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible

###############################################
## For LSIM figure 3, we want to flip the axes
###############################################
layer_order <- c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM")

plot_summary$layer_anno <- factor(plot_summary$layer_anno, levels = layer_order)

plot_line <- ggplot(
    plot_summary,
    aes(
        x = layer_anno,
        y = mean_val,
        color = diagnosis,
        fill = diagnosis,
        group = diagnosis
    )
) +
    
    geom_ribbon(
        aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
        alpha = 0.25,
        color = NA
    ) +
    
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    
    coord_flip() +
    
    scale_x_discrete(limits = rev(layer_order)) +
    
    scale_color_manual(values = c("#4F6980", "#B66353"),
        labels = c("NTC", "ASD")) +
    
    scale_fill_manual(values = c("#4F6980", "#B66353"),
        labels = c("NTC", "ASD")) +
    
    theme_bw() +
    
    xlab("Layer Label") +
    ylab("Mean MitoRatio") +
    
    theme(
        axis.text.x = element_text(size = 28, color = "black"),
        axis.text.y = element_text(size = 28, color = "black"),
        axis.title.x = element_text(size = 30, margin = margin(t = 10)),
        axis.title.y = element_text(size = 30, margin = margin(r = 10)),
        plot.title = element_text(size = 18),
        legend.title = element_blank(),
        legend.text = element_text(size = 28),
        legend.position = c(0.85, 0.1)
    )

# plot_line <- ggplot(plot_summary,
#   aes(x = x, y = mean_val, color = diagnosis, fill = diagnosis, group = diagnosis)
# ) +
# 
#   geom_ribbon(
#     aes(ymin = mean_val - se_val,
#         ymax = mean_val + se_val),
#     alpha = 0.25,
#     color = NA
#   ) +
# 
#   geom_line(linewidth = 1.2) +
#   geom_point(size = 3) +
# 
#   scale_x_continuous(
#     breaks = unique(plot_summary$x),
#     labels = unique(plot_summary$layer_anno)
#   ) +
# 
#   scale_color_manual(values = c("#4F6980", "#B66353"), labels = c("NTC", "ASD")) +
#   scale_fill_manual(values = c("#4F6980", "#B66353"), labels = c("NTC", "ASD")) +
# 
#   theme_bw() +
#   xlab("Layer Label") +
#   ylab("Mean MitoRatio") +
# 
#   theme(
#     axis.text.x = element_text(size = 28, vjust = 0.5, hjust = 0.5, color = "black"),
#     axis.text.y = element_text(size = 28, color = "black"),
#     axis.title.x = element_text(size = 30, margin = margin(t = 10)),
#     axis.title.y = element_text(size = 30, margin = margin(r = 10)),
#     plot.title  = element_text(size = 18),
#     legend.title = element_blank(),
#     legend.text  = element_text(size = 28),
#     legend.position = c(0.9, 0.9) ## legend position inside the box
#   )

ggsave(
    filename = here(plot_dir, paste0("expr_chrM_ratio_mean_SE_k", k_nice, ".pdf")),
    plot = plot_line, width = 7, height = 8)


p_values_mito <- compare_means(
    expr_chrM_ratio ~ diagnosis,
    data = plot_data,
    group.by = "layer_anno",
    method = "t.test"
)

library(lme4)
library(lmerTest)
message("Is there a global shift in mitochondrial ratio between NTC and ASD after accounting for differences among layers?")
fit <- lmer(
    expr_chrM_ratio ~ diagnosis + layer_anno + (1 | sample_id),
    data = plot_data
)
summary(fit) # diagnosisAutism  0.1608
anova(fit)
# Type III Analysis of Variance Table with Satterthwaite's method
#               Sum Sq    Mean Sq NumDF DenDF F value    Pr(>F)
# diagnosis  0.0005195 0.00051948     1    14  2.1933    0.1608
# layer_anno 0.0244400 0.00271555     9   135 11.4650 3.164e-13 ***

message("whether the lines behave differently across layers")
fit <- lmer(
    expr_chrM_ratio ~ diagnosis * layer_anno + (1 | sample_id),
    data = plot_data
)

anova(fit)


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()




# ####
# ## make it smooth()
# plot_line <- ggplot(plot_summary,
#   aes(x = x, y = mean_val, color = diagnosis, fill = diagnosis)
# ) +
#
#   geom_smooth(
#     method = "lm",   # smoother than lm spline
#     se = TRUE,
#     span = 0.8,
#     alpha = 0.25
#   ) +
#
#   geom_point(size = 3) +
#
#   scale_x_continuous(
#     breaks = unique(plot_summary$x),
#     labels = unique(plot_summary$BayesSpace)
#   ) +
#
#   scale_color_manual(values = c("blue", "red")) +
#   scale_fill_manual(values = c("blue", "red")) +
#
#   theme_bw() +
#   xlab("BayesSpace Domain") +
#   ylab("Mean expr_chrM_ratio")
#
# ggsave(
#   filename = here(plot_dir, paste0("expr_chrM_ratio_smmoth_mean_SE_k", k_nice, ".png")),
#   plot = plot_line, width = 12, height = 8)
#
#
#
#
# #####################
# ### IQR: median version
# #####################
#
# plot_summary <- plot_data |>
#   group_by(BayesSpace, diagnosis) |>
#   summarise(
#     median_val = median(expr_chrM_ratio),
#     ymin = quantile(expr_chrM_ratio, 0.25),   # lower quartile
#     ymax = quantile(expr_chrM_ratio, 0.75),   # upper quartile
#     .groups = "drop"
#   ) |>
#   mutate(x_pos = as.numeric(factor(BayesSpace)))
#
#
# plot_line <- ggplot(
#   plot_summary,
#   aes(x = x_pos, y = median_val,
#       color = diagnosis,
#       fill = diagnosis,
#       group = diagnosis)
# ) +
#
#   geom_ribbon(
#     aes(ymin = ymin, ymax = ymax),
#     alpha = 0.25,
#     color = NA
#   ) +
#
#   geom_line(linewidth = 1.2) +
#   geom_point(size = 3) +
#
#   scale_x_continuous(
#     breaks = unique(plot_summary$x_pos),
#     labels = unique(plot_summary$BayesSpace)
#   ) +
#
#   scale_fill_manual(values = c("blue", "red")) +
#   scale_color_manual(values = c("blue", "red")) +
#
#   theme_bw() +
#   xlab("BayesSpace Domain") +
#   ylab("Median expr_chrM_ratio")
#   #theme(legend.position = "bottom")
#
# ggsave(
#   filename = here(plot_dir, paste0("expr_chrM_ratio_median_line_k", k_nice, ".png")),
#   plot = plot_line, width = 12, height = 8
# )
#
# plot_smooth <- ggplot(
#   plot_summary,
#   aes(x = x_pos, y = median_val,
#       color = diagnosis,
#       fill = diagnosis)
# ) +
#
#   geom_smooth(
#     method = "lm",
#     se = TRUE,
#     alpha = 0.25
#   ) +
#
#   geom_point(size = 3) +
#
#   scale_x_continuous(
#     breaks = unique(plot_summary$x_pos),
#     labels = unique(plot_summary$BayesSpace)
#   ) +
#
#   scale_color_manual(values = c("blue", "red")) +
#   scale_fill_manual(values = c("blue", "red")) +
#
#   theme_bw() +
#   xlab("BayesSpace Domain") +
#   ylab("Median expr_chrM_ratio")
#
# ggsave(
#   filename = here(plot_dir, paste0("expr_chrM_ratio_lm_smooth_line_k", k_nice, ".png")),
#   plot = plot_smooth, width = 12, height = 8
# )
# ############################################
# ###### band plot #########
# ############################################
#
# # Summarize min and max per BayesSpace and diagnosis
# plot_summary <- plot_data |>
#     group_by(BayesSpace, diagnosis) |>
#     summarise(
#         ymin = min(expr_chrM_ratio),
#         ymax = max(expr_chrM_ratio),
#         .groups = "drop"
#     )
#
# # Optionally, add a small offset for better separation between bands
# plot_summary <- plot_summary |>
#     mutate(x_pos = as.numeric(factor(BayesSpace)))#+ ifelse(diagnosis == "Autism", -0.15, 0.15))
# plot_data <- plot_data |>
#     mutate(x_pos = as.numeric(factor(BayesSpace)) )
#
# # Create the band plot
# plot_band <- ggplot(plot_summary, aes(x = x_pos, color = diagnosis, fill = diagnosis)) +
#     geom_ribbon(aes(ymin = ymin, ymax = ymax), alpha = 0.3, color = NA) +  # the "band"
#     geom_line(aes(y = ymin), linewidth = 1.2) + #linetype = "dashed") +  # optional lower bound line
#     geom_line(aes(y = ymax), linewidth = 1.2) + #linetype = "dashed") +  # optional upper bound line
#     # Sample points
#     geom_point(data = plot_data,
#         aes(x = x_pos, y = expr_chrM_ratio, color = diagnosis), size = 2)+
#     # Sample_id labels
#     geom_text(data = plot_data,
#         aes(x = x_pos, y = expr_chrM_ratio, label = sample_id, color = diagnosis),
#         size = 2, vjust = -0.5, hjust = 0.5) +
#     scale_x_continuous(breaks = 1:length(unique(plot_data$BayesSpace)),
#         labels = unique(plot_data$BayesSpace)) +
#     scale_fill_manual(values = c("blue", "red")) +
#     scale_color_manual(values = c("blue", "red")) +
#     ylab("expr_chrM_ratio") +
#     xlab("BayesSpace Domain") +
#     theme_bw() +
#     theme(legend.position = "bottom")
#
# ggsave(filename = here(plot_dir,
#     paste0("expr_chrM_ratio_bandplot_k", k_nice, ".png")),
#     plot = plot_band, width = 12, height = 8)
