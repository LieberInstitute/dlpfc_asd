library("spatialLIBD")
library("tidyverse")
library("scran")
library("scater")
library("here")
library("sessioninfo")
library("patchwork")
library("ggridges")

## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/02_build_spe/05_QC_spe.R


#### set up dirs, load spe ####
plot_dir <- here("plots", "02_build_spe", "04_QC_spe", "final_dataset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "02_build_spe", "04_QC_spe", "final_dataset")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

## load spe
spe <- readRDS(here("processed-data", "02_build_spe", "02_scran_exploratory_QC", "final_dataset", "02_final_spe_raw_qc.rds"))
colnames(colData(spe))
dim(spe)

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe)
}
#Removing spots without counts for spe
#[1] 18022 79871

pd <- as.data.frame(colData(spe))

sample_order = sort(unique(spe$sample_id))

#### ggridge plots ####
qc_ggridge_sum_umi <- pd |>
    ggplot(aes(x = sum_umi, y= sample_id, fill = in_tissue, color = in_tissue)) +
    geom_density_ridges(quantile_lines = TRUE,
                        alpha = .5)  +
    scale_fill_manual(values = c(`TRUE` = "grey20", `FALSE` = "darkorange")) +
    scale_color_manual(values = c(`TRUE` = "grey20", `FALSE` = "darkorange"))+
    theme(legend.position = "bottom")

ggsave(qc_ggridge_sum_umi, filename = here(plot_dir, "spe_asd_ggridge-sum_umi.png"), height = 12)

qc_ggridge_sum_gene <- pd |>
    ggplot(aes(x = sum_gene, y= sample_id, fill = in_tissue, color = in_tissue)) +
    geom_density_ridges(quantile_lines = TRUE,
                        alpha = .5)  +
    scale_fill_manual(values = c(`TRUE` = "grey20", `FALSE` = "darkorange")) +
    scale_color_manual(values = c(`TRUE` = "grey20", `FALSE` = "darkorange"))+
    theme(legend.position = "bottom")

ggsave(qc_ggridge_sum_gene, filename = here(plot_dir, "spe_asd_ggridge-sum_gene.png"), height = 12)

qc_ggridge_expr_chrM_ratio <- pd |>
    ggplot(aes(x = expr_chrM_ratio, y= sample_id, fill = in_tissue, color = in_tissue)) +
    geom_density_ridges(quantile_lines = TRUE,
                        alpha = .5)  +
    scale_fill_manual(values = c(`TRUE` = "grey20", `FALSE` = "darkorange")) +
    scale_color_manual(values = c(`TRUE` = "grey20", `FALSE` = "darkorange")) +
    theme(legend.position = "bottom")

ggsave(qc_ggridge_expr_chrM_ratio, filename = here(plot_dir, "spe_asd_ggridge-expr_chrM_ratio.png"), height = 12)

ggsave(qc_ggridge_sum_umi + theme(legend.position = "None")+
           qc_ggridge_sum_gene + theme(axis.title.y=element_blank(),axis.text.y=element_blank(), legend.position = "bottom") +
           qc_ggridge_expr_chrM_ratio  + theme(axis.title.y=element_blank(),axis.text.y=element_blank(), legend.position = "None"),
       filename = here(plot_dir, "spe_asd_ggridge.png"),
       height = 12, width = 12)

## in tissue
qc_ggridge_sum_umi_in <- pd |>
    filter(in_tissue) |>
    ggplot(aes(x = sum_umi, y= sample_id)) +
    geom_density_ridges(quantile_lines = TRUE,
                        alpha = .5)

ggsave(
    qc_ggridge_sum_umi_in,
    filename = here(plot_dir, "spe_asd_ggridge_in-sum_umi.png"),
    height = 12
)

qc_ggridge_sum_gene_in <- pd |>
    filter(in_tissue) |>
    ggplot(aes(x = sum_gene, y= sample_id)) +
    geom_density_ridges(quantile_lines = TRUE,
                        alpha = .5)

ggsave(qc_ggridge_sum_gene_in, filename = here(plot_dir, "spe_asd_ggridge_in-sum_gene.png"), height = 12)

qc_ggridge_expr_chrM_ratio_in <- pd |>
    filter(in_tissue) |>
    ggplot(aes(x = expr_chrM_ratio, y= sample_id)) +
    geom_density_ridges(quantile_lines = TRUE,
                        alpha = .5)

ggsave(
    qc_ggridge_expr_chrM_ratio_in,
    filename = here(plot_dir, "spe_asd_ggridge_in-expr_chrM_ratio_umi.png"),
    height = 12
)

ggsave(qc_ggridge_sum_umi_in +
           qc_ggridge_sum_gene_in +
           qc_ggridge_expr_chrM_ratio_in,
       filename = here(plot_dir, "spe_asd_ggridge_in.png"),
       height = 12, width = 12)

#### Spot Sweeper Data ####
message(Sys.time(), "- Add Spot Sweeper Data")

spotsweeper_data <- read.csv(
    here(
        "processed-data",
        "02_build_spe",
        "03_SpotSweeper",
        "final_dataset",
        "SpotSweeper_data_all_both_dir.csv"
    ),
    row.names = 1
)

head(spotsweeper_data)
anyNA(spotsweeper_data)
dim(spotsweeper_data)

pd <- pd|> left_join(spotsweeper_data)
message("dimensions of pd after adding SpotSweeper data")
dim(pd)
#[1] 79871    44


pd |>
    filter(in_tissue) |>
    count(scran_discard, local_outliers) |>
    mutate(percent = 100*n/sum(n))
#   scran_discard local_outliers     n    percent
# 1          TRUE          FALSE  5932  8.1101404
# 2          TRUE           TRUE   114  0.1558591
# 3         FALSE          FALSE 66943 91.5234541
# 4         FALSE           TRUE   154  0.2105465

pd <- pd |>
    mutate(scran_qc_anno = factor(ifelse(as.logical(pd$scran_discard), "scran-discard", "scran-None")),
        ss_qc_anno = factor(ifelse(pd$local_outliers, "ss-outliers", "ss-None")),
        drop = pd$local_outliers)

colnames(pd)

pd |>  count(ManualAnnotation)
#   ManualAnnotation     n
# 1               NA 79871

pd$ManualAnnotation <- NULL

#### Read Manual Annotations ####
message(Sys.time(), "- Add Manual Discard Annotation")

# Read the manual annotations CSV
manual_annotations <- list.files(
    here("processed-data", "02_build_spe", "04_QC_spe"),
    full.names = TRUE,
    pattern = "^spatialLIBD_.*\\.csv$"
) |>
    map_dfr(read.csv) |>
    filter(!is.na(ManualAnnotation)) |>  # Exclude NA annotations
    mutate(ManualAnnotation = case_when(
        grepl("discard", ManualAnnotation, ignore.case = TRUE) ~ "Manual Discard",
        TRUE ~ ManualAnnotation  # Preserve other annotations if applicable
    )) |>
    select(sample_id, spot_name, ManualAnnotation) |>
    as.data.frame()

# manual_annotations <- manual_annotations |>
#     filter(sample_id != "Br5558")         ## no ManualAnnotation in the final dataset

manual_annotations |> count(sample_id, ManualAnnotation)
#   sample_id ManualAnnotation   n
# 1    Br2708   Manual Discard 901
# 2    Br8007   Manual Discard 741
# 3    Br8218   Manual Discard 864
# 4    Br8469   Manual Discard 484
# 5    Br8580   Manual Discard 278

manual_annotations$key <- paste(manual_annotations$spot_name, manual_annotations$sample_id, sep = "_")
## since the last round of manual annotation included duplicate spots that were also low lib size edge (bad domain)
manual_annotations <- manual_annotations |> distinct(sample_id, key, .keep_all = TRUE)

# Merge manual annotations into pd
pd <- pd |> left_join(manual_annotations)


pd |> count(ManualAnnotation)
#   ManualAnnotation     n
# 1   Manual Discard  3268
# 2             <NA> 76603

# Update qc_anno_all to include manual annotations
pd <- pd |>
  mutate(qc_anno_all = case_when(
    !is.na(ManualAnnotation) & ManualAnnotation == "Manual Discard" ~ "manual-discard",  # Prioritize manual discard
    #is.na(ManualAnnotation) & in_tissue ~ "None",  # Handle NA values for ManualAnnotation, set to "None" if in_tissue is TRUE
    as.logical(local_outliers) ~ "ss-outliers",
    as.logical(scran_high_lib_size_edge) ~ "scran-edge-high",
    #as.logical(scran_low_lib_size_edge) ~ "scran-edge-low",
    #as.logical(scran_discard) ~ "scran-discard",
    #as.logical(scran_low_lib_size) ~ "scran-low-lib-size",
    #as.logical(scran_low_n_features) ~ "scran-low-n-features",
    #as.logical(scran_high_subsets_Mito_percent) ~ "scran-high-mito",
    !in_tissue ~ NA,
    TRUE ~ "None"  # Label spots with no annotations as "none"
  ))

# Check unique values in qc_anno_all
unique(pd$qc_anno_all)
# [1] NA                "None"            "scran-edge-high" "ss-outliers"
# [5] "scran-discard"   "scran-edge-low"  "manual-discard"

pd |> count(qc_anno_all, in_tissue)
#       qc_anno_all in_tissue     n
# 1            None      TRUE 64972
# 2  manual-discard      TRUE  3268
# 3   scran-discard      TRUE  3255
# 4 scran-edge-high      TRUE  1638
# 5  scran-edge-low      TRUE   445
# 6     ss-outliers      TRUE   235
# 7            <NA>     FALSE  6058

pd |>
    filter(in_tissue) |>
    count(drop) |>
    mutate(percent = 100*n/sum(spe$in_tissue))
#    drop     n    percent
# 1 FALSE 73544 99.6355656
# 2  TRUE   269  0.3644344



pd|> count(in_tissue, qc_anno_all)
###after adding manual annotations####
#   in_tissue     qc_anno_all     n
# 1     FALSE            <NA>  6058
# 2      TRUE            None 64972
# 3      TRUE  manual-discard  3268
# 4      TRUE   scran-discard  3255
# 5      TRUE scran-edge-high  1638
# 6      TRUE  scran-edge-low   445
# 7      TRUE     ss-outliers   235


pd |> count(in_tissue, ManualAnnotation, scran_qc_anno, ss_qc_anno, drop)
#   in_tissue ManualAnnotation scran_qc_anno  ss_qc_anno  drop     n
# 1     FALSE             <NA>          <NA>        <NA>    NA  6058
# 2      TRUE   Manual Discard scran-discard     ss-None FALSE  2611
# 3      TRUE   Manual Discard scran-discard ss-outliers  TRUE    32
# 4      TRUE   Manual Discard    scran-None     ss-None FALSE   623
# 5      TRUE   Manual Discard    scran-None ss-outliers  TRUE     2
# 6      TRUE             <NA> scran-discard     ss-None FALSE  3716
# 7      TRUE             <NA> scran-discard ss-outliers  TRUE    87
# 8      TRUE             <NA>    scran-None     ss-None FALSE 66594
# 9      TRUE             <NA>    scran-None ss-outliers  TRUE   148

pd <- pd |>
  mutate(qc_anno_drop = case_when(
    #is.na(ManualAnnotation) & in_tissue ~ "None",  # Handle NA values for ManualAnnotation, set to "None" if in_tissue is TRUE
    as.logical(local_outliers) ~ "ss-outliers",
    as.logical(scran_high_lib_size_edge) ~ "scran-edge-high",
    !is.na(ManualAnnotation) & ManualAnnotation == "Manual Discard" ~ "manual-discard",  # Prioritize manual discard
    !in_tissue ~ NA,
    TRUE ~ "None"  # Label spots with no annotations as "none"
  ))

spe$local_outliers <- pd$local_outliers
spe$scran_qc_anno <- pd$scran_qc_anno
spe$ss_qc_anno <- pd$ss_qc_anno
spe$qc_anno_all <- pd$qc_anno_all
spe$ManualAnnotation <- pd$ManualAnnotation
spe$drop<- pd$drop
spe$qc_anno_drop<- pd$qc_anno_drop

short_qc_colors<- c(
    "ss-outliers" = "#FF69B4",
    "scran-edge-low" = "#1E90FF",
    "scran-edge-high" = "#06F8EC",
    "scran-discard" = "#32CD32",
    "scran-low-lib-size" = "#FFD700",
    "scran-low-n-features" = "#FF8C00",
    "scran-high-mito" = "#8A2BE2",
    "manual-discard" = "brown",
    "out_tissue" ="black",
    "None" = "grey50")

pdf(here(plot_dir, "spe_asd_QC_annotations_all.pdf"))
map(sample_order,
    ~vis_clus(
        spe = spe,
        sampleid = .x,
        point_size = 1.5,
        clustervar = "qc_anno_all",
        colors = short_qc_colors
    ))
dev.off()

spe_filtered <- spe[, spe$in_tissue != FALSE]
spe_filtered$qc_anno_drop <- recode(
    spe_filtered$qc_anno_drop,
    "ss-outliers" = "local_outliers",
    "manual-discard" = "ManualAnnotation",
    "None" = "spots retained",
    "scran-edge-high" = "scran_edge_high"
)
table(spe_filtered$qc_anno_drop)
  # local_outliers ManualAnnotation  scran_edge_high   spots retained
  #            235             3268             1638            68672
colData(spe_filtered)$qc_anno_drop <- factor(
    colData(spe_filtered)$qc_anno_drop,
    levels = c(
        "spots retained",
        "ManualAnnotation",
        "scran_edge_high",
        "local_outliers"
    )
)
paper_qc_colors<- c(
    "local_outliers" = "brown4",
    "scran_edge_high" = "black",
    "ManualAnnotation" = "orange",
    "spots retained" = "grey50")

vis_grid_clus(
    spe = spe_filtered,
    clustervar = "qc_anno_drop",
    colors = paper_qc_colors,
    point_size = 2,
    guide_point_size = 4, #for legend
    pdf_file = here(plot_dir, "QC_spotplot_all.pdf"),
   # legend.text = element_text(size = 20)
)
library(purrr)
library(patchwork)

# ## return_plots=TRUE
# p_list <- vis_grid_clus(
#     spe = spe_filtered,
#     clustervar = "qc_anno_drop",
#     colors = paper_qc_colors,
#     point_size = 1.2,
#     guide_point_size = 4,
#     return_plots = TRUE
# )

p_list <- map(sample_order, \(sid) {
    vis_clus(
        spe = spe_filtered,
        sampleid = sid,
        clustervar = "qc_anno_drop",
        colors = paper_qc_colors,
        point_size = 1.2,#1.25,
        guide_point_size = 4
    ) +
    theme(
        legend.text = element_text(size = 20)
    )
})
names(p_list) <- sample_order
# Add sample labels on the left
p_list2 <- Map(
    function(p, nm) {
        p +
            labs(title = NULL, tag = nm) +
            theme(
                plot.tag = element_text(size = 26, angle=90), #face = "bold"
                plot.tag.position = c(0.03, 0.5)  # left-center, closer to panel
            )
    },
    p_list,
    names(p_list)
)
p_grid <- wrap_plots(p_list2) +
    plot_layout(guides = "collect") +
    theme(legend.position = "right", legend.text = element_text(size = 30))
ggsave(
    here(plot_dir, "QC_spotplot_all1.pdf"),
    p_grid,
    width = 24,
    height = 16
)


median_qc_metrics <- pd |>
    filter(in_tissue) |>
    select(sample_id, sum_umi, sum_gene, expr_chrM_ratio) |>
    pivot_longer(!c(sample_id), names_to = "metric", values_to = "value") |>
    group_by(sample_id, metric) |>
    summarise(median = median(value, na.rm = TRUE), .groups = "drop") # Handle NAs

median_qc_metrics$metric <- as.factor(median_qc_metrics$metric)

median_qc_metrics_boxplot <- median_qc_metrics |>
    ggplot(aes(x="", y = median)) +
    geom_boxplot(outlier.shape = NULL) +
    geom_point() +
    facet_wrap(~metric, scales = "free_y")+
    theme(axis.text.x = element_blank())+
    labs(x="Metric", y="Median")

ggsave(median_qc_metrics_boxplot, filename = here(plot_dir, "median_qc_metrics_boxplot.png"), height = 5)

pd_qc <- pd |>
    filter(in_tissue,
        is.na(ManualAnnotation) |
            ManualAnnotation != "Manual Discard" & !drop & !is.na(!drop))

table(pd_qc$sample_id) #.x)
##just !drop
# Br2239 Br2371 Br2701 Br5311 Br5558 Br5572 Br5586 Br6197 Br8218 Br8545 Br8580
#   4037   4844   3937   4237   4266   4728   4777   4464   4443   4645   4881

# also remove manual discard
# Br2239 Br2371 Br2701 Br5311 Br5558 Br5572 Br5586 Br6197 Br8218 Br8545 Br8580
#   4037   4372   3937   4237   4164   4728   4777   4464   3582   4645   4620

median_PostQC_metrics <- pd_qc |>
    select(sample_id, sum_umi, sum_gene, expr_chrM_ratio) |>
    pivot_longer(!c(sample_id), names_to = "metric", values_to = "value") |>
    group_by(sample_id, metric) |>
    summarise(median_postQC = median(value)) |>
    left_join(median_qc_metrics |> rename(median_preQC = median))

median_PostQC_metrics |>
    mutate(diff = median_postQC - median_preQC) |>
    group_by(metric) |>
    summarise(mean(diff))

# # # A tibble: 3 × 2
# #   metric          `mean(diff)`
# #   <chr>                  <dbl>
# # 1 expr_chrM_ratio   -0.0000419
# # 2 sum_gene           4.41
# # 3 sum_umi           16.7


median_PostQC_metrics_boxplot <- median_PostQC_metrics |>
    pivot_longer(!c(sample_id, metric), names_to = "QC", values_to = "median", names_prefix = "median_") |>
    mutate(QC = factor(QC, levels = c("preQC", "postQC"))) |>
    ggplot(aes(x = QC, y = median)) +
    geom_boxplot(outlier.shape = NULL) +
    geom_point() +
    geom_line(aes(group = sample_id), color = "skyblue") +
    facet_wrap(~metric, scales = "free_y")

ggsave(median_PostQC_metrics_boxplot, filename = here(plot_dir, "median_PostQC_metrics_boxplot.png"), height = 7, width = 9)


message("QCed total spots: ", ncol(spe))

message("QCed spot summary: ")
sample_in_tissue <- table(spe$sample_id[spe$in_tissue])
sort(sample_in_tissue)
in_tissue_spots <- map(unique(spe$sample_id), ~ summary(spe$in_tissue[spe$sample_id == .x] == TRUE))
in_tissue_spots_F <- sum(as.numeric(sapply(in_tissue_spots, "[[", 2)))
in_tissue_spots_T <- sum(as.numeric(sapply(in_tissue_spots, "[[", 3)))

summary(as.integer(sample_in_tissue))

# Extract the colData from spe
col_data <- colData(spe)

# Apply the filter using base R indexing
filtered_indices <- with(col_data,
                          in_tissue &
                          (ManualAnnotation != "Manual Discard" | is.na(ManualAnnotation)) & !drop & (scran_high_lib_size_edge == FALSE))

# Subset the spe object using the filtered indices
spe_filtered <- spe[, filtered_indices]

# Check the filtered columns
colnames(colData(spe_filtered))
dim(spe_filtered)
#[1] 18022 67823

message("QCed total spots: ", ncol(spe))

message(Sys.time(), "- Save QCed SPE")
saveRDS(spe_filtered, file = here(data_dir, "04_QC_final_spe.rds"))

## Drop images we don't really use in the app
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),]

message(Sys.time(), "- Save Raw SPE with QC for spatialLIBD app:")
saveRDS(spe, file = here(data_dir, "QC_final_spe_raw_app.rds"))
unique(spe$ManualAnnotation)

#==============================================================
# Poor quality samples to remove
# samples_to_remove <- c("Br2371", "Br5311")
# keep_samples <- !colData(spe)$sample_id %in% samples_to_remove
# spe <- spe[, keep_samples] #using low res images

# Verify that the samples have been removed
# table(colData(spe)$sample_id)
# Br1204 Br2239 Br2701 Br2708 Br5558 Br5572 Br5586 Br6197 Br6279 Br8007 Br8218
#   4261   4037   3937   3886   4164   4802   4777   4464   4781   3993   3582
# Br8469 Br8545 Br8580
#   4441   4645   4620

# saveRDS(spe, file = here("processed-data", "02_build_spe", "04_QC_spe_14.rds"))
#==============================================================


# slurmjobs::job_single('04_QC_spe', create_shell = TRUE, memory = '25G', command = "Rscript 04_QC_spe.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
