library("spatialLIBD")
library("tidyverse")
library("scran")
library("scater")
library("here")
library("sessioninfo")
library("patchwork")
library("ggridges")

## https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/02_build_spe/05_QC_spe.R


#### set up dirs, load spe ####
plot_dir <- here("plots", "02_build_spe", "04_QC_spe")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "02_build_spe", "04_QC_spe")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

## load spe
spe <- readRDS(here("processed-data", "02_build_spe", "02_spe_raw_qc.rds"))
colnames(colData(spe))
dim(spe)


#spe_qc <- readRDS(here("processed-data", "02_build_spe", "spe_qc.rds"))

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe)
}
#Removing spots without counts for spe
#[1] 18515 73016


pd <- as.data.frame(colData(spe))
#pd2 <- as.data.frame(colData(spe_qc))
#pd3 <- pd |> left_join(pd2)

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

ggsave(qc_ggridge_sum_umi_in, filename = here(plot_dir, "spe_asd_ggridge_in-sum_umi.png"), height = 12)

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

ggsave(qc_ggridge_expr_chrM_ratio_in, filename = here(plot_dir, "spe_asd_ggridge_in-expr_chrM_ratio_umi.png"), height = 12)

ggsave(qc_ggridge_sum_umi_in +
           qc_ggridge_sum_gene_in +
           qc_ggridge_expr_chrM_ratio_in,
       filename = here(plot_dir, "spe_asd_ggridge_in.png"),
       height = 12, width = 12)

#### Spot Sweeper Data ####
message(Sys.time(), "- Add Spot Sweeper Data")

spotsweeper_data <- read.csv(here("processed-data", "02_build_spe", "03_SpotSweeper", "SpotSweeper_data_all.csv"), row.names = 1)

head(spotsweeper_data)

pd <- pd|> left_join(spotsweeper_data)
message("dimensions of pd after adding SpotSweeper data")
dim(pd)
#[1] 54911    43


pd |>
    filter(in_tissue) |>
    count(scran_discard, local_outliers) |>
    mutate(percent = 100*n/sum(n))
#   scran_discard local_outliers     n    percent
# 1          TRUE          FALSE  4396  8.8829615
# 2          TRUE           TRUE    80  0.1616554
# 3         FALSE          FALSE 44937 90.8038312
# 4         FALSE           TRUE    75  0.1515519

pd <- pd |>
    mutate(scran_qc_anno = factor(ifelse(as.logical(pd$scran_discard), "scran-discard", "scran-None")),
        ss_qc_anno = factor(ifelse(pd$local_outliers, "ss-outliers", "ss-None")),
        drop = pd$local_outliers)

colnames(pd)

pd |>  count(ManualAnnotation)
#   ManualAnnotation     n
# 1               NA 54911
## discarding ManualAnnotation, filling with data below

pd$ManualAnnotation <- NULL

#### Read Manual Annotations ####
message(Sys.time(), "- Add Manual Discard Annotation")

# Read the manual annotations CSV
manual_annotations <- list.files(here("processed-data","02_build_spe", "04_QC_spe"), full.names = TRUE, pattern = "^spatialLIBD_.*\\.csv$") |>
  map_dfr(read.csv) |>
  filter(!is.na(ManualAnnotation)) |>  # Exclude NA annotations
  mutate(ManualAnnotation = case_when(
    grepl("discard", ManualAnnotation, ignore.case = TRUE) ~ "Manual Discard",
    TRUE ~ ManualAnnotation  # Preserve other annotations if applicable
  )) |>
  select(sample_id,spot_name, ManualAnnotation) |>
  as.data.frame()

manual_annotations |> count(sample_id, ManualAnnotation)
#   sample_id ManualAnnotation   n
# 1    Br2371   Manual Discard 472
# 2    Br5558   Manual Discard 109
# 3    Br8218   Manual Discard 864
# 4    Br8580   Manual Discard 278


manual_annotations$key <- paste(manual_annotations$spot_name, manual_annotations$sample_id, sep = "_")


# # Perform similar join operation as in qc_anno_clean to include data from pd
# manual_annotations_clean <- manual_annotations |>
#   group_by(sample_id, spot_name) |>
#   #arrange(desc(file)) |>
#   slice(1) |> ## select most recent annotations if there are more than one for a spot
#   select(sample_id, spot_name, key, ManualAnnotation) |>
#   left_join(pd |>
#               select(sample_id, key = key, in_tissue, scran_low_lib_size_edge, scran_discard)) |>
#   filter(in_tissue) |>
#   as.data.frame()

# Merge manual annotations into pd
pd <- pd |>
  left_join(manual_annotations)


pd |> count(ManualAnnotation)

# Update qc_anno_all to include manual annotations
pd <- pd %>%
  mutate(qc_anno_all = case_when(
    !is.na(ManualAnnotation) & ManualAnnotation == "Manual Discard" ~ "manual-discard",  # Prioritize manual discard
    #is.na(ManualAnnotation) & in_tissue ~ "None",  # Handle NA values for ManualAnnotation, set to "None" if in_tissue is TRUE
    as.logical(local_outliers) ~ "ss-outliers",
    as.logical(scran_high_lib_size_edge) ~ "scran-edge-high",
    as.logical(scran_low_lib_size_edge) ~ "scran-edge-low",
    as.logical(scran_discard) ~ "scran-discard",
    #as.logical(scran_low_lib_size) ~ "scran-low-lib-size",
    #as.logical(scran_low_n_features) ~ "scran-low-n-features",
    #as.logical(scran_high_subsets_Mito_percent) ~ "scran-high-mito",
    !in_tissue ~ NA,
    TRUE ~ "None"  # Label spots with no annotations as "none"
  ))

# Check unique values in qc_anno_all
unique(pd$qc_anno_all)
# [1] NA               "None"           "scran-discard"  "scran-edge"
# [5] "ss-outliers"    "manual-discard"

pd |> count(qc_anno_all, in_tissue)

pd |>
    filter(in_tissue) |>
    count(drop) |>
    mutate(percent = 100*n/sum(spe$in_tissue))
#    drop     n    percent
# 1 FALSE 49333 99.6867928
# 2  TRUE   155  0.3132072



pd|> count(in_tissue, qc_anno_all)


###after adding manual annotations####
#   in_tissue    qc_anno_all     n
# 1     FALSE           <NA>  5423
# 2      TRUE           None 44937
# 3      TRUE manual-discard  1723
# 4      TRUE  scran-discard  2489
# 5      TRUE     scran-edge   211
# 6      TRUE    ss-outliers   128

pd |> count(in_tissue, ManualAnnotation, scran_qc_anno, ss_qc_anno, drop)
#   in_tissue ManualAnnotation scran_qc_anno  ss_qc_anno  drop     n
# 1     FALSE             <NA>          <NA>        <NA>    NA  5423
# 2      TRUE   Manual Discard scran-discard     ss-None FALSE  1696
# 3      TRUE   Manual Discard scran-discard ss-outliers  TRUE    27
# 4      TRUE             <NA> scran-discard     ss-None FALSE  2700
# 5      TRUE             <NA> scran-discard ss-outliers  TRUE    53
# 6      TRUE             <NA>    scran-None     ss-None FALSE 44937
# 7      TRUE             <NA>    scran-None ss-outliers  TRUE    75


spe$local_outliers <- pd$local_outliers
spe$scran_qc_anno <- pd$scran_qc_anno
spe$ss_qc_anno <- pd$ss_qc_anno
spe$qc_anno_all <- pd$qc_anno_all
spe$ManualAnnotation <- pd$ManualAnnotation
spe$drop<- pd$drop

qc_colors <- c(`ss-out_edge` = "#06F8EC",
               `scran-out_edge` = "#87BBFF",
               out_edge = "#097FE0",
               `ss-fold` = "#91FA11",
               `scran-fold` = "#05F8A3",
               fold = "#4BA402",
               `ss-out_tissue` ="#FFCAD4",
               `scran-out_tissue` ="#FB9D88",
               out_tissue ="#F24018",
               `ss-tail` = "#FFF899",
               `scran-tail` = "#EDDD00",
               tail = "#FE7215",
               `ss-vessel` ="#FD6092",
               `scran-vessel` ="#FA73E6",
               vessel ="#BB1EF4",
               `scran-edge` = "brown",
               `ss-None` = "white",
               `scran-None` = "black",
               None = "grey50")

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
    "None" = "grey70")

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

# median_qc_metrics <- pd |>
#     filter(in_tissue) |>
#     select(sample_id, sum_umi, sum_gene, expr_chrM_ratio) |>
#     pivot_longer(!c(sample_id), names_to = "metric", values_to = "value") |>
#     group_by(sample_id, metric) |>
#     summarise(median = median(value, na.rm = TRUE), .groups = "drop") # Handle NAs
#
# median_qc_metrics$metric <- as.factor(median_qc_metrics$metric)
#
# median_qc_metrics_boxplot <- median_qc_metrics |>
#     ggplot(aes(x="", y = median)) +
#     geom_boxplot(outlier.shape = NULL) +
#     geom_point() +
#     facet_wrap(~metric, scales = "free_y")+
#     theme(axis.text.x = element_blank())+
#     labs(x="Metric", y="Median")
#
# ggsave(median_qc_metrics_boxplot, filename = here(plot_dir, "median_qc_metrics_boxplot.png"), height = 5)

pd_qc <- pd %>%
  filter(in_tissue, ManualAnnotation != "Manual Discard" & !drop)


table(pd_qc$sample_id.x)
##just !drop
# Br2239 Br2371 Br2701 Br5311 Br5558 Br5572 Br5586 Br6197 Br8218 Br8545 Br8580
#   4037   4844   3937   4237   4266   4728   4777   4464   4443   4645   4881

# also remove manual discard
# Br2239 Br2371 Br2701 Br5311 Br5558 Br5572 Br5586 Br6197 Br8218 Br8545 Br8580
#   4037   4372   3937   4237   4164   4728   4777   4464   3582   4645   4620

# median_PostQC_metrics <- pd_qc |>
#     select(sample_id, sum_umi, sum_gene, expr_chrM_ratio) |>
#     pivot_longer(!c(sample_id), names_to = "metric", values_to = "value") |>
#     group_by(sample_id, metric) |>
#     summarise(median_postQC = median(value)) |>
#     left_join(median_qc_metrics |> rename(median_preQC = median))
#
# median_PostQC_metrics |>
#     mutate(diff = median_postQC - median_preQC) |>
#     group_by(metric) |>
#     summarise(mean(diff))
# #
# # # A tibble: 3 × 2
# #   metric          `mean(diff)`
# #   <chr>                  <dbl>
# # 1 expr_chrM_ratio   -0.0000419
# # 2 sum_gene           4.41
# # 3 sum_umi           16.7
#
#
# median_PostQC_metrics_boxplot <- median_PostQC_metrics |>
#     pivot_longer(!c(sample_id, metric), names_to = "QC", values_to = "median", names_prefix = "median_") |>
#     mutate(QC = factor(QC, levels = c("preQC", "postQC"))) |>
#     ggplot(aes(x = QC, y = median)) +
#     geom_boxplot(outlier.shape = NULL) +
#     geom_point() +
#     geom_line(aes(group = sample_id), color = "skyblue") +
#     facet_wrap(~metric, scales = "free_y")
#
# ggsave(median_PostQC_metrics_boxplot, filename = here(plot_dir, "median_PostQC_metrics_boxplot.png"), height = 7, width = 9)

#saveRDS(spe, file = here("processed-data", "02_build_spe", "QC_spe_raw_app1.rds"))


message("QCed total spots: ", ncol(spe))

message("QCed spot summary: ")
sample_in_tissue <- table(spe$sample_id[spe$in_tissue])
sort(sample_in_tissue)
in_tissue_spots <- map(unique(spe$sample_id), ~ summary(spe$in_tissue[spe$sample_id == .x] == TRUE))
in_tissue_spots_F <- sum(as.numeric(sapply(in_tissue_spots, "[[", 2)))
in_tissue_spots_T <- sum(as.numeric(sapply(in_tissue_spots, "[[", 3)))

summary(as.integer(sample_in_tissue))

##spe_post_qc <- spe[,pd_post_qc$key] index errror


# Extract the colData from spe
col_data <- colData(spe)

# Apply the filter using base R indexing
filtered_indices <- with(col_data,
                          in_tissue &
                          (ManualAnnotation != "Manual Discard" | is.na(ManualAnnotation)) & !drop & !is.na((scran_high_lib_size_edge)))

# Subset the spe object using the filtered indices
spe_filtered <- spe[, filtered_indices]

# Check the filtered columns
colnames(colData(spe_filtered))
dim(spe_filtered)
#[1] 18514 47637

message("QCed total spots: ", ncol(spe))

message(Sys.time(), "- Save QCed SPE")
saveRDS(spe_filtered, file = here("processed-data", "02_build_spe", "04_QC_spe.rds"))


#saveRDS(spe, file = here("processed-data", "02_build_spe", "QC_spe_raw_app.rds"))

#spe_qc_app<- readRDS(here("processed-data", "02_build_spe", "QC_spe_raw_app.rds"))
## Drop images we don't really use in the app
imgData(spe) <- imgData(spe)[
    !imgData(spe)$image_id %in% c("hires", "detected", "aligned"),]

message(Sys.time(), "- Save Raw SPE with QC for spatialLIBD app:")
saveRDS(spe, file = here("processed-data", "02_build_spe", "QC_spe_raw_app.rds"))
unique(spe$ManualAnnotation)

# slurmjobs::job_single('05_QC_spe', create_shell = TRUE, memory = '25G', command = "Rscript 05_QC_spe.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

# ─ Session info ─────────────────────────────────────────────────────────────────────────────────────────
#  setting  value
#  version  R version 4.4.0 Patched (2024-05-22 r86590)
#  os       Rocky Linux 9.4 (Blue Onyx)
#  system   x86_64, linux-gnu
#  ui       X11
#  language (EN)
#  collate  en_US.UTF-8
#  ctype    en_US.UTF-8
#  tz       US/Eastern
#  date     2024-11-26
#  pandoc   3.1.13 @ /jhpce/shared/community/core/conda_R/4.4/bin/pandoc
#
# ─ Packages ─────────────────────────────────────────────────────────────────────────────────────────────
#  package              * version   date (UTC) lib source
#  abind                  1.4-8     2024-09-12 [1] CRAN (R 4.4.0)
#  AnnotationDbi          1.68.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  AnnotationHub          3.14.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  attempt                0.3.1     2020-05-03 [2] CRAN (R 4.4.0)
#  beachmat               2.22.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  beeswarm               0.4.0     2021-06-01 [2] CRAN (R 4.4.0)
#  benchmarkme            1.0.8     2022-06-12 [2] CRAN (R 4.4.0)
#  benchmarkmeData        1.0.4     2020-04-23 [2] CRAN (R 4.4.0)
#  Biobase              * 2.66.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocFileCache          2.14.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocGenerics         * 0.52.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocIO                 1.16.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocManager            1.30.25   2024-08-28 [1] CRAN (R 4.4.0)
#  BiocNeighbors          2.0.0     2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocParallel           1.40.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocSingular           1.22.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  BiocVersion            3.20.0    2024-10-21 [1] Bioconductor 3.20 (R 4.4.0)
#  Biostrings             2.74.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  bit                    4.5.0     2024-09-20 [1] CRAN (R 4.4.0)
#  bit64                  4.5.2     2024-09-22 [1] CRAN (R 4.4.0)
#  bitops                 1.0-9     2024-10-03 [1] CRAN (R 4.4.0)
#  blob                   1.2.4     2023-03-17 [2] CRAN (R 4.4.0)
#  bluster                1.16.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  brio                   1.1.5     2024-04-24 [2] CRAN (R 4.4.0)
#  bslib                  0.8.0     2024-07-29 [2] CRAN (R 4.4.0)
#  cachem                 1.1.0     2024-05-16 [2] CRAN (R 4.4.0)
#  cli                    3.6.3     2024-06-21 [2] CRAN (R 4.4.0)
#  cluster                2.1.6     2023-12-01 [3] CRAN (R 4.4.0)
#  codetools              0.2-20    2024-03-31 [3] CRAN (R 4.4.0)
#  colorout             * 1.3-1     2024-09-23 [1] Github (jalvesaq/colorout@910592d)
#  colorspace             2.1-1     2024-07-26 [2] CRAN (R 4.4.0)
#  config                 0.3.2     2023-08-30 [2] CRAN (R 4.4.0)
#  cowplot                1.1.3     2024-01-22 [2] CRAN (R 4.4.0)
#  crayon                 1.5.3     2024-06-20 [2] CRAN (R 4.4.0)
#  curl                   6.0.1     2024-11-14 [1] CRAN (R 4.4.0)
#  data.table             1.16.2    2024-10-10 [1] CRAN (R 4.4.0)
#  DBI                    1.2.3     2024-06-02 [2] CRAN (R 4.4.0)
#  dbplyr                 2.5.0     2024-03-19 [2] CRAN (R 4.4.0)
#  DelayedArray           0.32.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  devtools             * 2.4.5     2022-10-11 [2] CRAN (R 4.4.0)
#  digest                 0.6.37    2024-08-19 [1] CRAN (R 4.4.0)
#  doParallel             1.0.17    2022-02-07 [2] CRAN (R 4.4.0)
#  dotCall64              1.2       2024-10-04 [1] CRAN (R 4.4.0)
#  dplyr                * 1.1.4     2023-11-17 [2] CRAN (R 4.4.0)
#  dqrng                  0.4.1     2024-05-28 [2] CRAN (R 4.4.0)
#  DT                     0.33      2024-04-04 [2] CRAN (R 4.4.0)
#  edgeR                  4.4.0     2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  ellipsis               0.3.2     2021-04-29 [2] CRAN (R 4.4.0)
#  ExperimentHub          2.14.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  fansi                  1.0.6     2023-12-08 [2] CRAN (R 4.4.0)
#  farver                 2.1.2     2024-05-13 [2] CRAN (R 4.4.0)
#  fastmap                1.2.0     2024-05-15 [2] CRAN (R 4.4.0)
#  fields                 16.3      2024-09-30 [1] CRAN (R 4.4.0)
#  filelock               1.0.3     2023-12-11 [2] CRAN (R 4.4.0)
#  forcats              * 1.0.0     2023-01-29 [2] CRAN (R 4.4.0)
#  foreach                1.5.2     2022-02-02 [2] CRAN (R 4.4.0)
#  fs                     1.6.5     2024-10-30 [1] CRAN (R 4.4.0)
#  generics               0.1.3     2022-07-05 [2] CRAN (R 4.4.0)
#  GenomeInfoDb         * 1.42.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  GenomeInfoDbData       1.2.13    2024-11-26 [1] Bioconductor
#  GenomicAlignments      1.42.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  GenomicRanges        * 1.58.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  ggbeeswarm             0.7.2     2023-04-29 [2] CRAN (R 4.4.0)
#  ggplot2              * 3.5.1     2024-04-23 [2] CRAN (R 4.4.0)
#  ggrepel                0.9.6     2024-09-07 [1] CRAN (R 4.4.0)
#  ggridges             * 0.5.6     2024-01-23 [2] CRAN (R 4.4.0)
#  glue                   1.8.0     2024-09-30 [1] CRAN (R 4.4.0)
#  golem                  0.5.1     2024-08-27 [1] CRAN (R 4.4.0)
#  gridExtra              2.3       2017-09-09 [2] CRAN (R 4.4.0)
#  gtable                 0.3.6     2024-10-25 [1] CRAN (R 4.4.0)
#  here                 * 1.0.1     2020-12-13 [2] CRAN (R 4.4.0)
#  hms                    1.1.3     2023-03-21 [2] CRAN (R 4.4.0)
#  htmltools              0.5.8.1   2024-04-04 [2] CRAN (R 4.4.0)
#  htmlwidgets            1.6.4     2023-12-06 [2] CRAN (R 4.4.0)
#  httpuv                 1.6.15    2024-03-26 [2] CRAN (R 4.4.0)
#  httr                   1.4.7     2023-08-15 [2] CRAN (R 4.4.0)
#  igraph                 2.1.1     2024-10-19 [1] CRAN (R 4.4.0)
#  IRanges              * 2.40.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  irlba                  2.3.5.1   2022-10-03 [2] CRAN (R 4.4.0)
#  iterators              1.0.14    2022-02-05 [2] CRAN (R 4.4.0)
#  jquerylib              0.1.4     2021-04-26 [2] CRAN (R 4.4.0)
#  jsonlite               1.8.9     2024-09-20 [1] CRAN (R 4.4.0)
#  KEGGREST               1.46.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  labeling               0.4.3     2023-08-29 [2] CRAN (R 4.4.0)
#  later                  1.4.0     2024-11-26 [1] CRAN (R 4.4.0)
#  lattice                0.22-6    2024-03-20 [3] CRAN (R 4.4.0)
#  lazyeval               0.2.2     2019-03-15 [2] CRAN (R 4.4.0)
#  lifecycle              1.0.4     2023-11-07 [2] CRAN (R 4.4.0)
#  limma                  3.62.1    2024-11-03 [1] Bioconductor 3.20 (R 4.4.0)
#  locfit                 1.5-9.10  2024-06-24 [2] CRAN (R 4.4.0)
#  lubridate            * 1.9.3     2023-09-27 [2] CRAN (R 4.4.0)
#  magick                 2.8.5     2024-09-20 [1] CRAN (R 4.4.0)
#  magrittr               2.0.3     2022-03-30 [2] CRAN (R 4.4.0)
#  maps                   3.4.2.1   2024-11-10 [1] CRAN (R 4.4.0)
#  Matrix                 1.7-1     2024-10-18 [1] CRAN (R 4.4.0)
#  MatrixGenerics       * 1.18.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  matrixStats          * 1.4.1     2024-09-08 [1] CRAN (R 4.4.0)
#  memoise                2.0.1     2021-11-26 [2] CRAN (R 4.4.0)
#  metapod                1.14.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  mime                   0.12      2021-09-28 [2] CRAN (R 4.4.0)
#  miniUI                 0.1.1.1   2018-05-18 [2] CRAN (R 4.4.0)
#  munsell                0.5.1     2024-04-01 [2] CRAN (R 4.4.0)
#  paletteer              1.6.0     2024-01-21 [2] CRAN (R 4.4.0)
#  patchwork            * 1.3.0     2024-09-16 [1] CRAN (R 4.4.0)
#  pillar                 1.9.0     2023-03-22 [2] CRAN (R 4.4.0)
#  pkgbuild               1.4.5     2024-10-28 [1] CRAN (R 4.4.0)
#  pkgconfig              2.0.3     2019-09-22 [2] CRAN (R 4.4.0)
#  pkgload                1.4.0     2024-06-28 [2] CRAN (R 4.4.0)
#  plotly                 4.10.4    2024-01-13 [2] CRAN (R 4.4.0)
#  png                    0.1-8     2022-11-29 [2] CRAN (R 4.4.0)
#  profvis                0.4.0     2024-09-20 [1] CRAN (R 4.4.0)
#  promises               1.3.1     2024-11-26 [1] CRAN (R 4.4.0)
#  purrr                * 1.0.2     2023-08-10 [2] CRAN (R 4.4.0)
#  R6                     2.5.1     2021-08-19 [2] CRAN (R 4.4.0)
#  rappdirs               0.3.3     2021-01-31 [2] CRAN (R 4.4.0)
#  RColorBrewer           1.1-3     2022-04-03 [2] CRAN (R 4.4.0)
#  Rcpp                   1.0.13-1  2024-11-02 [1] CRAN (R 4.4.0)
#  RCurl                  1.98-1.16 2024-07-11 [2] CRAN (R 4.4.0)
#  readr                * 2.1.5     2024-01-10 [2] CRAN (R 4.4.0)
#  rematch2               2.1.2     2020-05-01 [2] CRAN (R 4.4.0)
#  remotes                2.5.0     2024-03-17 [2] CRAN (R 4.4.0)
#  restfulr               0.0.15    2022-06-16 [2] CRAN (R 4.4.0)
#  rjson                  0.2.23    2024-09-16 [1] CRAN (R 4.4.0)
#  rlang                  1.1.4     2024-06-04 [2] CRAN (R 4.4.0)
#  rprojroot              2.0.4     2023-11-05 [2] CRAN (R 4.4.0)
#  Rsamtools              2.22.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  RSQLite                2.3.8     2024-11-17 [1] CRAN (R 4.4.0)
#  rstudioapi             0.17.1    2024-10-22 [1] CRAN (R 4.4.0)
#  rsvd                   1.0.5     2021-04-16 [2] CRAN (R 4.4.0)
#  rtracklayer            1.66.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  S4Arrays               1.6.0     2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  S4Vectors            * 0.44.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  sass                   0.4.9     2024-03-15 [2] CRAN (R 4.4.0)
#  ScaledMatrix           1.14.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  scales                 1.3.0     2023-11-28 [2] CRAN (R 4.4.0)
#  scater               * 1.34.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  scran                * 1.34.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  scuttle              * 1.16.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  sessioninfo          * 1.2.2     2021-12-06 [2] CRAN (R 4.4.0)
#  shiny                  1.9.1     2024-08-01 [2] CRAN (R 4.4.0)
#  shinyWidgets           0.8.7     2024-09-23 [1] CRAN (R 4.4.0)
#  SingleCellExperiment * 1.28.1    2024-11-10 [1] Bioconductor 3.20 (R 4.4.0)
#  spam                   2.11-0    2024-10-03 [1] CRAN (R 4.4.0)
#  SparseArray            1.6.0     2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  SpatialExperiment    * 1.16.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  spatialLIBD          * 1.18.0    2024-11-07 [1] Bioconductor 3.20 (R 4.4.0)
#  statmod                1.5.0     2023-01-06 [2] CRAN (R 4.4.0)
#  stringi                1.8.4     2024-05-06 [2] CRAN (R 4.4.0)
#  stringr              * 1.5.1     2023-11-14 [2] CRAN (R 4.4.0)
#  SummarizedExperiment * 1.36.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  testthat             * 3.2.1.1   2024-04-14 [2] CRAN (R 4.4.0)
#  tibble               * 3.2.1     2023-03-20 [2] CRAN (R 4.4.0)
#  tidyr                * 1.3.1     2024-01-24 [2] CRAN (R 4.4.0)
#  tidyselect             1.2.1     2024-03-11 [2] CRAN (R 4.4.0)
#  tidyverse            * 2.0.0     2023-02-22 [2] CRAN (R 4.4.0)
#  timechange             0.3.0     2024-01-18 [2] CRAN (R 4.4.0)
#  tzdb                   0.4.0     2023-05-12 [2] CRAN (R 4.4.0)
#  UCSC.utils             1.2.0     2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  urlchecker             1.0.1     2021-11-30 [2] CRAN (R 4.4.0)
#  usethis              * 3.1.0     2024-11-26 [1] CRAN (R 4.4.0)
#  utf8                   1.2.4     2023-10-22 [2] CRAN (R 4.4.0)
#  vctrs                  0.6.5     2023-12-01 [2] CRAN (R 4.4.0)
#  vipor                  0.4.7     2023-12-18 [2] CRAN (R 4.4.0)
#  viridis                0.6.5     2024-01-29 [2] CRAN (R 4.4.0)
#  viridisLite            0.4.2     2023-05-02 [2] CRAN (R 4.4.0)
#  withr                  3.0.2     2024-10-28 [1] CRAN (R 4.4.0)
#  XML                    3.99-0.17 2024-06-25 [2] CRAN (R 4.4.0)
#  xtable                 1.8-4     2019-04-21 [2] CRAN (R 4.4.0)
#  XVector                0.46.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#  yaml                   2.3.10    2024-07-26 [2] CRAN (R 4.4.0)
#  zlibbioc               1.52.0    2024-10-29 [1] Bioconductor 3.20 (R 4.4.0)
#
#  [1] /users/mbarse/R/4.4
#  [2] /jhpce/shared/community/core/conda_R/4.4/R/lib64/R/site-library
#  [3] /jhpce/shared/community/core/conda_R/4.4/R/lib64/R/library
#
# ────────────────────────────────────────────────────────────────────────────────────────────────────────




