library("ggplot2")
library("SpotSweeper")
library("spatialLIBD")
library("purrr")
library("here")
library("sessioninfo")
library("ggpubr")

## code adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/ad7546fddf48d4047bbc95ab7c980961ac0a3549/code/02_build_spe/04_SpotSweeper.R

plot_dir <- here("plots", "02_build_spe", "03_SpotSweeper", "final_dataset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "02_build_spe", "03_SpotSweeper", "final_dataset")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)


set.seed(20241105)
spe <- readRDS(here("processed-data", "02_build_spe", "final_dataset", "spe_raw.rds"))

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe)
}

# drop out-of-tissue spots
table(spe$in_tissue)
# FALSE  TRUE
# 6728 73143

#select the in tissue spots
spe <- spe[, spe$in_tissue]

colnames(colData(spe))

dim(spe)
#[1] 18022 73143

cat("Spots in tissue:", dim(spe)[2], "\n")
#Spots in tissue: 73143

lobstr::obj_size(spe)
# 5.96 GB

#### Spot sweeper ####
# library size
## =========for low sum_umi outliers=====================================
# message(Sys.time(), "Local Outliers - sum_umi")
# spe <- localOutliers(spe,
#                      metric = "sum_umi",
#                      direction = "lower",
#                      log = TRUE
# )
# table(spe$sum_umi_outliers)
# FALSE  TRUE
# 72941    76


## =========for high sum_umi outliers=====================================
# message(Sys.time(), "Local Outliers - high sum_umi")
# spe <- localOutliers(spe,
#                      metric = "sum_umi",
#                      direction = "higher",
#                      log = TRUE
# )
# table(spe$sum_umi_outliers)
# FALSE  TRUE
# 79816    55
# samples <- unique(colData(spe)$sample_id)
# pdf(here(plot_dir, "high_sum_umi_outlier.pdf"), width = 10, height = 8)
# for (sample in samples) {
#     # Generate the plot for the each sample
#     plot <- plotQC(
#         spe = spe,
#         sample_id = "sample_id",
#         sample = sample,
#         metric = "sum_umi",
#         outliers = "sum_umi_outliers",
#         stroke = 0.75
#     )
#
#   # Print the plot to the PDF
#     print(plot)
# }
# dev.off()

## =========for both high and low sum_umi outliers=====================================
# message(Sys.time(), "Local Outliers - high and low sum_umi")
spe <- localOutliers(spe,
                     metric = "sum_umi",
                     direction = "both",
                     log = TRUE
)
table(spe$sum_umi_outliers)
# FALSE  TRUE
# 79750   121


# unique genes
message(Sys.time(), "Local Outliers - sum_gene")
spe <- localOutliers(spe,
                     metric = "sum_gene",
                     direction = "lower",
                     log = TRUE
)
table(spe$sum_gene_outliers)
# FALSE  TRUE
# 73032   111

# mitochondrial percent
message(Sys.time(), "Local Outliers - expr_chrM_ratio")
spe <- localOutliers(spe,
                     metric = "expr_chrM_ratio",
                     direction = "higher",
                     log = FALSE
)
table(spe$expr_chrM_ratio_outliers)
# FALSE  TRUE
# 72901   116

# combine all outliers into "local_outliers" column
spe$local_outliers <- as.logical(spe$sum_umi_outliers) |
    as.logical(spe$sum_gene_outliers) |
    as.logical(spe$expr_chrM_ratio_outliers)

message("Local Outliers")
table(spe$local_outliers)
# FALSE  TRUE
# 72794   223

#message("Local Outliers on edge")
# spe$edge_spot
# NULL
#table(spe$local_outliers, spe$edge_spot)

#### find artifacts using SpotSweeper ####
## Only works one sample at a time
message(Sys.time(), " - findArtifact")
artifact_df <- purrr::map_dfr(unique(spe$sample_id), function(samp){
    message(Sys.time(), " - ", samp)
    spe_temp <- findArtifacts(spe[,spe$sample_id == samp],
                              mito_percent = "expr_chrM_ratio",
                              mito_sum = "expr_chrM",
                              n_order = 5,
                              name = "artifact"
    )


    return(as.data.frame(colData(spe_temp)[,c("sample_id", "key", "artifact")]))
})

head(artifact_df)

## Add artifact to spe
identical(spe$key, artifact_df$key) #TRUE
spe$artifact <- artifact_df$artifact

#### save spot sweeper data ####
spotsweeper_data <- as.data.frame(colData(spe)[,c("sample_id", "key", "array_row", "array_col", "sum_umi_outliers", "sum_gene_outliers", "expr_chrM_ratio_outliers", "local_outliers", "artifact")])
head(spotsweeper_data)
write.csv(spotsweeper_data, file = here(data_dir, "SpotSweeper_data_all_both_dir.csv"))

point_size = 1.1
#### plotting ####
plot_all_spot_sweep <- function(spe, sample = unique(spe$sample_id)[1]){

    spe <- spe[,spe$sample_id == sample]

    # library size
    p1 <- plotQCmetrics(spe,
                 metric = "sum_umi_log",
                 outliers = "sum_umi_outliers", point_size = point_size
    ) +
        ggtitle(paste(sample, "Sum UMI"))

    # unique genes
    p2 <- plotQCmetrics(spe,
                 metric = "sum_gene_log",
                 outliers = "sum_gene_outliers", point_size = point_size
    ) +
        ggtitle("Sum Genes")

    # mitochondrial percent
    p3 <- plotQCmetrics(spe,
                 metric = "expr_chrM_ratio",
                 outliers = "expr_chrM_ratio_outliers", point_size = point_size
    ) +
        ggtitle("ChrM Ratio")

    # all local outliers
    p4 <- plotQCmetrics(spe,
                 metric = "sum_umi_log",
                 outliers = "local_outliers", point_size = point_size, stroke = 0.75
    ) +
        ggtitle("All Local Outliers")

    ## artifact
    p5 <- plotQCmetrics(spe,
                 metric = "expr_chrM_ratio",
                 outliers = "artifact", point_size = point_size, stroke = 0.75
    ) +
         ggtitle("Artifact")

    # plot
    plot_list <- list(p1, p2, p3, p4, p5)
    ggarrange(
        plotlist = plot_list,
        ncol = 3, nrow = 2,
        common.legend = FALSE
    )
}

message(Sys.time(), " - Plot SpotSweeper QC for all samples")
pdf(here(plot_dir, "SpotSweeper_ASD_all_both_dir.pdf"), width = 12, height = 10)
purrr::map(sort(unique(spe$sample_id)), ~plot_all_spot_sweep(spe = spe, sample = .x))
dev.off()

# slurmjobs::job_single('03_SpotSweeper', create_shell = TRUE, memory = '25G', command = "Rscript 03_SpotSweeper.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

# ─ Session info ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
#  setting  value
#  version  R version 4.4.0 Patched (2024-05-22 r86590)
#  os       Rocky Linux 9.4 (Blue Onyx)
#  system   x86_64, linux-gnu
#  ui       X11
#  language (EN)
#  collate  en_US.UTF-8
#  ctype    en_US.UTF-8
#  tz       US/Eastern
#  date     2024-11-05
#  pandoc   3.1.13 @ /jhpce/shared/community/core/conda_R/4.4/bin/pandoc
#
# ─ Packages ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
#  package              * version   date (UTC) lib source
#  abind                  1.4-5     2016-07-21 [2] CRAN (R 4.4.0)
#  AnnotationDbi          1.66.0    2024-05-01 [2] Bioconductor 3.19 (R 4.4.0)
#  AnnotationHub          3.12.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  attempt                0.3.1     2020-05-03 [2] CRAN (R 4.4.0)
#  backports              1.5.0     2024-05-23 [2] CRAN (R 4.4.0)
#  beachmat               2.20.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  beeswarm               0.4.0     2021-06-01 [2] CRAN (R 4.4.0)
#  benchmarkme            1.0.8     2022-06-12 [2] CRAN (R 4.4.0)
#  benchmarkmeData        1.0.4     2020-04-23 [2] CRAN (R 4.4.0)
#  Biobase              * 2.64.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocFileCache          2.12.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocGenerics         * 0.50.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocIO                 1.14.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocManager            1.30.23   2024-05-04 [2] CRAN (R 4.4.0)
#  BiocNeighbors          1.22.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocParallel           1.38.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocSingular           1.20.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  BiocVersion            3.19.1    2024-04-17 [2] Bioconductor 3.19 (R 4.4.0)
#  Biostrings             2.72.1    2024-06-02 [2] Bioconductor 3.19 (R 4.4.0)
#  bit                    4.0.5     2022-11-15 [2] CRAN (R 4.4.0)
#  bit64                  4.0.5     2020-08-30 [2] CRAN (R 4.4.0)
#  bitops                 1.0-8     2024-07-29 [2] CRAN (R 4.4.0)
#  blob                   1.2.4     2023-03-17 [2] CRAN (R 4.4.0)
#  brio                   1.1.5     2024-04-24 [2] CRAN (R 4.4.0)
#  broom                  1.0.6     2024-05-17 [2] CRAN (R 4.4.0)
#  bslib                  0.8.0     2024-07-29 [2] CRAN (R 4.4.0)
#  cachem                 1.1.0     2024-05-16 [2] CRAN (R 4.4.0)
#  car                    3.1-2     2023-03-30 [2] CRAN (R 4.4.0)
#  carData                3.0-5     2022-01-06 [2] CRAN (R 4.4.0)
#  cli                    3.6.3     2024-06-21 [2] CRAN (R 4.4.0)
#  codetools              0.2-20    2024-03-31 [3] CRAN (R 4.4.0)
#  colorout             * 1.3-1     2024-09-23 [1] Github (jalvesaq/colorout@910592d)
#  colorspace             2.1-1     2024-07-26 [2] CRAN (R 4.4.0)
#  config                 0.3.2     2023-08-30 [2] CRAN (R 4.4.0)
#  cowplot                1.1.3     2024-01-22 [2] CRAN (R 4.4.0)
#  crayon                 1.5.3     2024-06-20 [2] CRAN (R 4.4.0)
#  curl                   5.2.1     2024-03-01 [2] CRAN (R 4.4.0)
#  data.table             1.15.4    2024-03-30 [2] CRAN (R 4.4.0)
#  DBI                    1.2.3     2024-06-02 [2] CRAN (R 4.4.0)
#  dbplyr                 2.5.0     2024-03-19 [2] CRAN (R 4.4.0)
#  DelayedArray           0.30.1    2024-05-07 [2] Bioconductor 3.19 (R 4.4.0)
#  DelayedMatrixStats     1.26.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  devtools             * 2.4.5     2022-10-11 [2] CRAN (R 4.4.0)
#  digest                 0.6.36    2024-06-23 [2] CRAN (R 4.4.0)
#  doParallel             1.0.17    2022-02-07 [2] CRAN (R 4.4.0)
#  dotCall64              1.1-1     2023-11-28 [2] CRAN (R 4.4.0)
#  dplyr                  1.1.4     2023-11-17 [2] CRAN (R 4.4.0)
#  DT                     0.33      2024-04-04 [2] CRAN (R 4.4.0)
#  edgeR                  4.2.1     2024-07-14 [2] Bioconductor 3.19 (R 4.4.0)
#  ellipsis               0.3.2     2021-04-29 [2] CRAN (R 4.4.0)
#  escheR                 1.4.0     2024-05-16 [1] Bioconductor 3.19 (R 4.4.0)
#  ExperimentHub          2.12.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  fansi                  1.0.6     2023-12-08 [2] CRAN (R 4.4.0)
#  farver                 2.1.2     2024-05-13 [2] CRAN (R 4.4.0)
#  fastmap                1.2.0     2024-05-15 [2] CRAN (R 4.4.0)
#  fields                 16.2      2024-06-27 [2] CRAN (R 4.4.0)
#  filelock               1.0.3     2023-12-11 [2] CRAN (R 4.4.0)
#  foreach                1.5.2     2022-02-02 [2] CRAN (R 4.4.0)
#  fs                     1.6.4     2024-04-25 [2] CRAN (R 4.4.0)
#  generics               0.1.3     2022-07-05 [2] CRAN (R 4.4.0)
#  GenomeInfoDb         * 1.40.1    2024-05-24 [2] Bioconductor 3.19 (R 4.4.0)
#  GenomeInfoDbData       1.2.12    2024-05-23 [2] Bioconductor
#  GenomicAlignments      1.40.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  GenomicRanges        * 1.56.1    2024-06-12 [2] Bioconductor 3.19 (R 4.4.0)
#  ggbeeswarm             0.7.2     2023-04-29 [2] CRAN (R 4.4.0)
#  ggplot2              * 3.5.1     2024-04-23 [2] CRAN (R 4.4.0)
#  ggpubr               * 0.6.0     2023-02-10 [2] CRAN (R 4.4.0)
#  ggrepel                0.9.5     2024-01-10 [2] CRAN (R 4.4.0)
#  ggsignif               0.6.4     2022-10-13 [2] CRAN (R 4.4.0)
#  glue                   1.7.0     2024-01-09 [2] CRAN (R 4.4.0)
#  golem                  0.4.1     2023-06-05 [2] CRAN (R 4.4.0)
#  gridExtra              2.3       2017-09-09 [2] CRAN (R 4.4.0)
#  gtable                 0.3.5     2024-04-22 [2] CRAN (R 4.4.0)
#  here                 * 1.0.1     2020-12-13 [2] CRAN (R 4.4.0)
#  htmltools              0.5.8.1   2024-04-04 [2] CRAN (R 4.4.0)
#  htmlwidgets            1.6.4     2023-12-06 [2] CRAN (R 4.4.0)
#  httpuv                 1.6.15    2024-03-26 [2] CRAN (R 4.4.0)
#  httr                   1.4.7     2023-08-15 [2] CRAN (R 4.4.0)
#  IRanges              * 2.38.1    2024-07-03 [2] Bioconductor 3.19 (R 4.4.0)
#  irlba                  2.3.5.1   2022-10-03 [2] CRAN (R 4.4.0)
#  iterators              1.0.14    2022-02-05 [2] CRAN (R 4.4.0)
#  jquerylib              0.1.4     2021-04-26 [2] CRAN (R 4.4.0)
#  jsonlite               1.8.8     2023-12-04 [2] CRAN (R 4.4.0)
#  KEGGREST               1.44.1    2024-06-19 [2] Bioconductor 3.19 (R 4.4.0)
#  labeling               0.4.3     2023-08-29 [2] CRAN (R 4.4.0)
#  later                  1.3.2     2023-12-06 [2] CRAN (R 4.4.0)
#  lattice                0.22-6    2024-03-20 [3] CRAN (R 4.4.0)
#  lazyeval               0.2.2     2019-03-15 [2] CRAN (R 4.4.0)
#  lifecycle              1.0.4     2023-11-07 [2] CRAN (R 4.4.0)
#  limma                  3.60.4    2024-07-17 [2] Bioconductor 3.19 (R 4.4.0)
#  lobstr                 1.1.2     2022-06-22 [2] CRAN (R 4.4.0)
#  locfit                 1.5-9.10  2024-06-24 [2] CRAN (R 4.4.0)
#  magick                 2.8.4     2024-07-14 [2] CRAN (R 4.4.0)
#  magrittr               2.0.3     2022-03-30 [2] CRAN (R 4.4.0)
#  maps                   3.4.2     2023-12-15 [2] CRAN (R 4.4.0)
#  MASS                   7.3-61    2024-06-13 [3] CRAN (R 4.4.0)
#  Matrix                 1.7-0     2024-04-26 [3] CRAN (R 4.4.0)
#  MatrixGenerics       * 1.16.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  matrixStats          * 1.3.0     2024-04-11 [2] CRAN (R 4.4.0)
#  memoise                2.0.1     2021-11-26 [2] CRAN (R 4.4.0)
#  mime                   0.12      2021-09-28 [2] CRAN (R 4.4.0)
#  miniUI                 0.1.1.1   2018-05-18 [2] CRAN (R 4.4.0)
#  munsell                0.5.1     2024-04-01 [2] CRAN (R 4.4.0)
#  paletteer              1.6.0     2024-01-21 [2] CRAN (R 4.4.0)
#  pillar                 1.9.0     2023-03-22 [2] CRAN (R 4.4.0)
#  pkgbuild               1.4.4     2024-03-17 [2] CRAN (R 4.4.0)
#  pkgconfig              2.0.3     2019-09-22 [2] CRAN (R 4.4.0)
#  pkgload                1.4.0     2024-06-28 [2] CRAN (R 4.4.0)
#  plotly                 4.10.4    2024-01-13 [2] CRAN (R 4.4.0)
#  png                    0.1-8     2022-11-29 [2] CRAN (R 4.4.0)
#  prettyunits            1.2.0     2023-09-24 [2] CRAN (R 4.4.0)
#  profvis                0.3.8     2023-05-02 [2] CRAN (R 4.4.0)
#  promises               1.3.0     2024-04-05 [2] CRAN (R 4.4.0)
#  purrr                * 1.0.2     2023-08-10 [2] CRAN (R 4.4.0)
#  R6                     2.5.1     2021-08-19 [2] CRAN (R 4.4.0)
#  rappdirs               0.3.3     2021-01-31 [2] CRAN (R 4.4.0)
#  RColorBrewer           1.1-3     2022-04-03 [2] CRAN (R 4.4.0)
#  Rcpp                   1.0.13    2024-07-17 [2] CRAN (R 4.4.0)
#  RCurl                  1.98-1.16 2024-07-11 [2] CRAN (R 4.4.0)
#  rematch2               2.1.2     2020-05-01 [2] CRAN (R 4.4.0)
#  remotes                2.5.0     2024-03-17 [2] CRAN (R 4.4.0)
#  restfulr               0.0.15    2022-06-16 [2] CRAN (R 4.4.0)
#  rjson                  0.2.21    2022-01-09 [2] CRAN (R 4.4.0)
#  rlang                  1.1.4     2024-06-04 [2] CRAN (R 4.4.0)
#  rprojroot              2.0.4     2023-11-05 [2] CRAN (R 4.4.0)
#  Rsamtools              2.20.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  RSQLite                2.3.7     2024-05-27 [2] CRAN (R 4.4.0)
#  rstatix                0.7.2     2023-02-01 [2] CRAN (R 4.4.0)
#  rsvd                   1.0.5     2021-04-16 [2] CRAN (R 4.4.0)
#  rtracklayer            1.64.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  S4Arrays               1.4.1     2024-05-20 [2] Bioconductor 3.19 (R 4.4.0)
#  S4Vectors            * 0.42.1    2024-07-03 [2] Bioconductor 3.19 (R 4.4.0)
#  sass                   0.4.9     2024-03-15 [2] CRAN (R 4.4.0)
#  ScaledMatrix           1.12.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  scales                 1.3.0     2023-11-28 [2] CRAN (R 4.4.0)
#  scater                 1.32.1    2024-07-21 [2] Bioconductor 3.19 (R 4.4.0)
#  scuttle                1.14.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  sessioninfo          * 1.2.2     2021-12-06 [2] CRAN (R 4.4.0)
#  shiny                  1.9.1     2024-08-01 [2] CRAN (R 4.4.0)
#  shinyWidgets           0.8.6     2024-04-24 [2] CRAN (R 4.4.0)
#  SingleCellExperiment * 1.26.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  spam                   2.10-0    2023-10-23 [2] CRAN (R 4.4.0)
#  SparseArray            1.4.8     2024-05-24 [2] Bioconductor 3.19 (R 4.4.0)
#  sparseMatrixStats      1.16.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  spatialEco             2.0-2     2023-11-17 [1] CRAN (R 4.4.0)
#  SpatialExperiment    * 1.14.0    2024-05-01 [2] Bioconductor 3.19 (R 4.4.0)
#  spatialLIBD          * 1.16.2    2024-05-28 [2] Bioconductor 3.19 (R 4.4.0)
#  SpotSweeper          * 1.0.2     2024-07-14 [1] Bioconductor 3.19 (R 4.4.0)
#  statmod                1.5.0     2023-01-06 [2] CRAN (R 4.4.0)
#  stringi                1.8.4     2024-05-06 [2] CRAN (R 4.4.0)
#  stringr                1.5.1     2023-11-14 [2] CRAN (R 4.4.0)
#  SummarizedExperiment * 1.34.0    2024-05-01 [2] Bioconductor 3.19 (R 4.4.0)
#  terra                  1.7-78    2024-05-22 [2] CRAN (R 4.4.0)
#  testthat             * 3.2.1.1   2024-04-14 [2] CRAN (R 4.4.0)
#  tibble                 3.2.1     2023-03-20 [2] CRAN (R 4.4.0)
#  tidyr                  1.3.1     2024-01-24 [2] CRAN (R 4.4.0)
#  tidyselect             1.2.1     2024-03-11 [2] CRAN (R 4.4.0)
#  UCSC.utils             1.0.0     2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  urlchecker             1.0.1     2021-11-30 [2] CRAN (R 4.4.0)
#  usethis              * 3.0.0     2024-07-29 [2] CRAN (R 4.4.0)
#  utf8                   1.2.4     2023-10-22 [2] CRAN (R 4.4.0)
#  vctrs                  0.6.5     2023-12-01 [2] CRAN (R 4.4.0)
#  vipor                  0.4.7     2023-12-18 [2] CRAN (R 4.4.0)
#  viridis                0.6.5     2024-01-29 [2] CRAN (R 4.4.0)
#  viridisLite            0.4.2     2023-05-02 [2] CRAN (R 4.4.0)
#  withr                  3.0.1     2024-07-31 [2] CRAN (R 4.4.0)
#  XML                    3.99-0.17 2024-06-25 [2] CRAN (R 4.4.0)
#  xtable                 1.8-4     2019-04-21 [2] CRAN (R 4.4.0)

