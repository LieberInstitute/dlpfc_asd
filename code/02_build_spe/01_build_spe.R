## Load necessary libraries

# suppressPackageStartupMessages({
library("SpatialExperiment")
library("spatialLIBD")
library("here")
library("lobstr")
library("sessioninfo")
library("rtracklayer")
library("tidyverse")
library("dplyr")
# })

## Create output directories
dir_rdata <- here::here("processed-data", "02_build_spe")
if (!dir.exists(dir_rdata)) {
  dir.create(dir_rdata, showWarnings = FALSE, recursive = TRUE)
}


## Read demographics file
demo_info <- read.csv(file.path(here::here("raw-data", "sample_info", "demo-info.csv")), header = TRUE, stringsAsFactors = FALSE)
demo_info <- subset(demo_info, select = c("BrNum", "Dx", "Ancestry", "Sex", "Age", "PMI"))
demo_info <- data.frame(demo_info) 
demo_info <- demo_info[order(demo_info$BrNum), ]


## Define some info for the samples
load(here::here("code", "99_REDCap", "REDCap_AUT.rda"))

sample_info <- data.frame(slide = as.factor(REDCap_AUT$slide))
sample_info$array <- as.factor(REDCap_AUT$array)

## Combine sample and demo info
sample_info$brain_id <- as.character(demo_info$BrNum) #gsub("Br", "", as.factor(demo_info$BrNum))
sample_info$diagnosis <- as.character(demo_info$Dx)
sample_info$race <- as.character(demo_info$Ancestry)
sample_info$sex <- as.character(demo_info$Sex)
sample_info$age <- as.character(demo_info$Age)
sample_info$pmi <- as.character(demo_info$PMI)


as.character(sample_info$sample_id <- paste(sample_info$slide, sample_info$array, gsub("Br", "", as.factor(demo_info$BrNum)), sep = "_"))

as.data.frame(sample_info)

# subset_sample_info <- data.frame(sample_id = as.character(c("V43T01-088_D1_2239", "V43T01-075_A1_2371", "V43T01-088_A1_2701", "V43T01-075_D1_5311", "V44M27-336_A1_5558", "V43T01-059_D1_5572", "V44A03-395_D1_5586", "V44A03-395_A1_6197", "V43T01-063_D1_8218", "V44M27-336_D1_8545", "V43T01-063_A1_8580")))
# subset_df <-inner_join(subset_sample_info, sample_info, by = "sample_id")
# 
# subset_sample_info$sample_id

  
sample_info$sample_path <- file.path(here::here("processed-data", "01_spaceranger"), sample_info$sample_id, "outs")

# stopifnot(all(file.exists(subset_sample_info$sample_path)))  
# as of 10/04/2024, spaceranger results for 5 samples awaited and there is an extra folder with duplicate folders for 2 samples and they are empty. Needs to be removed


## Build basic SPE
message(Sys.time(), "- Starting read10xVisiumWrapper")
spe <- read10xVisiumWrapper(
  samples = sample_info$sample_path,
  sample_id = sample_info$brain_id,  #since BrNums are unique, setting sample_id to brain_id for better readability in plots
  type = "sparse",
  data = "raw",
  images = c("lowres", "hires", "detected", "aligned"),
  reference_gtf = "/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2020-A/genes/genes.gtf",
  load = TRUE)
  

# 2024-12-09 12:49:53.959191 SpatialExperiment::read10xVisium: reading basic data from SpaceRanger
# 2024-12-09 12:52:11.744701 read10xVisiumAnalysis: reading analysis output from SpaceRanger
# 2024-12-09 12:52:26.530674 add10xVisiumAnalysis: adding analysis output from SpaceRanger
# 2024-12-09 12:52:28.202556 rtracklayer::import: reading the reference GTF file
# 2024-12-09 12:52:46.610054 adding gene information to the SPE object
# 2024-12-09 12:52:47.836782 adding information used by spatialLIBD
# Warning message:
# Dropping 481 out of 37082 genes for which we don't have information on the reference GTF file. This typically happens when you are not using the same GTF file as the one that was used by SpaceRanger. 

message(Sys.time(), "- Done read10xVisiumWrapper")

head(spe)
# class: SpatialExperiment 
# dim: 6 79872 
# metadata(0):
# assays(1): counts
# rownames(6): ENSG00000243485 ENSG00000237613 ... ENSG00000239945
#   ENSG00000239906
# rowData names(7): source type ... gene_type gene_search
# colnames(79872): AACACCTACTATCGAA-1 AACACGTGCATCGCAC-1 ...
#   TGTTGGCCAGACCTAC-1 TGTTGGCCTACACGTG-1
# colData names(20): sample_id in_tissue ... expr_chrM_ratio
#   ManualAnnotation
# reducedDimNames(3): 10x_pca 10x_tsne 10x_umap
# mainExpName: NULL
# altExpNames(0):
# spatialCoords names(2) : pxl_col_in_fullres pxl_row_in_fullres
# imgData names(4): sample_id image_id data scaleFactor


unique(spe$sample_id)
 # [1] "Br1204" "Br2239" "Br2371" "Br2701" "Br2708" "Br5311" "Br5558" "Br5572"
 # [9] "Br5586" "Br6197" "Br6279" "Br8007" "Br8218" "Br8469" "Br8545" "Br8580"

## Size 
message("Size of spe:")
lobstr::obj_size(spe)
# HDF5: 1.97 GB
# sparse: 3.87 GB

## save
message(Sys.time(), "- Saving")
saveRDS(spe, here(dir_rdata, "spe_raw.rds"))


class(spe)
# [1] "SpatialExperiment"
# attr(,"package")
# [1] "SpatialExperiment"

class(counts(spe)) 
## for type = "sparse"
# [1] "dgCMatrix"
# attr(,"package")
# [1] "Matrix"

## for type = "HDF5"
# [1] "DelayedMatrix"
# attr(,"package")
# [1] "DelayedArray"

# ## Add some information used by spatialLIBD -> a few features to the R object to create interactive website 
# # source: https://www.bioconductor.org/packages/devel/data/experiment/vignettes/spatialLIBD/inst/doc/TenX_data_download.html#3_Modify_spe_for_spatialLIBD
# spe <- add_key(spe)
# spe$sum_umi <- colSums(counts(spe))
# spe$sum_gene <- colSums(counts(spe) > 0)
# 
# summary(spe$sum_umi)
# # > summary(spe$sum_umi)
# #    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# #       0    1283    4769    7128   10061  143025 

rowRanges(spe)
# GRanges object with 36601 ranges and 7 metadata columns:
#                     seqnames          ranges strand |   source     type         gene_id gene_version   gene_name
#                        <Rle>       <IRanges>  <Rle> | <factor> <factor>     <character>  <character> <character>
#   ENSG00000243485       chr1     29554-31109      + |   HAVANA     gene ENSG00000243485            5 MIR1302-2HG
#   ENSG00000237613       chr1     34554-36081      - |   HAVANA     gene ENSG00000237613            2     FAM138A
#   ENSG00000186092       chr1     65419-71585      + |   HAVANA     gene ENSG00000186092            6       OR4F5
#   ENSG00000238009       chr1    89295-133723      - |   HAVANA     gene ENSG00000238009            6  AL627309.1
#   ENSG00000239945       chr1     89551-91105      - |   HAVANA     gene ENSG00000239945            1  AL627309.3
#               ...        ...             ...    ... .      ...      ...             ...          ...         ...
#   ENSG00000277836 KI270728.1 1270984-1271271      + |  ENSEMBL     gene ENSG00000277836            1  AC141272.1
#   ENSG00000278633 KI270731.1     10598-13001      - |  ENSEMBL     gene ENSG00000278633            1  AC023491.2
#   ENSG00000276017 KI270734.1     72411-74814      + |  ENSEMBL     gene ENSG00000276017            1  AC007325.1
#   ENSG00000278817 KI270734.1   131494-137392      + |  ENSEMBL     gene ENSG00000278817            1  AC007325.4
#   ENSG00000277196 KI270734.1   138082-161852      - |  ENSEMBL     gene ENSG00000277196            4  AC007325.2
#                        gene_type            gene_search
#                      <character>            <character>
#   ENSG00000243485         lncRNA MIR1302-2HG; ENSG000..
#   ENSG00000237613         lncRNA FAM138A; ENSG0000023..
#   ENSG00000186092 protein_coding OR4F5; ENSG00000186092
#   ENSG00000238009         lncRNA AL627309.1; ENSG0000..
#   ENSG00000239945         lncRNA AL627309.3; ENSG0000..
#               ...            ...                    ...
#   ENSG00000277836 protein_coding AC141272.1; ENSG0000..
#   ENSG00000278633 protein_coding AC023491.2; ENSG0000..
#   ENSG00000276017 protein_coding AC007325.1; ENSG0000..
#   ENSG00000278817 protein_coding AC007325.4; ENSG0000..
#   ENSG00000277196 protein_coding AC007325.2; ENSG0000..
#   -------
#   seqinfo: 40 sequences from an unspecified genome; no seqlengths


#adjusting column names for better readability 
colnames(sample_info)[9] <- "spaceranger_id"
colnames(sample_info)[3] <-"sample_id"


# Add the study design info
add_design <- function(spe) {
    new_col <- merge(colData(spe), sample_info)
    ## Fix order
    new_col <- new_col[match(spe$key, new_col$key), ]
    stopifnot(identical(new_col$key, spe$key))
    rownames(new_col) <- rownames(colData(spe))
    colData(spe) <-
        new_col[, -which(colnames(new_col) == "sample_path")]
    return(spe)
}

# Filter the spe object
spe <- add_design(spe)

colnames(colData(spe))
#  [1] "sample_id"              "in_tissue"              "array_row"             
#  [4] "array_col"              "10x_graphclust"         "10x_kmeans_10_clusters"
#  [7] "10x_kmeans_2_clusters"  "10x_kmeans_3_clusters"  "10x_kmeans_4_clusters" 
# [10] "10x_kmeans_5_clusters"  "10x_kmeans_6_clusters"  "10x_kmeans_7_clusters" 
# [13] "10x_kmeans_8_clusters"  "10x_kmeans_9_clusters"  "key"                   
# [16] "sum_umi"                "sum_gene"               "expr_chrM"             
# [19] "expr_chrM_ratio"        "ManualAnnotation"       "slide"                 
# [22] "array"                  "diagnosis"              "race"                  
# [25] "sex"                    "age"                    "pmi"                   
# [28] "spaceranger_id"   

# head(colData(spe))
# names(colData(spe))

names(rowData(spe))
# "source"  "type" "gene_id"  "gene_version"  "gene_name"  "gene_type"  "gene_search" 

head(assays(spe)$counts[, 1:10]) # colnames=samples; rownames=genes (6x10 matrix of tupe "integer")
# 6 x 10 sparse Matrix of class "dgCMatrix"
#   [[ suppressing 10 column names ‘AACACCTACTATCGAA-1’, ‘AACACGTGCATCGCAC-1’, ‘AACACTTGGCAAGGAA-1’ ... ]]
#                                    
# ENSG00000243485 . . . . . . . . . .
# ENSG00000237613 . . . . . . . . . .
# ENSG00000186092 . . . . . . . . . .
# ENSG00000238009 . . . . . . . . . .
# ENSG00000239945 . . . . . . . . . .
# ENSG00000239906 . . . . . . . . . .


cat("Initial number of spots:", dim(spe)[2], "\n")
# 79872

## We want to remove genes with no data
expr <- which(rowSums(counts(spe)) > 0)
cat("Number of genes with counts:", length(expr))
# 18515

no_expr <- which(rowSums(counts(spe)) == 0)
cat("Number of genes with no counts:", length(no_expr))
# 18086

cat("% genes with counts:", (length(expr) / nrow(spe)) * 100) # 50.58605 
cat("% genes with no counts:", (length(no_expr) / nrow(spe)) * 100) # 49.41395

spe <- spe[-no_expr, ]

## For visualizing this later with spatialLIBD
spe$overlaps_tissue <- factor(ifelse(spe$in_tissue, "in", "out"))

## Save with and without dropping spots outside of the tissue
spe_raw <- spe

## Size in Gb
lobstr::obj_size(spe_raw)
# 6.02 GB

saveRDS(spe_raw, file.path(dir_rdata, "spe_raw.rds"))

## Now drop the spots outside the tissue
spe <- spe_raw[, spe_raw$in_tissue]
dim(spe)
# [1] 18515 73017

cat("Spots in tissue:", dim(spe)[2], "\n")
# Spots in tissue: 73017 

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe). # [1] 18515 73016
}

dim(spe)
# [1] 18515 73016
lobstr::obj_size(spe)
# 5.96 GB

saveRDS(spe, file.path(dir_rdata, "spe.rds"))

# ====================================================================

# slurmjobs::job_single('01_build_spe', create_shell = TRUE, memory = '25G', command = "Rscript 01_build_spe.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()


# [1] "Reproducibility information:"
# [1] "2024-11-25 16:45:38 EST"
#    user  system elapsed 
# 661.065   9.140 692.439 
# ─ Session info ───────────────────────────────────────────────────────────────────────────────────────────────────────
#  setting  value
#  version  R version 4.4.2 Patched (2024-11-25 r87375)
#  os       Rocky Linux 9.4 (Blue Onyx)
#  system   x86_64, linux-gnu
#  ui       X11
#  language (EN)
#  collate  en_US.UTF-8
#  ctype    en_US.UTF-8
#  tz       US/Eastern
#  date     2024-11-25
#  pandoc   3.2 @ /jhpce/shared/community/core/conda_R/4.4.x/bin/pandoc
# 
# ─ Packages ───────────────────────────────────────────────────────────────────────────────────────────────────────────
#  package              * version   date (UTC) lib source
#  abind                  1.4-8     2024-09-12 [2] CRAN (R 4.4.1)
#  AnnotationDbi          1.68.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  AnnotationHub          3.14.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  attempt                0.3.1     2020-05-03 [2] CRAN (R 4.4.0)
#  beachmat               2.22.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  beeswarm               0.4.0     2021-06-01 [2] CRAN (R 4.4.0)
#  benchmarkme            1.0.8     2022-06-12 [2] CRAN (R 4.4.0)
#  benchmarkmeData        1.0.4     2020-04-23 [2] CRAN (R 4.4.0)
#  Biobase              * 2.66.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocFileCache          2.14.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocGenerics         * 0.52.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocIO                 1.16.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocManager            1.30.25   2024-08-28 [2] CRAN (R 4.4.1)
#  BiocNeighbors          2.0.0     2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocParallel           1.40.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocSingular           1.22.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  BiocVersion            3.20.0    2024-05-01 [2] Bioconductor 3.20 (R 4.4.0)
#  Biostrings             2.74.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  bit                    4.5.0     2024-09-20 [2] CRAN (R 4.4.1)
#  bit64                  4.5.2     2024-09-22 [2] CRAN (R 4.4.1)
#  bitops                 1.0-9     2024-10-03 [2] CRAN (R 4.4.1)
#  blob                   1.2.4     2023-03-17 [2] CRAN (R 4.4.0)
#  bslib                  0.8.0     2024-07-29 [2] CRAN (R 4.4.1)
#  cachem                 1.1.0     2024-05-16 [2] CRAN (R 4.4.0)
#  cli                    3.6.3     2024-06-21 [2] CRAN (R 4.4.1)
#  codetools              0.2-20    2024-03-31 [3] CRAN (R 4.4.2)
#  colorspace             2.1-1     2024-07-26 [2] CRAN (R 4.4.1)
#  config                 0.3.2     2023-08-30 [2] CRAN (R 4.4.0)
#  cowplot                1.1.3     2024-01-22 [2] CRAN (R 4.4.0)
#  crayon                 1.5.3     2024-06-20 [2] CRAN (R 4.4.1)
#  curl                   6.0.1     2024-11-14 [2] CRAN (R 4.4.2)
#  data.table             1.16.2    2024-10-10 [2] CRAN (R 4.4.1)
#  DBI                    1.2.3     2024-06-02 [2] CRAN (R 4.4.0)
#  dbplyr                 2.5.0     2024-03-19 [2] CRAN (R 4.4.0)
#  DelayedArray           0.32.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  DelayedMatrixStats     1.28.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  digest                 0.6.37    2024-08-19 [2] CRAN (R 4.4.1)
#  doParallel             1.0.17    2022-02-07 [2] CRAN (R 4.4.0)
#  dotCall64              1.2       2024-10-04 [2] CRAN (R 4.4.1)
#  dplyr                * 1.1.4     2023-11-17 [2] CRAN (R 4.4.0)
#  dqrng                  0.4.1     2024-05-28 [2] CRAN (R 4.4.0)
#  DropletUtils           1.26.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  DT                     0.33      2024-04-04 [2] CRAN (R 4.4.0)
#  edgeR                  4.4.0     2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  ExperimentHub          2.14.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  fansi                  1.0.6     2023-12-08 [2] CRAN (R 4.4.0)
#  fastmap                1.2.0     2024-05-15 [2] CRAN (R 4.4.0)
#  fields                 16.3      2024-09-30 [2] CRAN (R 4.4.1)
#  filelock               1.0.3     2023-12-11 [2] CRAN (R 4.4.0)
#  forcats              * 1.0.0     2023-01-29 [2] CRAN (R 4.4.0)
#  foreach                1.5.2     2022-02-02 [2] CRAN (R 4.4.0)
#  generics               0.1.3     2022-07-05 [2] CRAN (R 4.4.0)
#  GenomeInfoDb         * 1.42.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  GenomeInfoDbData       1.2.13    2024-10-01 [2] Bioconductor
#  GenomicAlignments      1.42.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  GenomicRanges        * 1.58.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  ggbeeswarm             0.7.2     2023-04-29 [2] CRAN (R 4.4.0)
#  ggplot2              * 3.5.1     2024-04-23 [2] CRAN (R 4.4.0)
#  ggrepel                0.9.6     2024-09-07 [2] CRAN (R 4.4.1)
#  glue                   1.8.0     2024-09-30 [2] CRAN (R 4.4.1)
#  golem                  0.5.1     2024-08-27 [2] CRAN (R 4.4.1)
#  gridExtra              2.3       2017-09-09 [2] CRAN (R 4.4.0)
#  gtable                 0.3.6     2024-10-25 [2] CRAN (R 4.4.2)
#  HDF5Array              1.34.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  here                 * 1.0.1     2020-12-13 [2] CRAN (R 4.4.0)
#  hms                    1.1.3     2023-03-21 [2] CRAN (R 4.4.0)
#  htmltools              0.5.8.1   2024-04-04 [2] CRAN (R 4.4.0)
#  htmlwidgets            1.6.4     2023-12-06 [2] CRAN (R 4.4.0)
#  httpuv                 1.6.15    2024-03-26 [2] CRAN (R 4.4.0)
#  httr                   1.4.7     2023-08-15 [2] CRAN (R 4.4.0)
#  IRanges              * 2.40.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  irlba                  2.3.5.1   2022-10-03 [2] CRAN (R 4.4.0)
#  iterators              1.0.14    2022-02-05 [2] CRAN (R 4.4.0)
#  jquerylib              0.1.4     2021-04-26 [2] CRAN (R 4.4.0)
#  jsonlite               1.8.9     2024-09-20 [2] CRAN (R 4.4.1)
#  KEGGREST               1.46.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  later                  1.3.2     2023-12-06 [2] CRAN (R 4.4.0)
#  lattice                0.22-6    2024-03-20 [3] CRAN (R 4.4.2)
#  lazyeval               0.2.2     2019-03-15 [2] CRAN (R 4.4.0)
#  lifecycle              1.0.4     2023-11-07 [2] CRAN (R 4.4.0)
#  limma                  3.62.1    2024-11-03 [2] Bioconductor 3.20 (R 4.4.2)
#  lobstr               * 1.1.2     2022-06-22 [2] CRAN (R 4.4.0)
#  locfit                 1.5-9.10  2024-06-24 [2] CRAN (R 4.4.1)
#  lubridate            * 1.9.3     2023-09-27 [2] CRAN (R 4.4.0)
#  magick                 2.8.5     2024-09-20 [2] CRAN (R 4.4.1)
#  magrittr               2.0.3     2022-03-30 [2] CRAN (R 4.4.0)
#  maps                   3.4.2.1   2024-11-10 [2] CRAN (R 4.4.2)
#  Matrix                 1.7-1     2024-10-18 [3] CRAN (R 4.4.2)
#  MatrixGenerics       * 1.18.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  matrixStats          * 1.4.1     2024-09-08 [2] CRAN (R 4.4.1)
#  memoise                2.0.1     2021-11-26 [2] CRAN (R 4.4.0)
#  mime                   0.12      2021-09-28 [2] CRAN (R 4.4.0)
#  munsell                0.5.1     2024-04-01 [2] CRAN (R 4.4.0)
#  paletteer              1.6.0     2024-01-21 [2] CRAN (R 4.4.0)
#  pillar                 1.9.0     2023-03-22 [2] CRAN (R 4.4.0)
#  pkgconfig              2.0.3     2019-09-22 [2] CRAN (R 4.4.0)
#  plotly                 4.10.4    2024-01-13 [2] CRAN (R 4.4.0)
#  png                    0.1-8     2022-11-29 [2] CRAN (R 4.4.0)
#  prettyunits            1.2.0     2023-09-24 [2] CRAN (R 4.4.0)
#  promises               1.3.0     2024-04-05 [2] CRAN (R 4.4.0)
#  purrr                * 1.0.2     2023-08-10 [2] CRAN (R 4.4.0)
#  R.methodsS3            1.8.2     2022-06-13 [2] CRAN (R 4.4.0)
#  R.oo                   1.27.0    2024-11-01 [2] CRAN (R 4.4.2)
#  R.utils                2.12.3    2023-11-18 [2] CRAN (R 4.4.0)
#  R6                     2.5.1     2021-08-19 [2] CRAN (R 4.4.0)
#  rappdirs               0.3.3     2021-01-31 [2] CRAN (R 4.4.0)
#  RColorBrewer           1.1-3     2022-04-03 [2] CRAN (R 4.4.0)
#  Rcpp                   1.0.13-1  2024-11-02 [2] CRAN (R 4.4.2)
#  RCurl                  1.98-1.16 2024-07-11 [2] CRAN (R 4.4.1)
#  readr                * 2.1.5     2024-01-10 [2] CRAN (R 4.4.0)
#  rematch2               2.1.2     2020-05-01 [2] CRAN (R 4.4.0)
#  restfulr               0.0.15    2022-06-16 [2] CRAN (R 4.4.0)
#  rhdf5                  2.50.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  rhdf5filters           1.18.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  Rhdf5lib               1.28.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  rjson                  0.2.23    2024-09-16 [2] CRAN (R 4.4.1)
#  rlang                  1.1.4     2024-06-04 [2] CRAN (R 4.4.1)
#  rprojroot              2.0.4     2023-11-05 [2] CRAN (R 4.4.0)
#  Rsamtools              2.22.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  RSQLite                2.3.8     2024-11-17 [2] CRAN (R 4.4.2)
#  rsvd                   1.0.5     2021-04-16 [2] CRAN (R 4.4.0)
#  rtracklayer          * 1.66.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  S4Arrays               1.6.0     2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  S4Vectors            * 0.44.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  sass                   0.4.9     2024-03-15 [2] CRAN (R 4.4.0)
#  ScaledMatrix           1.14.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  scales                 1.3.0     2023-11-28 [2] CRAN (R 4.4.0)
#  scater                 1.34.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  scuttle                1.16.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  sessioninfo          * 1.2.2     2021-12-06 [2] CRAN (R 4.4.0)
#  shiny                  1.9.1     2024-08-01 [2] CRAN (R 4.4.1)
#  shinyWidgets           0.8.7     2024-09-23 [2] CRAN (R 4.4.1)
#  SingleCellExperiment * 1.28.1    2024-11-10 [2] Bioconductor 3.20 (R 4.4.2)
#  spam                   2.11-0    2024-10-03 [2] CRAN (R 4.4.1)
#  SparseArray            1.6.0     2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  sparseMatrixStats      1.18.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  SpatialExperiment    * 1.16.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  spatialLIBD          * 1.18.0    2024-11-07 [2] Bioconductor 3.20 (R 4.4.2)
#  statmod                1.5.0     2023-01-06 [2] CRAN (R 4.4.0)
#  stringi                1.8.4     2024-05-06 [2] CRAN (R 4.4.0)
#  stringr              * 1.5.1     2023-11-14 [2] CRAN (R 4.4.0)
#  SummarizedExperiment * 1.36.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  tibble               * 3.2.1     2023-03-20 [2] CRAN (R 4.4.0)
#  tidyr                * 1.3.1     2024-01-24 [2] CRAN (R 4.4.0)
#  tidyselect             1.2.1     2024-03-11 [2] CRAN (R 4.4.0)
#  tidyverse            * 2.0.0     2023-02-22 [2] CRAN (R 4.4.0)
#  timechange             0.3.0     2024-01-18 [2] CRAN (R 4.4.0)
#  tzdb                   0.4.0     2023-05-12 [2] CRAN (R 4.4.0)
#  UCSC.utils             1.2.0     2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  utf8                   1.2.4     2023-10-22 [2] CRAN (R 4.4.0)
#  vctrs                  0.6.5     2023-12-01 [2] CRAN (R 4.4.0)
#  vipor                  0.4.7     2023-12-18 [2] CRAN (R 4.4.0)
#  viridis                0.6.5     2024-01-29 [2] CRAN (R 4.4.0)
#  viridisLite            0.4.2     2023-05-02 [2] CRAN (R 4.4.0)
#  withr                  3.0.2     2024-10-28 [2] CRAN (R 4.4.2)
#  XML                    3.99-0.17 2024-06-25 [2] CRAN (R 4.4.1)
#  xtable                 1.8-4     2019-04-21 [2] CRAN (R 4.4.0)
#  XVector                0.46.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
#  yaml                   2.3.10    2024-07-26 [2] CRAN (R 4.4.1)
#  zlibbioc               1.52.0    2024-10-29 [2] Bioconductor 3.20 (R 4.4.2)
# 
#  [1] /users/mbarse/R/4.4.x
#  [2] /jhpce/shared/community/core/conda_R/4.4.x/R/lib64/R/site-library
#  [3] /jhpce/shared/community/core/conda_R/4.4.x/R/lib64/R/library
# 
# ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
# **** Job ends ****
# Mon Nov 25 04:45:38 PM EST 2024