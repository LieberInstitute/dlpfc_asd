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
dir_rdata <- here::here("processed-data", "02_build_spe", "final_dataset")
if (!dir.exists(dir_rdata)) {
  dir.create(dir_rdata, showWarnings = FALSE, recursive = TRUE)
}


message("Reading demographics file")
demo_info <- read.csv(file.path(here::here("raw-data", "sample_info", "demo-info.csv")), header = TRUE, stringsAsFactors = FALSE)

## get sample info from spaceranger params
message("Reading spaceranger params")
spaceranger_params <- read.csv(here("code", "01c_spaceranger_final_dataset", "spaceranger_parameters.csv"))

message("Preparing to merge sample_info and demo_info")
# Add a merge key: last 4 characters of BrNum and sample_id
demo_info$merge_id <- substr(demo_info$BrNum, nchar(demo_info$BrNum)-3, nchar(demo_info$BrNum))
spaceranger_params$merge_id <- substr(
    spaceranger_params$sample_id,
    nchar(spaceranger_params$sample_id) - 3,
    nchar(spaceranger_params$sample_id)
)

# Build sample_info from spaceranger_params
sample_info <- data.frame(
    slide = as.factor(spaceranger_params$slide),
    array = as.factor(spaceranger_params$array),
    sample_id = spaceranger_params$sample_id,
   # sample_path = spaceranger_params$read_paths,#these are FASTQ path
    merge_id = spaceranger_params$merge_id
)

# Merge with demo_info by merge_id
sample_info <- merge(
    sample_info,
    demo_info[, c("merge_id", "BrNum", "Dx", "Ancestry", "Sex", "Age", "PMI")],
    by = "merge_id",
    all.x = TRUE
)

# Rename columns for clarity
colnames(sample_info) <- c("merge_id", "slide", "array", "sample_id",
                           "brain_id", "diagnosis", "race", "sex", "age", "pmi")

# drop merge_id 
sample_info$merge_id <- NULL
sample_info$sample_path <- file.path(here::here("processed-data", "01c_spaceranger_final_dataset"), sample_info$sample_id, "outs")

sample_info
#as.character(sample_info$sample_id <- paste(sample_info$slide, sample_info$array, gsub("Br", "", as.factor(demo_info$BrNum)), sep = "_"))

#sample_info$sample_path <- file.path(here::here("processed-data", "01c_spaceranger_final_dataset"), sample_info$sample_id, "outs")


## Build basic SPE
message(Sys.time(), "- Starting read10xVisiumWrapper")
spe <- read10xVisiumWrapper(
  samples = sample_info$sample_path,
  sample_id = sample_info$brain_id,  #since BrNums are unique, setting sample_id to brain_id for better readability in plots
  type = "sparse",
  data = "raw",
  images = c("lowres", "hires", "detected", "aligned"),
  reference_gtf = "/dcs04/lieber/lcolladotor/annotationFiles_LIBD001/10x/refdata-gex-GRCh38-2024-A/genes/genes.gtf.gz",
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
# Rename sample_id → spaceranger_id
sample_info$spaceranger_id <- sample_info$sample_id

# Rename brain_id → sample_id
sample_info$sample_id <- sample_info$brain_id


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


no_expr <- which(rowSums(counts(spe)) == 0)
cat("Number of genes with no counts:", length(no_expr))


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
message("Dimension spe_raw:")
dim(spe_raw)
saveRDS(spe_raw, file.path(dir_rdata, "spe_raw.rds"))

## Now drop the spots outside the tissue
message("dropping outside tissue spots:")
spe <- spe_raw[, spe_raw$in_tissue]
dim(spe)
# [1] 18022 73144

cat("Spots in tissue:", dim(spe)[2], "\n")
# Spots in tissue: 73017

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe) # [1] 18022 73143
}

dim(spe)
# [1] 18022 73143
lobstr::obj_size(spe)
# 5.96 GB

saveRDS(spe, file.path(dir_rdata, "final_spe.rds"))

# ====================================================================

# slurmjobs::job_single('01_build_spe', create_shell = TRUE, memory = '25G', command = "Rscript 01_build_spe.R")


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()


