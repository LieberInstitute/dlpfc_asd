## utils
library("here")
library("sessioninfo")

## vis
library("spatialLIBD")
library("ggplot2")

library("HDF5Array")
## Load SPE data
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
spe


colnames(colData(spe))
#  [1] "sample_id"                       "in_tissue"                      
#  [3] "array_row"                       "array_col"                      
#  [5] "10x_graphclust"                  "10x_kmeans_10_clusters"         
#  [7] "10x_kmeans_2_clusters"           "10x_kmeans_3_clusters"          
#  [9] "10x_kmeans_4_clusters"           "10x_kmeans_5_clusters"          
# [11] "10x_kmeans_6_clusters"           "10x_kmeans_7_clusters"          
# [13] "10x_kmeans_8_clusters"           "10x_kmeans_9_clusters"          
# [15] "key"                             "sum_umi"                        
# [17] "sum_gene"                        "expr_chrM"                      
# [19] "expr_chrM_ratio"                 "ManualAnnotation"               
# [21] "slide"                           "array"                          
# [23] "brain_id"                        "diagnosis"                      
# [25] "race"                            "sex"                            
# [27] "age"                             "pmi"                            
# [29] "mod"                             "overlaps_tissue"                
# [31] "scran_low_lib_size_low_mito"     "scran_discard"                  
# [33] "scran_low_lib_size"              "scran_low_n_features"           
# [35] "scran_high_subsets_Mito_percent" "edge_spots"                     
# [37] "edge_distance"


## Find marker genes
human_markers <-
    c(
        "SNAP25",
        "MBP",
        "MOBP",
        "PCP4",
        "RELN",
        "AQP4",
        "CUX2",
        "CCK",
        "HPCAL1",
        "NR4A2",
        "RORB"
    )

excitatory_neuron <- c("SLC17A6", "SLC17A7")

inhibitory_neuron <- c("GAD1", "GAD2")

asd_markers <- 
  c(
    "GRIN2B",#autosomal recessive, synapse regulation
    "SYNGAP1",#autosomal recessive, synapse regulation
    "ANK2",#autosomal recessive, actin regulation
    "TBR1", #autosomal recessive, transcription regulators
    "NLGN3" #X-linked, cell adhesion molecules
)

asd_degs <- c("SHANK3", "CNTNAP2", "FMR1", "SYNGAP1", "CHD8", "NRXN1", "NLGN3", "GRIN2B", "GABRB3")
LA_other_covars <- c("HDAC2", "EPS15") #"ADAR", "VIPR2" 
## Locate the marker genes
human_markers_search <-
    rowData(spe)$gene_search[match(human_markers, rowData(spe)$gene_name)]
#  [1] "SNAP25; ENSG00000132639" "MBP; ENSG00000197971"   
#  [3] "MOBP; ENSG00000168314"   "PCP4; ENSG00000183036"  
#  [5] "RELN; ENSG00000189056"   "AQP4; ENSG00000171885"  
#  [7] "CUX2; ENSG00000111249"   "CCK; ENSG00000187094"   
#  [9] "HPCAL1; ENSG00000115756" "NR4A2; ENSG00000153234" 
# [11] "RORB; ENSG00000198963"  

excitatory_neuron_search <-
    rowData(spe)$gene_search[match(excitatory_neuron, rowData(spe)$gene_name)]
#[1] "SLC17A6; ENSG00000091664" "SLC17A7; ENSG00000104888"

inhibitory_neuron_search <-
    rowData(spe)$gene_search[match(inhibitory_neuron, rowData(spe)$gene_name)]
#[1] "GAD1; ENSG00000128683" "GAD2; ENSG00000136750"


asd_markers_search <- 
    rowData(spe)$gene_search[match(asd_markers, rowData(spe)$gene_name)]
# [1] "GRIN2B; ENSG00000273079"  "SYNGAP1; ENSG00000197283"
# [3] "ANK2; ENSG00000145362"    "TBR1; ENSG00000136535"   
# [5] "NLGN3; ENSG00000196338" 

asd_degs_search <- 
    rowData(spe)$gene_search[match(asd_degs, rowData(spe)$gene_name)]
# [1] "SHANK3; ENSG00000251322"  "CNTNAP2; ENSG00000174469"
# [3] "FMR1; ENSG00000102081"    "SYNGAP1; ENSG00000197283"
# [5] "CHD8; ENSG00000100888"    "NRXN1; ENSG00000179915"  
# [7] "NLGN3; ENSG00000196338"   "GRIN2B; ENSG00000273079" 
# [9] "GABRB3; ENSG00000166206"  

LA_other_covars_search <- 
    rowData(spe)$gene_search[match(LA_other_covars, rowData(spe)$gene_name)]

spe$sample_id
## Make a grid plot for each marker
for (i in human_markers_search) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "counts",
        geneid = i,
        pdf = here::here("plots", "02a_marker_genes", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}

for (i in excitatory_neuron_search) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "counts",
        geneid = i,
        pdf = here::here("plots", "02a_marker_genes", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}


for (i in inhibitory_neuron_search) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "counts",
        geneid = i,
        pdf = here::here("plots", "02a_marker_genes", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}

for (i in asd_markers_search) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "counts",
        geneid = i,
        pdf = here::here("plots", "02a_marker_genes", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}

for (i in asd_degs_search) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "logcounts",
        geneid = i,
        pdf = here::here("plots", "02a_marker_genes", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}

for (i in LA_other_covars_search) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "logcounts",
        geneid = i,
        pdf = here::here("plots", "02a_marker_genes", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}

vis_grid_clus(spe,
              sort_clust = FALSE,
              clustervar = "10x_kmeans_10_clusters",
              pdf = here("plots", "02a_marker_genes", "spe_10x_kmeans_10_clusters.pdf"),
              sample_order = unique(spe$sample_id),
              point_size = 2.5
)

vis_grid_clus(spe,
              sort_clust = FALSE,
              clustervar = "10x_graphclust",
              pdf = here("plots", "02a_marker_genes", "spe_10x_graphclust.pdf"),
              sample_order = unique(spe$sample_id),
              point_size = 2.5
)

vis_grid_clus(spe,
              sort_clust = FALSE,
              clustervar = "10x_kmeans_2_clusters",
              pdf = here("plots", "02a_marker_genes", "spe_10x_kmeans_2_clusters.pdf"),
              sample_order = unique(spe$sample_id),
              point_size = 2.5
)

vis_grid_clus(spe,
              sort_clust = FALSE,
              clustervar = "10x_kmeans_6_clusters",
              pdf = here("plots", "02a_marker_genes", "spe_10x_kmeans_6_clusters.pdf"),
              sample_order = unique(spe$sample_id),
              point_size = 2.5
)


#-------------------------- Reproducibility information -----------------------#

print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()


# 
# ─ Session info ───────────────────────────────────────────────────────────────────────────
#  setting  value
#  version  R version 4.4.0 Patched (2024-05-22 r86590)
#  os       Rocky Linux 9.4 (Blue Onyx)
#  system   x86_64, linux-gnu
#  ui       X11
#  language (EN)
#  collate  en_US.UTF-8
#  ctype    en_US.UTF-8
#  tz       US/Eastern
#  date     2024-10-18
#  pandoc   3.1.13 @ /jhpce/shared/community/core/conda_R/4.4/bin/pandoc
# 
# ─ Packages ───────────────────────────────────────────────────────────────────────────────
#  package              * version   date (UTC) lib source
#  abind                  1.4-5     2016-07-21 [2] CRAN (R 4.4.0)
#  AnnotationDbi          1.66.0    2024-05-01 [2] Bioconductor 3.19 (R 4.4.0)
#  AnnotationHub          3.12.0    2024-04-30 [2] Bioconductor 3.19 (R 4.4.0)
#  attempt                0.3.1     2020-05-03 [2] CRAN (R 4.4.0)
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
#  bslib                  0.8.0     2024-07-29 [2] CRAN (R 4.4.0)
#  cachem                 1.1.0     2024-05-16 [2] CRAN (R 4.4.0)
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
#  ggrepel                0.9.5     2024-01-10 [2] CRAN (R 4.4.0)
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
#  locfit                 1.5-9.10  2024-06-24 [2] CRAN (R 4.4.0)
#  magick                 2.8.4     2024-07-14 [2] CRAN (R 4.4.0)
#  magrittr               2.0.3     2022-03-30 [2] CRAN (R 4.4.0)
#  maps                   3.4.2     2023-12-15 [2] CRAN (R 4.4.0)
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
#  profvis                0.3.8     2023-05-02 [2] CRAN (R 4.4.0)
#  promises               1.3.0     2024-04-05 [2] CRAN (R 4.4.0)
#  purrr                  1.0.2     2023-08-10 [2] CRAN (R 4.4.0)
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
#  SpatialExperiment    * 1.14.0    2024-05-01 [2] Bioconductor 3.19 (R 4.4.0)
#  spatialLIBD          * 1.16.2    2024-05-28 [2] Bioconductor 3.19 (R 4.4.0)
#  statmod                1.5.0     2023-01-06 [2] CRAN (R 4.4.0)
#  stringi                1.8.4     2024-05-06 [2] CRAN (R 4.4.0)
#  stringr                1.5.1     2023-11-14 [2] CRAN (R 4.4.0)
#  SummarizedExperiment * 1.34.0    2024-05-01 [2] Bioconductor 3.19 (R 4.4.0)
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