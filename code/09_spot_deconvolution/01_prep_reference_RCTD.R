# https://www.bioconductor.org/packages/release/bioc/vignettes/spacexr/inst/doc/rctd-tutorial.html
# https://github.com/LieberInstitute/LFF_spatial_ERC/blob/devel/code/15_spot_deconvolution/01_runRCTD.R
# https://github.com/LieberInstitute/spatial_hpc/blob/5027b4ffbdb01566189f5674917e3b2539d79068/code/spot_deconvo/RCTD/02_prepare_myRCTD.R

#### load libraries ####
library("spatialLIBD")
library("ggplot2")
library("SpatialExperiment")
library("SummarizedExperiment")
library("spacexr")
library("HDF5Array")
library("here")
library("sessioninfo")


#### set up directories ####
# plot_dir <- here("plots", "09_spot_deconvolution", "01_prep_reference_RCTD")
# if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "09_spot_deconvolution", "01_prep_reference_RCTD")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)


## reference data
# an annotated reference dataset, which is used to learn cell type profiles-
# could be snRNA-seq, scRNA-seq or Cell type-specific bulk RNA sequencing
message(Sys.time(), " - Load sn ref data")
# sce <- "/dcs04/lieber/lcolladotor/deconvolution_LIBD4030/DLPFC_snRNAseq/processed-data/sce/sce_DLPFC.Rdata"
# load(sce)
# ref_path <-"/dcs04/lieber/lcolladotor/deconvolution_LIBD4030/DLPFC_snRNAseq/processed-data/sce/sce_DLPFC_annotated/sce_DLPFC_annotated"
# sce <- HDF5Array::loadHDF5SummarizedExperiment(ref_path)
sce_path_zip <- fetch_data("spatialDLPFC_snRNAseq")
sce_path <- unzip(sce_path_zip, exdir = tempdir())
sce <- HDF5Array::loadHDF5SummarizedExperiment(
    file.path(tempdir(), "sce_DLPFC_annotated")
    )

message("Dimension reference: ")
dim(sce)

# Row names should be unique gene names
rowData(sce)
rownames(sce) <- rowData(sce)$gene_id ## change to gene_ids. previously gene_name
#sce <- sce[!duplicated(rownames(sce)), ]
stopifnot(!any(duplicated(rownames(sce)))) # not duplicated now

# column names should be unique cell barcodes
#colnames(sce) <- sce$Barcode ## causing duplicates

# colData(sce)
stopifnot(!any(duplicated(colnames(sce))))

# copy sum umi col to nUMI
sce$nUMI <- sce$sum

colnames(colData(sce))
#  [1] "Sample"                "Barcode"               "key"
#  [4] "SAMPLE_ID"             "pos"                   "BrNum"
#  [7] "round"                 "Position"              "age"
# [10] "sex"                   "diagnosis"             "sum"
# [13] "detected"              "subsets_Mito_sum"      "subsets_Mito_detected"
# [16] "subsets_Mito_percent"  "total"                 "high_mito"
# [19] "low_sum"               "low_detected"          "discard_auto"
# [22] "doubletScore"          "prelimCluster"         "collapsedCluster"
# [25] "kmeans"                "sizeFactor"            "cellType_broad_k"
# [28] "cellType_k"            "cellType_broad_hc"     "cellType_hc"
# [31] "cellType_layer"        "layer_annotation"      "nUMI"

## cell type
# https://github.com/LieberInstitute/spatialDLPFC/blob/53fcbf53ec3e03ac41083812695d62b678ea57e4/code/spot_deconvo/05-shared_utilities/01-r_to_python.R#L60-L64

#table(sce$cell_type_anno)
message("table: cellType_broad_hc")
table(sce$cellType_broad_hc)
sce_filtered <- sce[, sce$cellType_broad_hc != "Ambiguous"]
message("After droppinf ambiguous cell types table: cellType_broad_hc")
table(sce_filtered$cellType_broad_hc)
message("Dimensions after dropping ambigiuous cell types:")
dim(sce_filtered)

message("\n table: cellType_layer")
table(sce$cellType_layer, useNA = "always")
 #       Astro    EndoMural        Micro        Oligo          OPC   Excit_L2/3
 #        3979         2157         1601        10894         1940           82
 #    Excit_L3 Excit_L3/4/5     Excit_L4     Excit_L5   Excit_L5/6     Excit_L6
 #       10459         3043         2388         2505         2487         1792
 # Excit_ambig        Inhib         <NA>
 #        2053        11067        21157 <- same as ambibuous ccelltype in broad

# sce2 <- sce[, sce$cellType_layer != "Excit_ambig"] ## error for NAs
# message("After dropping ambiguous cell types table: cellType_layer")
# table(sce2$cellType_layer)
# message("Dimensions after dropping Excit_ambig cell types:")
# dim(sce2)
message("\n table: cellType_layer after dropping ambiguous cell types")
table(sce_filtered$cellType_layer, useNA = "always")

message("modify celltype names: change '/' to '_'")
levels(sce_filtered$cellType_layer) <- gsub("/", "_", levels(sce_filtered$cellType_layer))
levels(sce_filtered$cellType_layer)

message("\n table: layer_annotation")
table(sce$layer_annotation, useNA = "always")

## query data
# a spatial transcriptomics dataset, which contains pixels for deconvolution- DLPFC_ASD
message(Sys.time(), " - Load DLPFC ASD spe data")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))

head(spatialCoords(spe))

# copy sum umi col to nUMI
spe$nUMI <- spe$sum_umi

# Row names should be unique gene names
rowData(spe)
stopifnot(!any(duplicated(rownames(spe))))

# column names should be unique spot barcodes
# colData(spe)
stopifnot(!any(duplicated(colnames(spe))))

# Examine pixels. (optional)
print(dim(assay(spe)))

common_genes <- intersect(rownames(spe), rownames(sce_filtered))
message("length common genes:")
length(common_genes)

#### prep RTCD data ####
message(Sys.time(), " - Prep RCDT (broad) data") ##maximum here is 24809
rctd_data_broad <- createRctd(spe, sce_filtered, UMI_min = 2, ref_n_cells_max = 25000, cell_type_col = "cellType_broad_hc") # max(table(sce_filtered$cellType_broad_hc))

# Save the RCTD object to file
saveRDS(rctd_data_broad, file = here(data_dir, "rctd_data_cellType_broad_hc.rds"))

message(Sys.time(), " - Prep RCDT (layer) data") ##maximum here is 11067
rctd_data_layer <- createRctd(spe, sce_filtered, UMI_min = 2, ref_n_cells_max = 25000, cell_type_col = "cellType_layer")

# Save the RCTD object to file
saveRDS(rctd_data_layer, file = here(data_dir, "rctd_data_cellType_layer.rds"))


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

