## Load necessary libraries

library("spatialLIBD")
library("scran")
library("tidyverse")
library("here")
library("lobstr")
library("sessioninfo")
library("scater")
# code adapted from https://github.com/LieberInstitute/Habenula_Visium/blob/devel/code/02_build_spe/02_scran_exploratory_QCs.R

## Create directory plots
dir_plots <- here::here("plots", "02_build_spe", "02_scran_exploratory_QC")
if (!dir.exists(dir_plots)) {
    dir.create(dir_plots, showWarnings = FALSE, recursive = TRUE)
}

## Set directory data
dir_rdata <- here("processed-data", "02_build_spe")

## set path to raw and pre-filtered data
spe_in_path <- here("processed-data", "02_build_spe", "spe.rds")
raw_in_path <- here("processed-data", "02_build_spe", "spe_raw.rds")

## load Datasets
spe_raw <- readRDS(raw_in_path)
cat("Initial number of spots:", dim(spe_raw)[2], "\n")
# Initial number of spots: 54912 

spe <- readRDS(spe_in_path)
cat("Initial number of spots:", dim(spe)[2], "\n")
# Initial number of spots: 49415

## Set some initials for managing spot size in the plots
var_height <- 24 # 24/3=8
var_width <- 36 # 36/4=9
var_point_size <- 2.2 #3 #2.75 #2.5 starts overlapping #2 #1.5

set.seed(20241014)
# original code copied from https://github.com/LieberInstitute/spatialDLPFC/blob/14a1f253a92e43c01fec3cc3077a9b2cf9ce9fc0/code/analysis/01_build_spe/01_build_spe.R#L216-L221

## Inspect in vs outside of tissue

## Get number of TRUE spots in tissue
in_tissue_spots <- map(unique(spe_raw$sample_id), ~ summary(spe_raw$in_tissue[spe_raw$sample_id == .x] == TRUE))
in_tissue_spots_F <- sum(as.numeric(sapply(in_tissue_spots, "[[", 2)))
in_tissue_spots_T <- sum(as.numeric(sapply(in_tissue_spots, "[[", 3)))

print(paste0("Spots in tissue FALSE: ", in_tissue_spots_F, " TRUE: ", in_tissue_spots_T))
#[1] "Spots in tissue FALSE: 5496 TRUE: 49416"

vis_grid_clus(
    spe = spe_raw,
    clustervar = "in_tissue",
    height = var_height, 
    width = var_width, 
    point_size = var_point_size, # 1.5
    pdf = here(dir_plots, "all_in_tissue_grid.pdf"),
    sort_clust = FALSE,
    colors = c("TRUE" = "grey90", "FALSE" = "orange")
)

## -----------------------------
## Out-tissue metrics

lst_out_counts <- c(
    sum_umi = "out_tissue_sum_umi.pdf",
    sum_gene = "out_tissue_sum_gene.pdf",
    expr_chrM_ratio = "out_tissue_expr_chrM_ratio.pdf"
)

print("Ploting out-tissues metrics")

map2(as.vector(names(lst_out_counts)), as.vector(lst_out_counts), ~ vis_grid_gene(
    spe = spe_raw[, which(!colData(spe_raw)$in_tissue)],
    geneid = .x,
    height = var_height, 
    width = var_width, 
    point_size = var_point_size, # 1.5
   #auto_crop = FALSE,
    pdf = here(dir_plots, .y),
    assayname = "counts"
))

print("Plots done!")

summary(spe_raw$sum_umi[which(!colData(spe_raw)$in_tissue)])
   # Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   #    2      70     243    1393    1076   58245

summary(spe_raw$sum_gene[which(!colData(spe_raw)$in_tissue)])
   # Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   #  2.0    65.0   213.5   754.7   835.2 10054.0 

summary(spe_raw$expr_chrM_ratio[which(!colData(spe_raw)$in_tissue)])
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.06322 0.08984 0.10344 0.12864 0.66667 

map(unique(spe_raw$sample_id), ~ summary(spe_raw$expr_chrM_ratio[spe_raw$sample_id == .x]))
# [[1]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.01575 0.05813 0.06974 0.07501 0.08474 0.26781 
# 
# [[2]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.05882 0.29321 0.34343 0.35504 0.40541 0.75000 
# 
# [[3]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.09674 0.11291 0.11406 0.12908 0.33333 
# 
# [[4]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.01974 0.03131 0.04231 0.05627 0.50000 
# 
# [[5]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.05507 0.06831 0.07522 0.08696 0.23347 
# 
# [[6]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.01361 0.04743 0.06179 0.06477 0.07805 0.20462 
# 
# [[7]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.06498 0.08043 0.08975 0.10237 0.28625 
# 
# [[8]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.07655 0.09726 0.10541 0.12794 0.24795 
# 
# [[9]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.    NA's 
#  0.0000  0.1120  0.1488  0.1534  0.1867  0.7143       1 
# 
# [[10]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.03316 0.05093 0.05210 0.06745 0.20000 
# 
# [[11]]
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.07045 0.08062 0.08538 0.09437 0.26923 

head(table(spe_raw$sum_umi[which(!colData(spe_raw)$in_tissue)]))
 # 2  3  4  5  6  7 
 # 3  4  8 12 13 13 

## -----------------------------
## in-tissue metrics

lst_in_counts <- c(
    sum_umi = "in_tissue_sum_umi.pdf",
    sum_gene = "in_tissue_sum_gene.pdf",
    expr_chrM_ratio = "in_tissue_expr_chrM_ratio.pdf"
)

print("Ploting in-tissues plots")

map2(as.vector(names(lst_in_counts)), as.vector(lst_in_counts), ~ vis_grid_gene(
    spe = spe,
    geneid = .x,
    height = var_height, # 8
    width = var_width, # 9
    point_size = var_point_size, #1.5
    # return_plots = TRUE,
    pdf = here(dir_plots, .y),
    assayname = "counts"
))

print("Plots done!")

summary(spe$sum_umi)
   # Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   #    1    1870    5527    7766   10772  143025 
map(unique(spe$sample_id), ~ summary(spe$sum_umi[spe$sample_id == .x]))

summary(spe$sum_gene)
   # Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
   #    1    1261    2992    3139    4633   11839 
map(unique(spe$sample_id), ~ summary(spe$sum_gene[spe$sample_id == .x]))

summary(spe$expr_chrM_ratio)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.05838 0.08078 0.11098 0.12098 0.75000 
map(unique(spe$sample_id), ~ summary(spe$expr_chrM_ratio[spe$sample_id == .x]))

## -----------------------------
## All in and out tissue metrics

lst_all_counts <- c(
    sum_umi = "all_sum_umi.pdf",
    sum_gene = "all_sum_gene.pdf",
    expr_chrM_ratio = "all_expr_chrM_ratio.pdf"
)

print("Ploting ALL in and out tissues plots")

map2(as.vector(names(lst_all_counts)), as.vector(lst_all_counts), ~ vis_grid_gene(
    spe = spe_raw,
    geneid = .x,
    height = var_height, # 8
    width = var_width, # 9
    point_size = var_point_size, #1.5
    # return_plots = TRUE,
    pdf = here(dir_plots, .y),
    assayname = "counts"
))

print("Plots done!")


## =============================================================================

## Add additional QC metrics, followed by filtering data on edge spots

## Adapting code from https://github.com/LieberInstitute/Habenula_Visium/blob/0e020dd1a580b2bcea130057a2d7c01e5f928001/code/04_harmony_BayesSpace/01-filter_normalize.R#L29C1-L150C1

cat("Initial number of spots:", dim(spe)[2], "\n")
# Initial number of spots: 49415 

# Preliminary QC
spe <- spe[
    rowSums(assays(spe)$counts) > 0,
    (colSums(assays(spe)$counts) > 0) & spe$in_tissue
]


cat("Number of spots after preliminary QC:", dim(spe)[2], "\n")
# Number of spots after preliminary QC: 49415 


## Metrics QC
metrics_qc <- function(spe) {
    qc_df <- data.frame(
        log2sum = log2(spe$sum_umi),
        log2detected = log2(spe$sum_gene),
        subsets_Mito_percent = spe$expr_chrM_ratio * 100,
        sample_id = spe$sample_id
    )
    head(qc_df)
    
    
    qcfilter <- DataFrame(
        low_lib_size = isOutlier(
            qc_df$log2sum,
            type = "lower",
            log = TRUE,
            batch = qc_df$sample_id
        ),
        low_n_features = isOutlier(
            qc_df$log2detected,
            type = "lower",
            log = TRUE,
            batch = qc_df$sample_id
        ),
        high_subsets_Mito_percent = isOutlier(
            qc_df$subsets_Mito_percent,
            type = "higher",
            batch = qc_df$sample_id
        )
    )
    qcfilter$discard <-
        (qcfilter$low_lib_size |
            qcfilter$low_n_features) | qcfilter$high_subsets_Mito_percent


    spe$scran_low_lib_size_low_mito <-
        factor(
            qcfilter$low_lib_size &
                qc_df$subsets_Mito_percent < 0.5,
            levels = c("TRUE", "FALSE")
        )

    spe$scran_discard <-
        factor(qcfilter$discard, levels = c("TRUE", "FALSE"))
    spe$scran_low_lib_size <-
        factor(qcfilter$low_lib_size, levels = c("TRUE", "FALSE"))
    spe$scran_low_n_features <-
        factor(qcfilter$low_n_features, levels = c("TRUE", "FALSE"))
    spe$scran_high_subsets_Mito_percent <-
        factor(qcfilter$high_subsets_Mito_percent,
            levels = c("TRUE", "FALSE")
        )

    ## Find edge spots
    spots <- data.frame(
        row = spe$array_row,
        col = spe$array_col,
        sample_id = spe$sample_id
    )

    # edge_spots_row <-
    #   group_by(spots, sample_id, row) %>% summarize(min_col = min(col), max_col = max(col))
    edge_spots_row <-
        group_by(spots, sample_id, row) %>% mutate(min_col = min(col), max_col = max(col))
    # edge_spots_col <-
    #   group_by(spots, sample_id, col) %>% summarize(min_row = min(row), max_row = max(row))
    edge_spots_col <-
        group_by(spots, sample_id, col) %>% mutate(min_row = min(row), max_row = max(row))

    spots <-
        left_join(spots, edge_spots_row) %>% left_join(edge_spots_col)
    spots$edge_spots <-
        with(
            spots,
            row == min_row | row == max_row | col == min_col | col == max_col
        )

    head(spots, n = 3)
    
    
    spots$row_distance <-
        with(spots, pmin(abs(row - min_row), abs(row - max_row)))
    spots$col_distance <-
        with(spots, pmin(abs(col - min_col), abs(col - max_col)))
    ## spots$edge_distance <- with(spots, sqrt(row_distance^2 + col_distance^2))
    ## The above is from:
    ## sqrt((x_1 - x_2)^2 + (y_1 - y_2)^2)
    ## but it was wrong, here's a case the the smallest distance is on the column:
    ## sqrt(0^2 + col_distance^2) = col_distance
    spots$edge_distance <-
        with(spots, pmin(row_distance, col_distance))


    spe$edge_spots <-
        factor(spots$edge_spots, levels = c("TRUE", "FALSE"))
    spe$edge_distance <- spots$edge_distance


    spe$scran_low_lib_size_edge <-
        factor(
            qcfilter$low_lib_size &
                spots$edge_distance < 1,
            levels = c("TRUE", "FALSE")
        )

    return(spe)
}

spe <- metrics_qc(spe)


# Compute metrics_qc for spe and directly merge with spe_raw
spe_raw_qc <- spe_raw

# Extract colData from metrics_qc(spe) and merge it with spe_raw directly
colData(spe_raw_qc) <- left_join(
  as.data.frame(colData(spe_raw_qc)), 
  as.data.frame(colData(metrics_qc(spe)))
) |> 
  DataFrame()


lobstr::obj_size(spe)

#to keep the colnames() and maintain the rownames()
original_rownames <- rownames(colData(spe_raw))
rownames(colData(spe_raw_qc)) <- original_rownames

## Save object with metrics_qc()
saveRDS(spe_raw_qc, file.path(dir_rdata, "02_spe_raw_qc.rds"))
message("Dimension of spe_raw_qc")
dim(spe_raw_qc)

message("colnames spe_raw_qc: ")
colnames(colData(spe_raw_qc))
# spe_raw<- readRDS(here("processed-data", "02_build_spe", "spe_raw.rds"))
# spe_raw_qc<- readRDS(here("processed-data", "02_build_spe", "02_spe_raw_qc.rds"))


# ==============================================================================

##Outliers - Violin plot

message(Sys.time(), "- Scran Outlier Violin Plots")

pdf(here(dir_plots, "spe_QC_outliers_violin_plots.pdf"), width = 21)

plotColData(spe[,spe$in_tissue], x = "sample_id", y = "sum_umi", colour_by = "scran_low_lib_size") +
    ggtitle("sum_umi") + theme(text = element_text(size = 14), axis.text=element_text(size=12), axis.text.x = element_text(vjust = 0.5, hjust = 0.5))+
    facet_wrap(~ spe$in_tissue, scales = "free_x", nrow = 1)

plotColData(spe[,spe$in_tissue], x = "sample_id", y = "sum_gene", colour_by = "scran_low_n_features") +
    ggtitle("sum_gene") + theme(text = element_text(size = 14), axis.text=element_text(size=12), axis.text.x = element_text(vjust = 0.5, hjust = 0.5))+
    facet_wrap(~ spe$in_tissue, scales = "free_x", nrow = 1)

plotColData(spe[,spe$in_tissue], x = "sample_id", y = "expr_chrM_ratio", colour_by = "scran_high_subsets_Mito_percent") +
    ggtitle("expr_chrM_ratio") + theme(text = element_text(size = 14), axis.text=element_text(size=12), axis.text.x = element_text(vjust = 0.5, hjust = 0.5))+
    facet_wrap(~ spe$in_tissue, scales = "free_x", nrow = 1)

dev.off()

# ==============================================================================

## Locate low library size spots on the edge
addmargins(table("Low_libsize_edge" = spe$scran_low_lib_size_edge))


# ==============================================================================
## plot low library size spots in-tissues & in the edge
## egde_distance sample plots
# edge_distance https://github.com/LieberInstitute/Visium_SPG_AD/blob/master/plots/07_spot_qc/egde_distance_wholegenome.pdf
# https://github.com/LieberInstitute/Visium_SPG_AD/blob/master/plots/07_spot_qc/scran_targeted_low_lib_size_vs_edge_distance.pdf
# https://github.com/LieberInstitute/Visium_SPG_AD/blob/master/plots/07_spot_qc/scran_targeted_low_lib_size.pdf


## -----------------------------
## scran in-tissue metrics


## low library size in-tissue edge distance

vis_grid_gene(
    spe = spe,
    geneid = "edge_distance",
    height = var_height,
    width = var_width,
    point_size = var_point_size, #1.5
    # return_plots = TRUE,
    pdf = here(dir_plots, "in_tissue_egde_distance.pdf"),
    spatial = FALSE,
    minCount = -1,
    cont_colors = viridisLite::viridis(21, direction = -1),
    assayname = "counts"
)



print("Ploting in tissue scran metrics")

lst_in_scran_counts <- c(
    scran_low_lib_size = "in_tissue_scran_low_lib_size.pdf",
    scran_low_lib_size_edge = "in_tissue_scran_low_lib_size_edge.pdf",
    scran_high_subsets_Mito_percent = "in_tissue_scran_high_Mito_percent.pdf"
)
lst_size_spot <- c((var_point_size + 1), (var_point_size + 1.5), (var_point_size + 1))
lst_scran_vars <- list((names(lst_in_scran_counts)), (lst_in_scran_counts), lst_size_spot)

plt_scran_func <- function(idvar, pdf_name, spot_s) {
    vis_grid_clus(
        spe = spe,
        clustervar = idvar,
        height = var_height, # 8
        width = var_width, # 9
        point_size = spot_s,
        pdf = here(dir_plots, pdf_name),
        sort_clust = FALSE,
        colors = c("TRUE" = "blue", "FALSE" = "grey90")
    )
}

pmap(lst_scran_vars, plt_scran_func)


## low library size and chrM ratios

low_library <- map(unique(spe$sample_id), ~ summary(spe$scran_low_lib_size[spe$sample_id == .x]))
low_library_T <- sum(as.numeric(sapply(low_library, "[[", 1)))
low_library_T

low_library_edge <- map(unique(spe$sample_id), ~ summary(spe$scran_low_lib_size_edge[spe$sample_id == .x]))
low_library_edge_T <- sum(as.numeric(sapply(low_library_edge, "[[", 1)))
low_library_edge_F <- sum(as.numeric(sapply(low_library_edge, "[[", 2)))

print(paste0("Low library edge FALSE: ", low_library_edge_F, " TRUE: ", low_library_edge_T))

## Get summary for chrM ratio versus high_subsets_Mito_percent detected by scran for reference

map(unique(spe$sample_id), ~ summary(spe$expr_chrM[spe$sample_id == .x]))
map(unique(spe$sample_id), ~ sum(spe$expr_chrM[spe$sample_id == .x]))

map(unique(spe$sample_id), ~ summary(spe$expr_chrM_ratio[spe$sample_id == .x] * 100))
map(unique(spe$sample_id), ~ summary(spe$scran_high_subsets_Mito_percent[spe$sample_id == .x]))
map(unique(spe$sample_id), ~ head(spe$scran_high_subsets_Mito_percent[spe$sample_id == .x])) # boolean
# map(unique(spe$sample_id), ~ (spe$expr_chrM_ratio * 100))
# colnames(colData(spe))


# ==============================================================================
## Drop spots with a low library size that are on the edge

cat("Initial number of spots:", dim(spe)[2], "\n")

spe <- spe[, spe$scran_low_lib_size_edge == "FALSE"]
cat(
    "Number of spots after removed low library size spots on the tissue edge:",
    dim(spe)[2],
    "\n"
)


lobstr::obj_size(spe)



## Second round to remove any remaining empty spots and/or genes with zero counts

spe <- spe[
    rowSums(assays(spe)$counts) > 0,
    (colSums(assays(spe)$counts) > 0) & spe$in_tissue
]
# spe1 <- spe$in_tissue[ (rowSums(assays(spe)$counts) > 0), (colSums(assays(spe)$counts) > 0) ]

cat("Number of spots after preliminary QC:", dim(spe)[2], "\n")


# Note: save the object here to use in the app

saveRDS(spe, file.path(dir_rdata, "spe_qc_low_lib_edge.rds"))


# ==============================================================================

## Additional QC. Drop spots with high chrM percentage marked as outlier by scran

spe <- spe[, spe$scran_high_subsets_Mito_percent == "FALSE"]
cat(
    "Number of spots after removed low library size spots on the tissue edge:",
    dim(spe)[2],
    "\n"
)


## Save object with metrics_qc()
saveRDS(spe, file.path(dir_rdata, "spe_qc_low_lib_edge_HighM.rds"))


# ==============================================================================

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()




