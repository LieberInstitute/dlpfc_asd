library("spatialLIBD")
library("tidyverse")
library("scran")
library("scater")
library("here")
library("sessioninfo")
library("patchwork")


#### set up dirs, load spe ####
plot_dir <- here("plots", "02_build_spe", "04_QC_spe", "final_dataset")

data_dir <- here("processed-data", "02_build_spe", "04_QC_spe", "final_dataset")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

## load spe
spe <- readRDS(here("processed-data", "02_build_spe","final_dataset", "02_final_spe_raw_qc.rds"))
colnames(colData(spe))
dim(spe)

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe)
}
#Removing spots without counts for spe
#[1] 18019 79871

pd <- as.data.frame(colData(spe))

sample_order = sort(unique(spe$sample_id))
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
dim(spotsweeper_data) #[1] 73813  9

pd <- pd|> left_join(spotsweeper_data)
message("dimensions of pd after adding SpotSweeper data")
dim(pd)
#[1] 79871    45


pd |>
    filter(in_tissue) |>
    count(scran_discard, local_outliers) |>
    mutate(percent = 100*n/sum(n))

pd |>
  filter(in_tissue) |>
  summarise(
    sum_umi_outliers = mean(sum_umi_outliers) * 100,
    sum_gene_outliers = mean(sum_gene_outliers) * 100,
    expr_chrM_ratio_outliers = mean(expr_chrM_ratio_outliers) * 100,
    local_outliers = mean(local_outliers) * 100
  )
#   sum_umi_outliers sum_gene_outliers expr_chrM_ratio_outliers local_outliers
# 1        0.1639278         0.1517348                0.1571539      0.3644344

pd <- pd |>
    mutate(scran_qc_anno = factor(ifelse(as.logical(pd$scran_discard), "scran-discard", "scran-None")),
        ss_qc_anno = factor(ifelse(pd$local_outliers, "ss-outliers", "ss-None")),
        drop = pd$local_outliers)

colnames(pd)

pd |>  count(ManualAnnotation)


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

manual_annotations <- manual_annotations |>
    filter(sample_id != "Br5558")         ## no ManualAnnotation in the final dataset

manual_annotations |> count(sample_id, ManualAnnotation)
#   sample_id ManualAnnotation   n
# 1    Br2708   Manual Discard 901
# 2    Br8007   Manual Discard 741
# 3    Br8218   Manual Discard 864
# 4    Br8469   Manual Discard 484
# 5    Br8580   Manual Discard 278

manual_annotations$key <- paste(manual_annotations$spot_name, manual_annotations$sample_id, sep = "_")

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


###after adding manual annotations####
pd |> count(in_tissue, ManualAnnotation, scran_qc_anno, ss_qc_anno, drop)



spe$local_outliers <- pd$local_outliers
spe$scran_qc_anno <- pd$scran_qc_anno
spe$ss_qc_anno <- pd$ss_qc_anno
spe$qc_anno_all <- pd$qc_anno_all
spe$ManualAnnotation <- pd$ManualAnnotation
spe$drop<- pd$drop
spe$sum_umi_outliers <- pd$sum_umi_outliers
spe$sum_gene_outliers <- pd$sum_gene_outliers
spe$expr_chrM_ratio_outliers <- pd$expr_chrM_ratio_outliers


# Compute counts/percent filtered for key QC flags
cat_qc_vars <- c("drop", "ManualAnnotation", "scran_high_lib_size_edge")

for (var in cat_qc_vars) {
    column_data <- colData(spe_plot)[, var]

    counts <- table(column_data, useNA = "ifany")
    print(counts)

    total <- sum(counts)
    cat(paste0("Total: ", total, "\n"))

    # Compute filtered count
    if (is.logical(column_data)) {
        n_filtered <- sum(column_data, na.rm = TRUE)
    } else if (is.factor(column_data)) {
        # If factor has TRUE/FALSE as levels
        if (all(c("TRUE", "FALSE") %in% levels(column_data))) {
            n_filtered <- sum(as.character(column_data) == "TRUE", na.rm = TRUE)
        } else {
            n_filtered <- NA  # handle differently if needed
        }
    } else if (is.character(column_data)) {
        # Example: ManualAnnotation
        n_filtered <- sum(column_data == "Manual Discard", na.rm = TRUE)
    } else {
        n_filtered <- NA
    }

    percent_filtered <- round(100 * n_filtered / length(column_data), 2)
    cat(paste0("Percent of total spots: ", percent_filtered, "%\n"))
}

# column_data spotsweeper outliers
# FALSE  TRUE  <NA>
# 73544   269  6058         ## out_tissue total=6058
# Total: 79871
# Percent of total spots: 0.34%
# column_data
# Manual Discard           <NA>
#           3268          76603
# Total: 79871
# Percent of total spots: 4.09%
# column_data scran_high_lib_size_edge
#  TRUE FALSE  <NA>
#  1659 72154  6058
# Total: 79871
# Percent of total spots: 2.08%


### if using only in_tissue spots: spe_plot
# column_data
# FALSE  TRUE
# 73544   269
# Total: 73813
# Percent of total spots: 0.36%
# column_data
# Manual Discard           <NA>
#           3268          70545
# Total: 73813
# Percent of total spots: 4.43%
# column_data
#  TRUE FALSE
#  1659 72154
# Total: 73813
# Percent of total spots: 2.25%

# median_qc_metrics <- pd |>
#     filter(in_tissue) |>
#     select(sample_id, sum_umi, sum_gene, expr_chrM_ratio) |>
#     pivot_longer(!c(sample_id), names_to = "metric", values_to = "value") |>
#     group_by(sample_id, metric) |>
#     summarise(median = median(value, na.rm = TRUE), .groups = "drop") # Handle NAs
#
# median_qc_metrics$metric <- as.factor(median_qc_metrics$metric)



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

# # A tibble: 3 × 2
#   metric          `mean(diff)`
#   <chr>                  <dbl>
# 1 expr_chrM_ratio    -0.000533
# 2 sum_gene          125.
# 3 sum_umi           456.


message("QCed total spots: ", ncol(spe))

message("QCed spot summary: ")
sample_in_tissue <- table(spe$sample_id[spe$in_tissue])
sort(sample_in_tissue)
in_tissue_spots <- map(unique(spe$sample_id), ~ summary(spe$in_tissue[spe$sample_id == .x] == TRUE))
in_tissue_spots_F <- sum(as.numeric(sapply(in_tissue_spots, "[[", 2))) ##6058
in_tissue_spots_T <- sum(as.numeric(sapply(in_tissue_spots, "[[", 3))) ## 73813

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
#[1] 18019 68672

message("QCed total spots: ", ncol(spe_filtered)) #68672


# === Generate violin plots per QC variable ===
# Filter to only in-tissue spots to remove NAs and speed up plotting
spe_plot <- spe[, spe$in_tissue == TRUE]
# QC variables
qc_vars <- c(
  "sum_umi_outliers",
  "sum_gene_outliers",
  "expr_chrM_ratio_outliers",
  "drop",
  "ManualAnnotation",
  "scran_high_lib_size_edge"
)

# Define which numeric metric goes with which outlier flag
# Adjust the names on the right to match your colData column names (e.g., "sum", "detected")
metric_map <- c(
    "sum_umi_outliers" = "sum_umi",
    "sum_gene_outliers" = "sum_gene",
    "expr_chrM_ratio_outliers" = "expr_chrM_ratio",
    "drop" = "sum_umi",
    "ManualAnnotation" = "sum_umi", # Use sum_umi to see the distribution
    "scran_high_lib_size_edge" = "sum_umi"
)
flag_labels <- c(
    sum_umi_outliers = "Low sum UMI",
    sum_gene_outliers = "Low gene count",
    expr_chrM_ratio_outliers = "High Mitochondrial ratio",
    drop = "Local Outliers (Low sum UMI | Low gene count | High Mito ratio)",
    ManualAnnotation = "Manual Discard",
    scran_high_lib_size_edge = "scran high sum UMI edge"
)

spe_plot$ManualAnnotation_clean <- spe_plot$ManualAnnotation
spe_plot$ManualAnnotation_clean[spe_plot$ManualAnnotation_clean == "Manual Discard"] <- "TRUE"
spe_plot$ManualAnnotation_clean[is.na(spe_plot$ManualAnnotation_clean)] <- FALSE

# ===  Save all plots to a single PDF ===
pdf(here(plot_dir, "QC_violin_plots.pdf"), width = 10, height = 5)

# Loop through the names of the map (the outlier flags)
plots <- lapply(names(metric_map), function(flag) {

    metric <- metric_map[flag] # Get the corresponding numeric column
    plot_flag <- if(flag == "ManualAnnotation") "ManualAnnotation_clean" else flag
    p <- plotColData(
        spe_plot,
        x = "sample_id",
        y = metric, # This numeric column gives you the VIOLIN
        colour_by = plot_flag, # This logical column gives the COLOR
        other_fields = "sample_id",
        point_size = 0.6,
        #point_alpha = 0.5, #Transparent points to see overlaps
        #rasterise = TRUE
  )

  # Log scale is required for 'sum' and 'detected' to see the violin shape clearly
  p <- p +
      scale_y_log10() +
      ggtitle(flag_labels[flag]) +
      facet_wrap(~sample_id, scales = "free_x", nrow = 1) +
      labs(colour = flag) +
      theme_bw() +
      scale_colour_manual(values = c("FALSE" = "#5CACEE", "TRUE" = "red"))+
      theme(
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_blank(),
          panel.background = element_rect(fill = "white", color = NA),
          panel.spacing.x = unit(0.1, "lines"),
          axis.line = element_line(colour = "black")
         # axis.title.x = element_blank()
      )

  return(p)
})

names(plots) <- names(metric_map)
print(plots)
dev.off()


message("All QC violin plots saved to QC_violin_plots.pdf")
#################################################################
library("HDF5Array")
spe_postQC <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
spe_postQC$sample_processing <- ifelse(spe_postQC$sample_id %in% problematic_samples, "batch_2", "batch_1")

colnames(colData(spe_postQC))
dim(spe_postQC)

library("ggplot2")
library("Polychrome")

postQC_data <- as.data.frame(colData(spe_postQC))

domains <- sort(unique(postQC_data$BayesSpace_PCA_Harmony_k11))
pal <- palette36.colors(length(domains))
names(pal) <- domains
tmp <- pal

pal["Sp11D08"] <- tmp["Sp11D09"]
pal["Sp11D09"] <- tmp["Sp11D08"]

pal["Sp11D03"] <- tmp["Sp11D05"]
pal["Sp11D05"]  <- tmp["Sp11D03"]
postQC_data$BayesSpace_PCA_Harmony_k11 <-
    factor(postQC_data$BayesSpace_PCA_Harmony_k11, levels = domains)

domain_order <- c(
  "Sp11D04",
  "Sp11D01",
  "Sp11D08",
  "Sp11D09",
  "Sp11D11",
  "Sp11D02",
  "Sp11D07",
  "Sp11D06",
  "Sp11D10",
  "Sp11D05",
  "Sp11D03"
)
domain_labels <- c(
  "Vasc~SpD04",
  "L1~SpD01",
  "L1~SpD08",
  "L2~SpD09",
  "L3~SpD11",
  "L4~SpD02",
  "L5a~SpD07",
  "L5b~SpD06",
  "L6~SpD10",
  "SWM~SpD05",
  "DWM~SpD03"
)

postQC_data$layerAnno <-
  factor(
    postQC_data$BayesSpace_PCA_Harmony_k11,
    levels = domain_order,
    labels = domain_labels
  )
pal_layer <- pal[as.character(domain_order)]
names(pal_layer) <- domain_labels

qc_vars <- c("sum_umi", "sum_gene", "expr_chrM_ratio")  # metrics

# Optional: per-variable y-axis trimming (NULL = no trimming)
ylims_list <- list(
  sum_umi  = quantile(postQC_data$sum_umi, c(0.01, 0.98), na.rm = TRUE),
 sum_gene = NULL,
 expr_chrM_ratio = quantile(postQC_data$expr_chrM_ratio, c(0, 0.997), na.rm = TRUE)
)

for(v in qc_vars) {

    # File name
    pdf_file <- here(plot_dir, paste0("postQC_", v, "_per_layer-Sp11D.pdf"))
    pdf(pdf_file, width = 10, height = 5)

    p <- ggplot(
        postQC_data,
        aes(x = layerAnno, y = .data[[v]], fill = layerAnno)
    ) +
        geom_boxplot(outlier.shape = NA) +
        scale_fill_manual(values = pal_layer) +
        labs(
            x = "Layer ~ spatial domain",
            y = v,
            fill = "Spatial Domain"
        ) +
        theme_bw(base_size = 16) +
        theme(
            axis.text.x = element_text(angle = 45, hjust = 1, size = 16, colour = "black"),
            axis.text.y = element_text(size = 16, colour = "black"),
            axis.title.x = element_text(size = 18),
            axis.title.y = element_text(size = 18),
            panel.grid = element_blank()
        )

    # Add y-axis limits if defined
    if(!is.null(ylims_list[[v]])) {
        p <- p + coord_cartesian(ylim = ylims_list[[v]])
    }

    print(p)
    dev.off()
}
postQC_data |>
    dplyr::filter(BayesSpace_PCA_Harmony_k11 == "Sp11D01") |>
    dplyr::summarise(
        n = n(),
        min = min(sum_umi, na.rm = TRUE),
        q1  = quantile(sum_umi, 0.25, na.rm = TRUE),
        med = median(sum_umi, na.rm = TRUE),
        q3  = quantile(sum_umi, 0.75, na.rm = TRUE),
        max = max(sum_umi, na.rm = TRUE)
    )
domain_values <- postQC_data$sum_umi[postQC_data$BayesSpace_PCA_Harmony_k11 == "Sp11D01"]
box_stats <- boxplot.stats(domain_values)

box_stats$stats  # [1] = lower whisker, [2] = Q1, [3] = median, [4] = Q3, [5] = upper whisker
box_stats$out    # vector of outliers beyond whiskers


###########################
spe <- readRDS(here("processed-data", "02_build_spe", "04_QC_spe", "final_dataset", "QC_final_spe_raw_app.rds"))
dim(spe)
spe_in <- spe[, spe$in_tissue == TRUE]
dim(spe_in)
library(dplyr)

# Create QC_status column in spe
colData(spe_in)$QC_status <- ifelse(
    (colData(spe_in)$ManualAnnotation == "Manual Discard") |
        as.character(colData(spe_in)$drop) == "TRUE" |
    as.character(colData(spe_in)$scran_high_lib_size_edge) == "TRUE",
    "dropped",
    "kept"
)

shared_spots <- intersect(colnames(spe_in), colnames(spe_postQC))

dim(spe_in)
dim(spe_postQC)
head(colnames(spe_in), 5)
head(colnames(spe_postQC), 5)

tail(colnames(spe_in), 5)
tail(colnames(spe_postQC), 5) ## clustering added suffix
stopifnot(
  identical(rownames(spe_in), rownames(spe_postQC))
)

base_barcode_postQC <- sub("\\.[0-9]+$", "", colnames(spe_postQC))
stopifnot(
  all(base_barcode_postQC %in% colnames(spe_in))
)

# colData(spe_in)$QC_status <- ifelse(
#     (colData(spe_in)$ManualAnnotation == "Manual Discard") |
#         as.character(colData(spe_in)$drop) == "TRUE" |
#     as.character(colData(spe_in)$scran_high_lib_size_edge) == "TRUE",
#     "dropped",
#     "kept"
# )
is_dropped_flag <-
  (colData(spe_in)$ManualAnnotation == "Manual Discard") |
  (as.character(colData(spe_in)$drop) == "TRUE") |
  (as.character(colData(spe_in)$scran_high_lib_size_edge) == "TRUE")

# Explicitly treat NA as FALSE
is_dropped_flag[is.na(is_dropped_flag)] <- FALSE
colData(spe_in)$QC_status <- ifelse(
  is_dropped_flag,
  "dropped",
  "kept"
)

is_dropped <- colData(spe_in)$QC_status == "dropped"
is_dropped[is.na(is_dropped)] <- FALSE  # treat NA as not dropped

colData(spe_in)$vis_clus_k11 <- NA_character_
colData(spe_in)$vis_clus_k11[is_dropped] <- "Dropped"
sum(is_dropped)

## clustering adds key to the end of the tags - to keep it unique
# base_barcode_postQC <- sub("\\.[0-9]+$", "", colnames(spe_postQC))
# bs_k11 <- colData(spe_postQC)$BayesSpace_PCA_Harmony_k11
#  names(bs_k11) <- base_barcode_postQC
# sum(base_barcode_postQC %in% colnames(spe_in))
#
# # 4. Map each cluster (Sp11D01–Sp11D11)
# clusters <- unique(bs_k11)
#
# # Map Sp11D01 from spe_postQC
# spots_sp11d01 <- names(bs_k11)[bs_k11 == "Sp11D01"]
# spots_sp11d01_in <- spots_sp11d01[spots_sp11d01 %in% colnames(spe_in)]
# idx <- match(spots_sp11d01_in, colnames(spe_in))
# str(idx)
# # Keep only non-dropped
# # idx_kept <- idx[!is_dropped[idx]]
#
# colData(spe_in)$vis_clus_k11[idx] <- "Sp11D01"
#
# # Remaining = Other
# colData(spe_in)$vis_clus_k11[is.na(colData(spe_in)$vis_clus_k11)] <- "Other"
#
# # Check counts
# table(colData(spe_in)$vis_clus_k11)



vis_colors <- c(
  dropped = "black",
  #Sp11D01 = "red",
  kept   = "white"
)
vis_grid_clus(
  spe = spe_in,
  clustervar = "QC_status",
  colors = vis_colors,
  pdf_file = here(plot_dir, "spotplot_dropped.pdf")
)

# Create a simplified cluster column
colData(spe_postQC)$vis_clus_k11 <- ifelse(
  colData(spe_postQC)$BayesSpace_PCA_Harmony_k11 == "Sp11D01",
  "SpD01",
  "post_drop"
)

# Define colors
vis_colors <- c(
  SpD01 = "#5A5156",#"red",
  post_drop   = "lightyellow2"
)

# Plot
vis_grid_clus(
  spe = spe_postQC,
  clustervar = "vis_clus_k11",
  colors = vis_colors,
    point_size = 2,
    guide_point_size = 4, # for legend
  pdf_file = here(plot_dir, "spotplot_check-Sp11D01.pdf")
)

p_list <- vis_grid_clus(
    spe = spe_postQC,
    clustervar = "vis_clus_k11",
    colors = vis_colors,
    point_size = 1.2,
    guide_point_size = 4,
    return_plots = TRUE
)
# p_grid <- wrap_plots(p_list) +
#     plot_layout(guides = "collect") &
#     theme(
#         legend.position = "right",
#         legend.text = element_text(size = 24
#     ))
library(patchwork)
library(ggplot2)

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
    plot_layout(guides = "collect") &
    theme(
        legend.position = "right",
        legend.text = element_text(size = 30)
    )
ggsave(
    here(plot_dir, "spotplot_check-Sp11D01_v2.pdf"),
    p_grid,
    width = 24,
    height = 16
)

cluster_var <- "BayesSpace_PCA_Harmony_k11"
drop_domain <- "Sp11D01"

spe_filtered <- spe_postQC[, spe_postQC[[cluster_var]] != drop_domain]
table(colData(spe_filtered)$diagnosis)
#  Autism Control
#   33346   32285

p_list <- vis_grid_gene(
  spe = spe_filtered,
  geneid = "expr_chrM_ratio",
  height = 24,
  width = 36,
  point_size = 2,
  return_plots = TRUE,
  assayname = "counts"
)

p_list <- lapply(p_list, function(p) {
  p + theme(
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16)
  )
})
pdf(here(plot_dir, "expr_chrM_ratio_postQC_postdrop.pdf"), height = 24, width = 36)
print(cowplot::plot_grid(plotlist = p_list))
dev.off()

dir_plots <- here("plots", "04_spe_correct_cluster", "final_dataset", "05_BayesSpace", "clusters_BayesSpace-PCA_Harmony", paste0("PCA_Harmony_k", k_nice),"update_colors")
if(!dir.exists(dir_plots)) dir.create(dir_plots, showWarnings = FALSE, recursive = TRUE)
p_list = vis_grid_clus(
    spe = spe_filtered,
    clustervar = cluster_var,
    pdf_file = here(dir_plots, paste0("QC_",cluster_var, "-ALL.pdf")),
    sort_clust = FALSE,
    colors = pal,
    spatial = FALSE,
    point_size = 2
)
p_list = vis_grid_clus(
    spe = spe_filtered,
    clustervar = cluster_var,
    pdf_file = here(dir_plots, paste0("QC_",cluster_var, "-ALL_with_tissue_layer..pdf")),
    sort_clust = FALSE,
    colors = pal,
    spatial = TRUE,
    point_size = 2
)
sample_ids <- unique(spe_filtered$sample_id)
walk(sample_ids, function(samp){
    spot_plot <- vis_clus(
        spe = spe_filtered,
        sampleid = samp,
        clustervar = cluster_var,
        # sort_clust = FALSE,
        colors = pal,
        point_size = 2
    )
    ggsave(spot_plot, filename = here(dir_plots, paste0("QC_",cluster_var, "-", samp, ".pdf")))
})
##############
## simplified violin plot
################
#create 4 levels
colData(spe_in)$QC_status <- case_when(
  colData(spe_in)$ManualAnnotation == "Manual Discard" ~ "ManualAnnotation",
  as.character(colData(spe_in)$drop) == "TRUE" ~ "local_outliers",
  as.character(colData(spe_in)$scran_high_lib_size_edge) == "TRUE" ~ "scran_high_lib_size_edge",
  TRUE ~ "spots retained"
)
colData(spe_in)$QC_status <- factor(
  colData(spe_in)$QC_status,
  levels = c( "spots retained", "ManualAnnotation", "scran_high_lib_size_edge","local_outliers")
)

df_spots <- as.data.frame(colData(spe_in))
df_spots$diagnosis <- factor(df_spots$diagnosis, levels = c("Control", "Autism"))

# Create log library size
df_spots$log10_umi <- log10(df_spots$sum_umi + 1)

sample_order <- df_spots |>
  distinct(sample_id, diagnosis) |>
  arrange(diagnosis) |>
  pull(sample_id)

df_spots$sample_id <- factor(df_spots$sample_id, levels = sample_order)


library(ggtext)

sample_colors <- df_spots |>
  distinct(sample_id, diagnosis) |>
  mutate(color = ifelse(diagnosis == "Control", "#4F6980", "#B66353"))

label_map <- setNames(
  paste0("<span style='color:", sample_colors$color, "'>",
         sample_colors$sample_id, "</span>"),
  sample_colors$sample_id
)

#  Define colors for QC_status
qc_colors <- c(
  "local_outliers" = "brown4",
  "ManualAnnotation" = "orange",
  "scran_high_lib_size_edge" = "black",
  "spots retained" = "grey70"
)

library(ggplot2)

p <- ggplot(df_spots, aes(x = sample_id, fill = QC_status)) +
  geom_bar(position = "fill") +
  scale_fill_manual(values = qc_colors) +
  scale_x_discrete(labels = label_map) +
  labs(
    y = "Proportion of spots",
    x = "Sample ID",
    fill = "QC Category"
  ) +
  theme_bw() +
  theme(
    axis.title = element_text(size = 18),           # axis titles
    axis.text = element_text(size = 14, colour = "black"),        # axis tick labels
    axis.text.x = element_markdown(angle = 45, hjust = 1, size = 14),  # angled x-axis labels
    legend.title = element_text(size = 16),        # legend title
    legend.text = element_text(size = 14),          # legend labels
    panel.grid = element_blank()
  )

ggsave(
  filename = here(plot_dir, "QC_status_by_sample.png"),
  plot = p,
  width = 10,
  height = 6
)

# Order samples:
spe_in$diagnosis <- factor(spe_in$diagnosis, levels = c("Control", "Autism"))
sample_order <- colData(spe_in) |>
  as.data.frame() |>
  distinct(sample_id, diagnosis) |>
  arrange(diagnosis) |>
  pull(sample_id)

spe_in$sample_id <- factor(spe_in$sample_id, levels = sample_order)
sample_colors <- colData(spe_in) |>
  as.data.frame() |>
  distinct(sample_id, diagnosis) |>
  mutate(diagnosis = as.character(diagnosis),
      label_color = ifelse(diagnosis == "Control", "#4F6980", "#B66353"))

label_map <- setNames(
  paste0("<span style='color:", sample_colors$label_color, "'>",
         sample_colors$sample_id, "</span>"),
  sample_colors$sample_id
)
spe_in <- spe_in[, order(colData(spe_in)$QC_status)] ## adress how the points are plotted

p <- plotColData(spe_in, x = "sample_id", y = "sum_umi", colour_by = "QC_status",
   # jitter_type = TRUE,          # overlay points
    point_size = 0.2             # smaller points
    )

p<- p+
    scale_y_log10() +
    scale_colour_manual(values = qc_colors)+
    #geom_point(size = 0.3, alpha = 0.5) +
    scale_x_discrete(labels = label_map) +  # colored sample IDs
    theme_bw() +
  theme(
    axis.title = element_text(size = 18),           # axis titles
    axis.text = element_text(size = 14, colour = "black"),        # axis tick labels
    axis.text.x = element_markdown(angle = 45, hjust = 1, size = 14),  # angled x-axis labels
    legend.title = element_text(size = 16),        # legend title
    legend.text = element_text(size = 14),          # legend labels
    panel.grid = element_blank()
  ) +
  labs(
    y = "Sum UMI",
    x = "Sample ID",
    colour = "QC Category"
  )+ guides(
    colour = guide_legend(
        override.aes = list(size = 3, alpha = 1)   # bigger points in legend
    ))

# Save
ggsave(here(plot_dir, "violin_QC_overlay.pdf"), p, width = 10, height = 5)
# p2 <- ggplot(df_spots,
#             aes(x = sample_id,
#                 y = log10_umi,
#                 fill = QC_status)) +
#   geom_violin(scale = "width",
#               trim = TRUE,
#               position = position_dodge(width = 0.9)) +
#   scale_fill_manual(values = c(
#     "kept" = "grey70",
#     "ManualAnnotation" = "orange",
#     "drop" = "green4",
#     "scran_high_lib_size_edge" = "black"
#   )) +
#   labs(
#     y = "log10 Library Size (UMIs)",
#     x = "Sample ID",
#     fill = "QC Category"
#   ) +
#   theme_bw() +
#   theme(
#     axis.text.x = element_text(angle = 45, hjust = 1),
#     panel.grid = element_blank()
#   )
#
# ggsave(
#   filename = here(plot_dir, "violin_all_sample.png"),
#   plot = p2,
#   width = 10,
#   height = 6
# )
