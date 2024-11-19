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
spe <- readRDS(here("processed-data", "02_build_spe", "spe_raw.rds"))
colnames(colData(spe))

spe_qc <- readRDS(here("processed-data", "02_build_spe", "spe_qc.rds"))

## Remove spots without counts
if (any(colSums(counts(spe)) == 0)) {
    message("Removing spots without counts for spe")
    spe <- spe[, -which(colSums(counts(spe)) == 0)]
    dim(spe)
}

pd <- as.data.frame(colData(spe))
pd2 <- as.data.frame(colData(spe_qc))
pd3 <- pd |> left_join(pd2) # to drop out-of-tissue NA's for further analysis or just use pd2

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

spotsweeper_data <- read.csv(here("processed-data", "02_build_spe", "03_SpotSweeper", "SpotSweeper_data.csv"), row.names = 1)

head(spotsweeper_data)

pd3 <- pd3|> left_join(spotsweeper_data)
dim(pd3)

pd3 |> 
    filter(in_tissue) |> 
    count(scran_discard, local_outliers) |>
    mutate(percent = 100*n/sum(n))

#   scran_discard local_outliers     n    percent
# 1          TRUE          FALSE  4412  8.9284630
# 2          TRUE           TRUE    80  0.1618942
# 3         FALSE          FALSE 44847 90.7558434
# 4         FALSE           TRUE    76  0.1537995

# with out-of-tissue spots
#   scran_discard local_outliers     n      percent
# 1          TRUE          FALSE  4412  8.928282338
# 2          TRUE           TRUE    80  0.161890886
# 3         FALSE          FALSE 44847 90.754006799
# 4         FALSE           TRUE    76  0.153796341
# 5          <NA>             NA     1  0.002023636

scran_qc_anno = factor(ifelse(as.logical(pd3$scran_discard), "scran-discard", "scran-None"))
summary(scran_qc_anno)
# scran-discard    scran-None    NA's       
#          4492         44923    5496      
         
ss_qc_anno = factor(ifelse(pd3$local_outliers, "ss-outliers", "ss-None"))
summary(ss_qc_anno)
    # ss-None ss-outliers        NA's 
    #   49259         156        5496 

drop = pd3$local_outliers 
summary(drop)
#    Mode   FALSE    TRUE    NA's 
# logical   49259     156    5496 


pd3 <- pd3|>mutate(scran_qc_anno,ss_qc_anno, drop)
colnames(pd3)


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

as.character(manual_annotations$key <- paste(manual_annotations$spot_name, manual_annotations$sample_id, sep = "_"))


# # Perform similar join operation as in qc_anno_clean to include data from pd
# manual_annotations_clean <- manual_annotations |>
#   group_by(sample_id, spot_name) |>
#   #arrange(desc(file)) |>
#   slice(1) |> ## select most recent annotations if there are more than one for a spot
#   select(sample_id, spot_name, key, ManualAnnotation) |>
#   left_join(pd3 |> 
#               select(sample_id, key = key, in_tissue, scran_low_lib_size_edge, scran_discard)) |>
#   filter(in_tissue) |>
#   as.data.frame()

# Merge manual annotations into pd3
pd3 <- pd3 |> 
  left_join(manual_annotations, by = c("key" = "key"))


#update the 'ManualAnnotation' column in pd3 directly with values from the cleaned manual annotations
pd3 <- pd3 |>
  mutate(ManualAnnotation = coalesce(ManualAnnotation.y, ManualAnnotation.x, "None"))

# Clean up unnecessary columns (e.g., .x, .y) after the join
pd3 <- pd3 |>
  select(-ManualAnnotation.x, -ManualAnnotation.y)

# Ensure NA values where there was no manual annotation
pd3$ManualAnnotation <- ifelse(is.na(pd3$ManualAnnotation), "None", pd3$ManualAnnotation)
unique(pd3$ManualAnnotation)

# Update qc_anno_all to include manual annotations
pd3 <- pd3 %>%
  mutate(qc_anno_all = case_when(
    !is.na(ManualAnnotation) & ManualAnnotation == "Manual Discard" ~ "manual-discard",  # Prioritize manual discard
    is.na(ManualAnnotation) & in_tissue ~ "None",  # Handle NA values for ManualAnnotation, set to "None" if in_tissue is TRUE
    as.logical(local_outliers) ~ "ss-outliers",
    as.logical(scran_low_lib_size_edge) ~ "scran-edge",
    as.logical(scran_discard) ~ "scran-discard",
    as.logical(scran_low_lib_size) ~ "scran-low-lib-size",
    as.logical(scran_low_n_features) ~ "scran-low-n-features",
    as.logical(scran_high_subsets_Mito_percent) ~ "scran-high-mito",
    TRUE ~ "None"  # Label spots with no annotations as "none"
  ))

# Check unique values in qc_anno_all
unique(pd3$qc_anno_all)
# [1] "None"           "scran-discard"  "scran-edge"     "ss-outliers"   
# [5] "manual-discard"



pd3 |> 
    filter(in_tissue) |>
    count(drop) |>
    mutate(percent = 100*n/sum(spe$in_tissue))
#    drop     n    percent
# 1 FALSE 49259 99.6843064
# 2  TRUE   156  0.3156936

#    drop     n      percent
# 1 FALSE 49259 99.682289137
# 2  TRUE   156  0.315687227
# 3    NA     1  0.002023636


pd3|> count(in_tissue, qc_anno_all)
#   in_tissue          qc_anno_all     n
# 1      TRUE                 none 44847
# 2      TRUE           scran-edge   640
# 3      TRUE      scran-high-mito  1106
# 4      TRUE   scran-low-lib-size  1727
# 5      TRUE scran-low-n-features   939
# 6      TRUE          ss-outliers   156


# with the out-of-tissue spots and scran discard
#   in_tissue   qc_anno_all     n
# 1     FALSE          none  5496
# 2      TRUE          none 44848
# 3      TRUE scran-discard  3772
# 4      TRUE    scran-edge   640
# 5      TRUE   ss-outliers   156

###after adding manual annotations####
#   in_tissue    qc_anno_all     n
# 1     FALSE           None  5496
# 2      TRUE           None 44847
# 3      TRUE manual-discard  1723
# 4      TRUE  scran-discard  2505
# 5      TRUE     scran-edge   211
# 6      TRUE    ss-outliers   129

pd3 |> count(in_tissue, ManualAnnotation, scran_qc_anno, ss_qc_anno, drop)
#   in_tissue ManualAnnotation scran_qc_anno  ss_qc_anno  drop     n
# 1     FALSE               NA          <NA>        <NA>    NA  5496
# 2      TRUE   Manual Discard scran-discard     ss-None FALSE  1696
# 3      TRUE   Manual Discard scran-discard ss-outliers  TRUE    27
# 4      TRUE               NA scran-discard     ss-None FALSE  2716
# 5      TRUE               NA scran-discard ss-outliers  TRUE    53
# 6      TRUE               NA    scran-None     ss-None FALSE 44847
# 7      TRUE               NA    scran-None ss-outliers  TRUE    76


spe$local_outliers <- pd3$local_outliers
spe$scran_qc_anno <- pd3$scran_qc_anno
spe$ss_qc_anno <- pd3$ss_qc_anno
spe$qc_anno_all <- pd3$qc_anno_all
spe$ManualAnnotation <- pd3$ManualAnnotation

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
    "scran-edge" = "#1E90FF",
    "scran-discard" = "#32CD32",
    "scran-low-lib-size" = "#FFD700",
    "scran-low-n-features" = "#FF8C00",
    "scran-high-mito" = "#8A2BE2",
    "manual-discard" = "brown",
    "None" = "grey70")

pdf(here(plot_dir, "spe_erc_QC_annotations3.pdf"))
map(sample_order, 
    ~vis_clus(
        spe = spe,
        sampleid = .x,
        point_size = 1.5,
        clustervar = "qc_anno_all",
        colors = short_qc_colors
    ))
dev.off()

median_qc_metrics <- pd3 |> 
    filter(in_tissue) |>
    select(sample_id, sum_umi, sum_gene, expr_chrM_ratio) |>
    pivot_longer(!c(sample_id), names_to = "metric", values_to = "value") |>
    group_by(sample_id, metric) |>
    summarise(median = median(value))

median_qc_metrics$metric <- as.factor(median_qc_metrics$metric)

median_qc_metrics_boxplot <- median_qc_metrics |>
    ggplot(aes(x="", y = median)) +
    geom_boxplot(outlier.shape = NULL) +
    geom_point() +
    facet_wrap(~metric, scales = "free_y")+ 
    theme(axis.text.x = element_blank())+
    labs(x="Metric", y="Median")
    
ggsave(median_qc_metrics_boxplot, filename = here(plot_dir, "median_qc_metrics_boxplot.png"), height = 5)

pd_qc <- pd3 %>%
  filter(in_tissue, ManualAnnotation != "Manual Discard" & !drop)


table(pd_qc$sample_id.x)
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
# 
# # A tibble: 3 × 2
#   metric          `mean(diff)`
#   <chr>                  <dbl>
# 1 expr_chrM_ratio   -0.0000419
# 2 sum_gene           4.41     
# 3 sum_umi           16.7  


median_PostQC_metrics_boxplot <- median_PostQC_metrics |>
    pivot_longer(!c(sample_id, metric), names_to = "QC", values_to = "median", names_prefix = "median_") |>
    mutate(QC = factor(QC, levels = c("preQC", "postQC"))) |>
    ggplot(aes(x = QC, y = median)) +
    geom_boxplot(outlier.shape = NULL) +
    geom_point() +
    geom_line(aes(group = sample_id), color = "skyblue") +
    facet_wrap(~metric, scales = "free_y")

ggsave(median_PostQC_metrics_boxplot, filename = here(plot_dir, "median_PostQC_metrics_boxplot.png"), height = 7, width = 9)

#saveRDS(spe, file = here("processed-data", "02_build_spe", "QC_spe_raw_app1.rds"))

spe <- spe[,pd_qc$key]

message("QCed total spots: ", ncol(spe))

message("QCed spot summary: ")
sample_in_tissue <- table(spe$sample_id[spe$in_tissue])
sort(sample_in_tissue)
in_tissue_spots <- map(unique(spe$sample_id), ~ summary(spe$in_tissue[spe$sample_id == .x] == TRUE))
in_tissue_spots_F <- sum(as.numeric(sapply(in_tissue_spots, "[[", 2)))
in_tissue_spots_T <- sum(as.numeric(sapply(in_tissue_spots, "[[", 3)))

summary(as.integer(sample_in_tissue))


message(Sys.time(), "- Save QCed SPE")
saveRDS(spe, file = here("processed-data", "02_build_spe", "04_QC_spe.rds"))
 
# slurmjobs::job_single('05_QC_spe', create_shell = TRUE, memory = '25G', command = "Rscript 05_QC_spe.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()





