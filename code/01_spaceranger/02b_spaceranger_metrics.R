library(tidyverse)
library(here)
library(ggrepel)
library(sessioninfo)
library(ggplot2)


### Base code: https://github.com/LieberInstitute/ranger_metrics/tree/master/code/spaceranger

### code adapted from https://github.com/LieberInstitute/Visium_SPG_AD/blob/master/code/03_analysis/02_sample_metrics.R


################################################################################
##                      Explore SpaceRanger outputs 10/16/2024
################################################################################

dlpfc_asd_metrics_path = here("processed-data", "01_spaceranger")


l1 = list.files(here(dlpfc_asd_metrics_path))
l1 = l1[file.exists(here(dlpfc_asd_metrics_path,l1,"outs","metrics_summary.csv"))]
dlpfc_asd_metrics = do.call(rbind, lapply(l1, function(x) read.csv(here("processed-data","01_spaceranger",x,"outs","metrics_summary.csv"))))
dlpfc_asd_metrics


## Load spatialDLPFC data to comapare with probe based Autism data
## Metrics from spatialDLPFC project to compare

spatial_dlpfc_metrics_path = "/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rerun_spaceranger"

l2 = list.files(spatial_dlpfc_metrics_path, "DLPFC_*")
l2 = l2[file.exists(here(spatial_dlpfc_metrics_path, l2, "outs", "metrics_summary.csv"))]
spatial_dlpfc_metrics = do.call(rbind, lapply(l2, function(x) read.csv(here(spatial_dlpfc_metrics_path,x,"outs","metrics_summary.csv")))) 
spatial_dlpfc_metrics


human_pilot_metrics_path = "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/10X/"
l3 = list.files(human_pilot_metrics_path, "15*")
l3 = l3[file.exists(here(human_pilot_metrics_path, l3, "metrics_summary_csv.csv"))]
human_pilot_metrics = do.call(rbind, lapply(l3, function(x) read.csv(here(human_pilot_metrics_path,x,"metrics_summary_csv.csv")))) 
human_pilot_metrics


# Custom function to handle percentage strings and numeric columns
convert_to_numeric <- function(col) {
  if (is.character(col)) {
    # Remove commas
    col <- gsub(",", "", col)
    
    # Check for percentage strings
    if (all(grepl("%$", col, perl = TRUE))) {
      # Remove % symbol, convert to numeric, and divide by 100
      return(as.numeric(sub("%", "", col)) / 100)
    } else {
      # Convert to numeric if it's not a percentage
      return(as.numeric(col))
    }
  } else if (is.numeric(col)) {
    # Convert numeric columns to double
    return(as.double(col))
  } else {
    # Leave other columns (like character names) as they are
    return(col)
  }
}

# Sample dataframes with commas and percentages
df3 <- data.frame(human_pilot_metrics)
df2 <- data.frame(spatial_dlpfc_metrics)
df1 <- data.frame(dlpfc_asd_metrics)


df3 <- lapply(df3, convert_to_numeric)
df3<-as.data.frame(df3)


# Subset columns to those shared among all three dataframes
common_columns <- intersect(intersect(colnames(df1), colnames(df2)), colnames(df3))
common_columns
# [1] "Number.of.Reads"            "Mean.Reads.per.Spot"       
# [3] "Valid.Barcodes"             "Sequencing.Saturation"     
# [5] "Q30.Bases.in.Barcode"       "Q30.Bases.in.UMI"          
# [7] "Median.Genes.per.Spot"      "Median.UMI.Counts.per.Spot"

dlpfc_asd_metrics_merged <- dlpfc_asd_metrics[, common_columns]
spatial_dlpfc_metrics_merged <- spatial_dlpfc_metrics[, common_columns]
human_pilot_metrics_merged <- df3[, common_columns]

metrics <- rbind(
  dlpfc_asd_metrics_merged |> mutate(data_source = "DLPFC_ASD"),
  spatial_dlpfc_metrics_merged |> mutate(data_source = "spatialDLPFC"),
  human_pilot_metrics_merged |> mutate(data_source = "Human_pilot")
)





pdf(
    here("plots","01_spaceranger","spaceranger_metrics_plots-MB", "metrics_by_sequencing_saturation.pdf"),
    useDingbats = FALSE,
    width = 10
)
ggplot(
    metrics,
    aes(x = Median.Genes.per.Spot, y = Sequencing.Saturation)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20) +
    facet_grid(~
        data_source)

ggplot(
    metrics,
    aes(x = Mean.Reads.per.Spot/1e03, y = Sequencing.Saturation, color = data_source)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20)
ggplot(
    metrics,
    aes(x = Number.of.Reads/1e06, y = Sequencing.Saturation, color = data_source)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20)
ggplot(
    metrics,
    aes(x = Mean.Reads.per.Spot/1e03, y = Median.Genes.per.Spot, color = data_source)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20)

dev.off()


###========================================================================###
###     below code only for 2 studies- DLPFC_ASD and spatialDLPFC

## Explore how metrics overlap
message("Colnames only in spatialDLPFC:")
message(
    paste(
        setdiff(colnames(spatial_dlpfc_metrics), colnames(dlpfc_asd_metrics)),
        sep = "\n"
    )
)

# Q30.Bases.in.RNA.ReadReads.Mapped.to.GenomeReads.Mapped.Confidently.to.GenomeReads.Mapped.Confidently.to.Intergenic.RegionsReads.Mapped.Confidently.to.Intronic.RegionsReads.Mapped.Confidently.to.Exonic.RegionsReads.Mapped.Confidently.to.TranscriptomeReads.Mapped.Antisense.to.GeneTotal.Genes.Detected

message("Colnames only in this dlpfc_asd data:")
message(
    paste(
        setdiff(colnames(dlpfc_asd_metrics), colnames(spatial_dlpfc_metrics)),
        sep = "\n"
    )
)

# Q30.Bases.in.Probe.ReadReads.Mapped.to.Probe.SetReads.Mapped.Confidently.to.Probe.SetGenes.DetectedReads.Mapped.Confidently.to.the.Filtered.Probe.SetNumber.of.GenesNumber.of.Genes....10.UMIsReads.Half.Mapped.to.Probe.SetReads.Split.Mapped.to.Probe.SetEstimated.UMIs.from.Genomic.DNAEstimated.UMIs.from.Genomic.DNA.per.Unspliced.Probe

message("Shared colnames:")
message(
    paste(
        intersect(colnames(dlpfc_asd_metrics), colnames(spatial_dlpfc_metrics)),
        sep = "\n"
    )
)
# Sample.IDNumber.of.Spots.Under.TissueNumber.of.ReadsMean.Reads.per.SpotMean.Reads.Under.Tissue.per.SpotFraction.of.Spots.Under.TissueValid.BarcodesValid.UMIsSequencing.SaturationQ30.Bases.in.BarcodeQ30.Bases.in.UMIFraction.Reads.in.Spots.Under.TissueMedian.Genes.per.SpotMedian.UMI.Counts.per.Spot


## Subset to columns that are shared
dlpfc_asd_metrics_merged = dlpfc_asd_metrics[
    , colnames(dlpfc_asd_metrics)[colnames(dlpfc_asd_metrics) %in% colnames(spatial_dlpfc_metrics)]
]
spatial_dlpfc_metrics_merged = spatial_dlpfc_metrics[
    , colnames(dlpfc_asd_metrics)[colnames(dlpfc_asd_metrics) %in% colnames(spatial_dlpfc_metrics)]
]

## Merge into a single tibble and add a dataset data_source
metrics = rbind(
    dlpfc_asd_metrics_merged |> mutate(data_source = "DLPFC_ASD"),
    spatial_dlpfc_metrics_merged |> mutate(data_source = "spatialDLPFC")
)

colnames(metrics)
#  [1] "Sample.ID"                           
#  [2] "Number.of.Spots.Under.Tissue"        
#  [3] "Number.of.Reads"                     
#  [4] "Mean.Reads.per.Spot"                 
#  [5] "Mean.Reads.Under.Tissue.per.Spot"    
#  [6] "Fraction.of.Spots.Under.Tissue"      
#  [7] "Valid.Barcodes"                      
#  [8] "Valid.UMIs"                          
#  [9] "Sequencing.Saturation"               
# [10] "Q30.Bases.in.Barcode"                
# [11] "Q30.Bases.in.UMI"                    
# [12] "Fraction.Reads.in.Spots.Under.Tissue"
# [13] "Median.Genes.per.Spot"               
# [14] "Median.UMI.Counts.per.Spot"          
# [15] "data_source"                       


# metrics$data_source
# metrics$Sample.ID

pdf(
    here("plots","01_spaceranger","spaceranger_metrics_plots-MB", "spaceranger_metrics_by_number_of_reads.pdf"),
    useDingbats = FALSE,
    width = 10
)
ggplot(
    metrics,
    aes(x = Mean.Reads.per.Spot, y = Number.of.Reads / 1e6)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20) +
    facet_grid(~
        data_source)

ggplot(
    metrics,
    aes(x = Median.Genes.per.Spot, y = Number.of.Reads / 1e6, color = data_source)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20)
ggplot(
    metrics,
    aes(x = Mean.Reads.Under.Tissue.per.Spot, y = Number.of.Reads / 1e6, color = data_source)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20)
ggplot(
    metrics,
    aes(x = Median.UMI.Counts.per.Spot, y = Number.of.Reads / 1e6, color = data_source)
) +
    geom_point() +
    geom_smooth(method = "lm") +
    theme_bw(base_size = 20)

dev.off()



################################################################################
##              Compare probe based vs 3' Visium SpaceRanger outputs
################################################################################



## Label our samples
metrics$label <- apply(metrics, 1, function(x){if(x['data_source'] == "Probe-based"){x['Sample.ID']} else{NA}})

metrics$data_source
metrics$Sample.ID
## Check all metrics in common

metrics_to_check = colnames(metrics)[-c(1,15,16)]
#metrics_to_check

## Plots

plot_dir = here("plots","01_spaceranger","spaceranger_metrics_plots-MB")


for (i in 1:length(metrics_to_check)) {
    pos <- position_jitter(width = 0.2, seed = 2)
    ggplot(metrics, mapping = aes(x = data_source, y = get(metrics_to_check[i]),
                                        color=data_source, data_source=data_source)) +
                    geom_boxplot(size = 0.2, outlier.shape = NA, color='black') +
                    geom_jitter(size = 1.5, position = pos) +
                    scale_color_manual(values = c("Probe-based"="mediumorchid1", "spatialDLPFC 3'"="lightsteelblue3")) +
                    geom_text_repel(size=1, color='black',
                               max.overlaps = Inf,
                               min.segment.length = 0,
                               box.padding = unit(0.55, "lines"),
                               position = pos,
                               point.padding = unit(0.0, "lines"),
                               force_pull = 1,
                               show.legend=FALSE) +
                    theme_bw() +
                    guides(color='none') +
                    labs(y = metrics_to_check[i])
    ggsave(file.path(plot_dir, paste0(gsub(' ', '_', metrics_to_check[i]), '_3_vs_Probe_metrics.pdf')),
           height = 4, width = 4)
}




print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
