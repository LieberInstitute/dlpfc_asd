# Load necessary libraries
suppressPackageStartupMessages({
	library(dplyr)
	library(ggplot2)
	library(here)
  library(sessioninfo)
})


## Read demographics file
demo_info <- read.csv(file.path(here::here("raw-data", "sample_info", "demo-info.csv")), header = TRUE, stringsAsFactors = FALSE)
demo_info <- subset(demo_info, select = c("BrNum", "Dx", "Ancestry", "Sex", "Age", "PMI", "MoD"))
demo_info <- data.frame(demo_info) 
demo_info <- demo_info[order(demo_info$BrNum), ]


## Define some info for the samples
load(here::here("code", "99_REDCap", "REDCap_AUT.rda"))

sample_info <- data.frame(slide = as.factor(REDCap_AUT$slide))
sample_info$array <- as.factor(REDCap_AUT$array)

## Combine sample and demo info
sample_info$brain_id <- gsub("Br", "", as.factor(demo_info$BrNum))
sample_info$diagnosis <- as.factor(demo_info$Dx)
sample_info$race <- as.factor(demo_info$Ancestry)
sample_info$sex <- as.factor(demo_info$Sex)
sample_info$age <- as.factor(demo_info$Age)
sample_info$pmi <- as.factor(demo_info$PMI)
sample_info$mod <- as.factor(demo_info$MoD)

sample_info$sample_id <- paste(sample_info$slide, sample_info$array, sample_info$brain_id, sep = "_")

sample_info$brain_id
#  "1204" "2239" "2371" "2701" "2708" "5311" "5558" "5572" "5586" "6197" "6279" "8007" "8218" "8469" "8545" "8580"

a <- c("V43T01-088_D1_2239", "V43T01-075_A1_2371", "V43T01-088_A1_2701", "V43T01-075_D1_5311", "V44M27-336_A1_5558", "V43T01-059_D1_5572", "V44A03-395_D1_5586", "V44A03-395_A1_6197", "V43T01-063_D1_8218", "V44M27-336_D1_8545", "V43T01-063_A1_8580") 

subset_sample_info <- subset(sample_info, sample_id %in% a)

subset_sample_info$sample_id. # 11 samples as of 10/16/2024
  
subset_sample_info$sample_path <- file.path(here::here("processed-data", "01_spaceranger"), subset_sample_info$sample_id, "outs")

mdata = do.call(rbind, lapply(subset_sample_info$sample_id, function(x) read.csv(here("processed-data","01_spaceranger",x,"outs","metrics_summary.csv"))))
#mdata <- sr
mdata$slide <- subset_sample_info$slide
mdata$array <- subset_sample_info$array
mdata$diagnosis <- subset_sample_info$diagnosis
mdata$brain <- subset_sample_info$brain

mdata

# Adapted from https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/2f39ccd6b138bb1d14d05acba07e49a52be91315/code/02_build_spe/02_plot_spaceranger.r

error.list = c(min(mdata$Valid.Barcodes)<.8, #changed from .9
	min(mdata$Sequencing.Saturation)<.4,
	min(mdata$Reads.Mapped.Confidently.to.Probe.Set)<.6, #changed from .8
	max(mdata$Median.UMI.Counts.per.Spot)>16000) #changed from 5k

names(error.list) =c(paste("Min. value of Valid.Barcodes is",round(min(mdata$Valid.Barcodes),2),"-- change lower y limit"),
	paste("Min. value of Sequencing.Saturation is",round(min(mdata$Sequencing.Saturation),2),"-- change lower y limit"),
	paste("Min. value of Reads.Mapped.Confidently.to.Probe.Set is",round(min(mdata$Reads.Mapped.Confidently.to.Probe.Set),2),"-- change lower y limit"),
	paste("Max. value of Median.UMI.Counts.per.Spot is",round(max(mdata$Median.UMI.Counts.per.Spot),2),"-- change upper y limit"))

check.limits = sum(error.list)

if(sum(error.list)>0) {
	for(i in seq_along(error.list)) {
		if(isTRUE(error.list[[i]])) {
			warning(names(error.list)[i])}
	}
	stop("One or more variable requires adjusting y limits.")
}

p1 <- ggplot(mdata, aes(x=slide, y=Number.of.Reads))+
	geom_boxplot()+
	geom_text(aes(color=diagnosis, label=brain))+#default scale = ok
	labs(title="Number.of.Reads")+
	theme_bw()+theme(axis.text.x=element_text(angle=90, hjust=1))
p2 <- ggplot(mdata, aes(x=slide, y=Valid.Barcodes))+
	geom_boxplot()+
	geom_text(aes(color=diagnosis, label=brain))+ylim(.85,1)+
	labs(title="Valid.Barcodes")+
	theme_bw()+theme(axis.text.x=element_text(angle=90, hjust=1))
p3 <- ggplot(mdata, aes(x=slide, y=Sequencing.Saturation))+
	geom_boxplot()+
	geom_text(aes(color=diagnosis, label=brain))+ylim(.3,1)+
	labs(title="Sequencing.Saturation")+
	theme_bw()+theme(axis.text.x=element_text(angle=90, hjust=1))
p4 <- ggplot(mdata, aes(x=slide, y=Reads.Mapped.Confidently.to.Probe.Set))+
	geom_boxplot()+
	geom_text(aes(color=diagnosis, label=brain))+ylim(.6,1)+
	labs(title="Reads.Mapped.Confidently.to.Probe.Set")+
	theme_bw()+theme(axis.text.x=element_text(angle=90, hjust=1))
p5 <- ggplot(mdata, aes(x=slide, y=Median.UMI.Counts.per.Spot))+
	geom_boxplot()+
	geom_text(aes(color=diagnosis, label=brain))+ylim(0,16000)+
	labs(title="Median.UMI.Counts.per.Spot")+
	theme_bw()+theme(axis.text.x=element_text(angle=90, hjust=1))
pdf(here("plots","01_spaceranger","spaceranger_metrics_plots-MB","spaceranger_overview.pdf"), #height=12, width=12)
	height=10, width=30)
	#gridExtra::grid.arrange(p1, p2, p3, p4, p5, ncol=2)
	p1
	p2
	p3
	p4
	p5
dev.off()

session_info()

# ─ Session info ────────────────────────────────────────────────────────────────────────────────────────
#  setting  value
#  version  R version 4.4.0 Patched (2024-05-22 r86590)
#  os       Rocky Linux 9.4 (Blue Onyx)
#  system   x86_64, linux-gnu
#  ui       X11
#  language (EN)
#  collate  en_US.UTF-8
#  ctype    en_US.UTF-8
#  tz       US/Eastern
#  date     2024-10-16
#  pandoc   3.1.13 @ /jhpce/shared/community/core/conda_R/4.4/bin/pandoc
# 
# ─ Packages ────────────────────────────────────────────────────────────────────────────────────────────
#  package     * version date (UTC) lib source
#  brio          1.1.5   2024-04-24 [2] CRAN (R 4.4.0)
#  cachem        1.1.0   2024-05-16 [2] CRAN (R 4.4.0)
#  cli           3.6.3   2024-06-21 [2] CRAN (R 4.4.0)
#  colorout    * 1.3-1   2024-09-23 [1] Github (jalvesaq/colorout@910592d)
#  colorspace    2.1-1   2024-07-26 [2] CRAN (R 4.4.0)
#  devtools    * 2.4.5   2022-10-11 [2] CRAN (R 4.4.0)
#  digest        0.6.36  2024-06-23 [2] CRAN (R 4.4.0)
#  dplyr       * 1.1.4   2023-11-17 [2] CRAN (R 4.4.0)
#  ellipsis      0.3.2   2021-04-29 [2] CRAN (R 4.4.0)
#  fansi         1.0.6   2023-12-08 [2] CRAN (R 4.4.0)
#  farver        2.1.2   2024-05-13 [2] CRAN (R 4.4.0)
#  fastmap       1.2.0   2024-05-15 [2] CRAN (R 4.4.0)
#  fs            1.6.4   2024-04-25 [2] CRAN (R 4.4.0)
#  generics      0.1.3   2022-07-05 [2] CRAN (R 4.4.0)
#  ggplot2     * 3.5.1   2024-04-23 [2] CRAN (R 4.4.0)
#  glue          1.7.0   2024-01-09 [2] CRAN (R 4.4.0)
#  gtable        0.3.5   2024-04-22 [2] CRAN (R 4.4.0)
#  here        * 1.0.1   2020-12-13 [2] CRAN (R 4.4.0)
#  htmltools     0.5.8.1 2024-04-04 [2] CRAN (R 4.4.0)
#  htmlwidgets   1.6.4   2023-12-06 [2] CRAN (R 4.4.0)
#  httpuv        1.6.15  2024-03-26 [2] CRAN (R 4.4.0)
#  labeling      0.4.3   2023-08-29 [2] CRAN (R 4.4.0)
#  later         1.3.2   2023-12-06 [2] CRAN (R 4.4.0)
#  lifecycle     1.0.4   2023-11-07 [2] CRAN (R 4.4.0)
#  magrittr      2.0.3   2022-03-30 [2] CRAN (R 4.4.0)
#  memoise       2.0.1   2021-11-26 [2] CRAN (R 4.4.0)
#  mime          0.12    2021-09-28 [2] CRAN (R 4.4.0)
#  miniUI        0.1.1.1 2018-05-18 [2] CRAN (R 4.4.0)
#  munsell       0.5.1   2024-04-01 [2] CRAN (R 4.4.0)
#  pillar        1.9.0   2023-03-22 [2] CRAN (R 4.4.0)
#  pkgbuild      1.4.4   2024-03-17 [2] CRAN (R 4.4.0)
#  pkgconfig     2.0.3   2019-09-22 [2] CRAN (R 4.4.0)
#  pkgload       1.4.0   2024-06-28 [2] CRAN (R 4.4.0)
#  profvis       0.3.8   2023-05-02 [2] CRAN (R 4.4.0)
#  promises      1.3.0   2024-04-05 [2] CRAN (R 4.4.0)
#  purrr         1.0.2   2023-08-10 [2] CRAN (R 4.4.0)
#  R6            2.5.1   2021-08-19 [2] CRAN (R 4.4.0)
#  Rcpp          1.0.13  2024-07-17 [2] CRAN (R 4.4.0)
#  remotes       2.5.0   2024-03-17 [2] CRAN (R 4.4.0)
#  rlang         1.1.4   2024-06-04 [2] CRAN (R 4.4.0)
#  rprojroot     2.0.4   2023-11-05 [2] CRAN (R 4.4.0)
#  scales        1.3.0   2023-11-28 [2] CRAN (R 4.4.0)
#  sessioninfo * 1.2.2   2021-12-06 [2] CRAN (R 4.4.0)
#  shiny         1.9.1   2024-08-01 [2] CRAN (R 4.4.0)
#  stringi       1.8.4   2024-05-06 [2] CRAN (R 4.4.0)
#  stringr       1.5.1   2023-11-14 [2] CRAN (R 4.4.0)
#  testthat    * 3.2.1.1 2024-04-14 [2] CRAN (R 4.4.0)
#  tibble        3.2.1   2023-03-20 [2] CRAN (R 4.4.0)
#  tidyselect    1.2.1   2024-03-11 [2] CRAN (R 4.4.0)
#  urlchecker    1.0.1   2021-11-30 [2] CRAN (R 4.4.0)
#  usethis     * 3.0.0   2024-07-29 [2] CRAN (R 4.4.0)
#  utf8          1.2.4   2023-10-22 [2] CRAN (R 4.4.0)
#  vctrs         0.6.5   2023-12-01 [2] CRAN (R 4.4.0)
#  withr         3.0.1   2024-07-31 [2] CRAN (R 4.4.0)
#  xtable        1.8-4   2019-04-21 [2] CRAN (R 4.4.0)
# 
#  [1] /users/mbarse/R/4.4
#  [2] /jhpce/shared/community/core/conda_R/4.4/R/lib64/R/site-library
#  [3] /jhpce/shared/community/core/conda_R/4.4/R/lib64/R/library
# 
# ───────────────────────────────────────────────────────────────────────────────────────────────────────
