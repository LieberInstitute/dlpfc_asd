## script for making volcano plots neuropil LAM and LSIM


library("spatialLIBD")
library("HDF5Array")
library("scater")
library("tidyr")
library("dplyr")
library("scuttle")
library("edgeR")
library("readxl")
library("ggrepel")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "10_neuropil_analysis", "03_LA_with_covars")
data_dir <- here("processed-data", "10_neuropil_analysis", "06_volcano_plots")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "10_neuropil_analysis", "06_volcano_plots")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
# sce_pb <-readRDS(here("processed-data", "10_neuropil_analysis", "01_pseudobulk_neu_postdrop", "summed_k_neuropil.rds"))
#dim: 18019 128 
LAM_DE_results <- readRDS(here(input_dir, "tt_diagnosis_only.rds"))
#8097  106  when dropping the vas and WM first
# Add regulation column
LAM_DE_results$Regulation <- ifelse(
  LAM_DE_results$logFC > 0 & LAM_DE_results$adj.P.Val<0.05, "Upregulated",
  ifelse(LAM_DE_results$logFC < 0 & LAM_DE_results$adj.P.Val<0.05, "Downregulated", "NS")
)

library("tidyr")
library("EnhancedVolcano")


# Enhanced Volcano Plot Function
create_volcano_plot <- function(de_results, model_name, plot_dir) {
  pdf_file_path <- file.path(plot_dir, paste0("volcano_", model_name, ".pdf"))
  #de_results <- de_results[[domain]]
  de_results <- de_results[!is.na(de_results$adj.P.Val) & !is.na(de_results$logFC), ]
  keyvals <- c(
  Upregulated   = "#B66353",
  Downregulated = "#4F6980",
  NS            = "grey80"
)[de_results$Regulation]
names(keyvals) <- de_results$Regulation
  pdf(file = pdf_file_path, width = 8, height = 8)
  plot(EnhancedVolcano(
      de_results,
    lab = de_results$gene_name,
    x = 'logFC',
    y = 'adj.P.Val',
    pCutoff = 0.05,
      FCcutoff = 0,
      xlim = c(-2, 2),
    ylim = c(0,4),
 colCustom = keyvals,
  xlab = bquote(Log[2]~FC),
  ylab = bquote(-Log[10]~adj.P.value),
  #legendPosition = "right",
    title = "Neuropil LAM volcano plot",
      drawConnectors = TRUE,
      max.overlaps = 20,
      colAlpha = 0.5
  ))
  dev.off()
}

create_volcano_plot(LAM_DE_results, "LAM", plot_dir)
table(
  LAM_DE_results$adj.P.Val < 0.05,
  LAM_DE_results$logFC > 0
)

sum(LAM_DE_results$adj.P.Val < 0.05)

############################
######## LSIM ############
##########################
input_dir <- here("processed-data", "10_neuropil_analysis", "02_voomLmFit")
# sce_pb <-readRDS(here("processed-data", "10_neuropil_analysis", "01_pseudobulk_neu_postdrop", "summed_k_neuropil.rds"))
#dim: 18019 128 
LSIM_DE_results <- readRDS(here(input_dir, "i_voomLmFit_L2.rds"))

# Add regulation column
LSIM_DE_results$Regulation <- ifelse(
  LSIM_DE_results$logFC > 0 & LSIM_DE_results$adj.P.Val<0.05, "Upregulated",
  ifelse(LSIM_DE_results$logFC < 0 & LSIM_DE_results$adj.P.Val<0.05, "Downregulated", "NS")
)

LSIM_DE_results$dLogFC <- (LSIM_DE_results$logFC)/100
create_volcano_plot <- function(de_results, model_name, plot_dir) {
  pdf_file_path <- file.path(plot_dir, paste0("volcano_", model_name, "-v2.pdf"))
  #de_results <- de_results[[domain]]
  de_results <- de_results[!is.na(de_results$adj.P.Val) & !is.na(de_results$logFC), ]
  keyvals <- c(
  Upregulated   = "#B00068", #"#B66353",
  Downregulated = "#B00068",# "#4F6980",
  NS            = "grey80"
)[de_results$Regulation]
names(keyvals) <- de_results$Regulation

  pdf(file = pdf_file_path, width = 8, height = 8)
  plot(EnhancedVolcano(
      de_results,
    lab = de_results$gene_name,
    x = 'dLogFC',
    y = 'adj.P.Val',
    pCutoff = 0.05,
      FCcutoff = 0,
      xlim = c(-2, 2),
    ylim = c(0,2.5),
 colCustom = keyvals,
      # shape = c(19, 6, 2),
      # legendLabels = c("NS", "ASD", "ASD"),
  xlab = expression(Delta~Log[2]~FC~"per 1% increase MitoRatio"),
  ylab = bquote(-Log[10]~adj.P.value),
  #legendPosition = "right",
    title = "Neuropil LSIM L2 volcano plot",
      drawConnectors = TRUE,
      max.overlaps = 25,
      colAlpha = 0.9
  )
)
  dev.off()
}

create_volcano_plot(LSIM_DE_results, "LSIM L2", plot_dir)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()


# create_volcano_plot <- function(de_results, model_name, plot_dir) {
#   pdf_file_path <- file.path(plot_dir, paste0("volcano_", model_name, "-v2.pdf"))
#   #de_results <- de_results[[domain]]
#   de_results <- de_results[!is.na(de_results$adj.P.Val) & !is.na(de_results$logFC), ]
#   de_results$Direction <- ifelse(
#   de_results$adj.P.Val < 0.05 & de_results$logFC > 0, "Up cases",
#   ifelse(de_results$adj.P.Val < 0.05 & de_results$logFC < 0, "Down cases", "NS")
# )
#   de_results$Direction <- factor(
#   de_results$Direction,
#   levels = c("NS", "Up cases", "Down cases")
# )
#  col_custom <- c(
#   "Up cases"   = "#B00068",
#   "Down cases" = "#B00068",
#   "NS"         = "grey80"
# )[de_results$Direction]
#  shape_custom <- c(
#   "Up cases"   = 24,  # triangle up
#   "Down cases" = 25,  # triangle down
#   "NS"         = 19   # circle
# ) 
# print(dim(de_results))
# print(head(de_results$logFC))
# print(range(de_results$dLogFC, na.rm = TRUE))
#   pdf(file = pdf_file_path, width = 8, height = 8)
#   print(EnhancedVolcano(
#       de_results,
#     lab = de_results$gene_name,
#     x = 'dLogFC',
#     y = 'adj.P.Val',
#     pCutoff = 0.05,
#       FCcutoff = 0,
#       xlim = c(-2, 2),
#     ylim = c(0,2.5),
#  colCustom = col_custom,
#       shape = c(19, 24, 24, 19),
#       # shapeCustom = shape_custom,
#       legendLabels = c("NS", "cases", "cases", "NS"),
#   xlab = expression(Delta~Log[2]~FC~"per 1% increase MitoRatio"),
#   ylab = bquote(-Log[10]~adj.P.value),
#   #legendPosition = "right",
#     title = "Neuropil LSIM L2 volcano plot",
#       drawConnectors = TRUE,
#       max.overlaps = 25,
#       colAlpha = 0.9
#   )
# )
#   dev.off()
# }
# 
# create_volcano_plot(LSIM_DE_results, "LSIM L2", plot_dir)
# 
