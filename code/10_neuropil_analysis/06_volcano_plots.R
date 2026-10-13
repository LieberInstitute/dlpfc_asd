## script for making volcano plots neuropil LAM and LSIM


library("spatialLIBD")
library("HDF5Array")
library("scater")
library("tidyr")
library("dplyr")
library("scuttle")
library("edgeR")
library("tidyr")
library("EnhancedVolcano")
library("readxl")
library("ggrepel")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "10_neuropil_analysis", "03_LA_with_covars")
data_dir <- here("processed-data", "10_neuropil_analysis", "06_volcano_plots", "offset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "10_neuropil_analysis", "06_volcano_plots", "offset")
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

# read overlapping genes with whole LAM model and neuropil LAM
overlapping_genes <- read.csv(here(input_dir, "overlap_neuropil_LAM.csv"))

# csv has a column called gene_name
label_genes <- overlapping_genes$gene_name

# Enhanced Volcano Plot Function
create_volcano_plot <- function(de_results, model_name, plot_dir) {
    pdf_file_path <- file.path(plot_dir, paste0("volcano_", model_name, "_overlap.pdf"))
    #de_results <- de_results[[domain]]
    de_results <- de_results[!is.na(de_results$adj.P.Val) &
            !is.na(de_results$logFC), ]

    # only label overlapping genes
    de_results$label <- ifelse(
        de_results$gene_name %in% label_genes,
        de_results$gene_name,
        ""
    )
    
    keyvals <- c(
        Upregulated   = "#B66353",
        Downregulated = "#4F6980",
        NS            = "grey60"
    )[de_results$Regulation]
    names(keyvals) <- de_results$Regulation
    pdf(file = pdf_file_path,
        width = 12,
        height = 10)
    plot(
        EnhancedVolcano(
            de_results,
            lab = de_results$label,  #only overlap genes labeled
            x = 'logFC',
            y = 'adj.P.Val',
            pCutoff = 0.05,
            FCcutoff = 0,
            xlim = c(-1.6, 1.1),
            ylim = c(0, 3.4),
            colCustom = keyvals,
            xlab = bquote(log[2] ~FC),
            ylab = bquote(-log[10] ~ (FDR)),
            drawConnectors = TRUE,
            arrowheads = FALSE, ## FALSE for no arrows
            colConnectors = 'black',
            #typeConnectors = 'closed', ## comment for default
            widthConnectors = 0.75, ## comment for default
            max.overlaps = Inf,
            colAlpha = 0.9,
            cutoffLineType = "blank",
            border = "full",
            #borderWidth = 5,
            pointSize = 4,
            labSize = 9 #default 5
        ) +
    geom_vline(
        xintercept = 0,
        linetype = "dashed",
        linewidth = 0.5,
        colour = "black"
    ) + theme_bw() + theme(
         panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
    ),
    axis.text.x = element_text(size = 35, color = "black"),
    axis.text.y = element_text(size = 35, color = "black"),
    axis.title.x = element_text(size = 40),
    axis.title.y = element_text(size = 40)
)
    )
    dev.off()
}

create_volcano_plot(LAM_DE_results, "LAM", plot_dir)
table(
  LAM_DE_results$adj.P.Val < 0.05,
  LAM_DE_results$logFC > 0
)
  #       FALSE TRUE
  # FALSE  4412 4250
  # TRUE    119   18
sum(LAM_DE_results$adj.P.Val < 0.05) #137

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
# create_volcano_plot <- function(de_results, model_name, plot_dir) {
#     pdf_file_path <- file.path(plot_dir, paste0("volcano_", model_name, ".pdf"))
#     de_results <- de_results[!is.na(de_results$adj.P.Val) &
#             !is.na(de_results$logFC), ]
#     
#     keyvals.shape <- ifelse(
#         de_results$dLogFC > 0 & de_results$adj.P.Val < 0.05,
#         24,
#         ifelse(de_results$dLogFC < 0 & de_results$adj.P.Val < 0.05, 25, 19)
#     )
#     
#     names(keyvals.shape)[keyvals.shape == 24] <- "ASD_up"
#     names(keyvals.shape)[keyvals.shape == 25] <- "ASD_down"
#     names(keyvals.shape)[keyvals.shape == 19] <- "NS"
#     
#     keyvals.colour <- ifelse(
#         de_results$Regulation %in% c("Upregulated", "Downregulated"),
#         "grey20",
#         "grey80"
#     )
#     
#     names(keyvals.colour)[keyvals.colour == "grey20"] <- "L2_neuropil"
#     names(keyvals.colour)[keyvals.colour == "grey80"]  <- "NS"
#     print(table(keyvals.shape))
#     print(table(keyvals.shape, de_results$dLogFC > 0))
#     
#     pdf(file = pdf_file_path,
#         width = 8,
#         height = 8)
#     print(
#         EnhancedVolcano(
#             de_results,
#             lab = de_results$gene_name,
#             x = 'dLogFC',
#             y = 'adj.P.Val',
#             pCutoff = 0.05,
#             FCcutoff = 0,
#             xlim = c(-2, 2),
#             ylim = c(0, 2.5),
#             colCustom = keyvals.colour,
#             shapeCustom = keyvals.shape,
#             xlab = expression(Delta ~ Log[2] ~ FC ~ "per 1% increase MitoRatio"),
#             ylab = bquote(-Log[10] ~ adj.P.value),
#             title = "Neuropil LSIM L2 volcano plot",
#             drawConnectors = TRUE,
#             max.overlaps = 30,
#             colAlpha = 0.9
#         )
#     )
#     dev.off()
# }
create_volcano_plot <- function(de_results, model_name, plot_dir) {
    
    pdf_file_path <- file.path(
        plot_dir,
        paste0("volcano_", model_name, ".pdf")
    )
    
    de_results <- de_results[
        !is.na(de_results$adj.P.Val) &
        !is.na(de_results$dLogFC),
    ]
    
    keyvals.colour <- ifelse(
        de_results$Regulation %in% c("Upregulated", "Downregulated"),
        "grey20",
        "grey80"
    )
    
    names(keyvals.colour)[keyvals.colour == "grey20"] <- "L2_neuropil"
    names(keyvals.colour)[keyvals.colour == "grey80"] <- "NS"
    
    y_max <- max(-log10(de_results$adj.P.Val), na.rm = TRUE)
    
    pdf(file = pdf_file_path, width = 8, height = 8)
    
    print(
        EnhancedVolcano(
            de_results,
            lab = de_results$gene_name,
            x = "dLogFC",
            y = "adj.P.Val",
            pCutoff = 0.05,
            FCcutoff = 0,
            colCustom = keyvals.colour,
            xlab = expression(Delta ~ Log[2] ~ FC ~ "per 1% increase MitoRatio"),
            ylab = bquote(-Log[10] ~ adj.P.value),
            title = model_name,
            ylim = c(0, ceiling(y_max) + 0.5),
            drawConnectors = TRUE,
            max.overlaps = 10,
            colAlpha = 0.9,
            arrowheads = FALSE
        )
    )
    
    dev.off()
}
create_volcano_plot(LSIM_DE_results, "LSIM_L2-2", plot_dir)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()


