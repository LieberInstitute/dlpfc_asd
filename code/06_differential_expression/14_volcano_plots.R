## March 2026, Manisha Barse
## script for making volcano plots for LA model with global DEGs and
# DEGs from the interaction model per layer using voomLmFit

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

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset")
data_dir_LA <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "offset")
plot_dir <- here("plots", "06_differential_expression", "14_volcano_plots", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

LA_model<- readRDS(here(data_dir_LA, "tt_diagnosis_only.rds"))

## LA DEGs has gene names
deg_model_LA <- read.csv(file = here(data_dir_LA,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)
LA_DEGs <- deg_model_LA$gene_name
SFARI_gene <- c("GSTM1", "PRODH", "ELOVL2", "BBOX1", "PLA2G5","GPAM", "CHST7", "PIPOX", "SLC13A5", "SLC7A10", "INHBB", "EDNRB", "PAQR8", "HYDIN", "HNRNPK","ZNF559") ## these are custom heatmap degs, not all are SFARI

#SFARI_gene <- c("HYDIN", "GSTM1",  "HNRNPK", "PRODH", "ELOVL2", "ZNF559", "SDC2")
#, "SDC2", "GPC6", ### these are present in SFARI
volcano_df <- LA_model |>
    mutate(
        neg_log10_p = -log10(adj.P.Val),
        marker_type = case_when(
            gene_name %in% LA_DEGs & logFC > 0 ~ "Upregulated",
            gene_name %in% LA_DEGs & logFC < 0 ~ "Downregulated",
            TRUE ~ "Other"
        )
    )

label_df <- volcano_df |>
    filter(gene_name %in% SFARI_gene) |>
    mutate(
        label_side = if_else(logFC < 0, "left", "right") #add label sides
    )


p <- ggplot(volcano_df, aes(x = logFC, y = neg_log10_p)) +

    # Background genes first
    geom_point(
        data = subset(volcano_df, marker_type == "Other"),
        color = "grey60",
        alpha = 0.5
    ) +

    # DEGs
    geom_point(
        data = subset(volcano_df, marker_type != "Other"),
        aes(color = marker_type)
    ) +

    scale_color_manual(
        values = c(
            "Upregulated" = "#B66353",
            "Downregulated" = "#B66353"
        )
    ) +

    # SFARI labels on the LEFT
    geom_text_repel(
        data = subset(label_df, label_side == "left"),
        aes(label = gene_name),
        color = "black",
        size = 6,
        max.overlaps = Inf,
        box.padding = 1.1,
        point.padding = 0.5,
        force = 3,
        force_pull = 0.5,
        nudge_x = -0.5,
        direction = "y",
        hjust = 1,
        min.segment.length = 0,
        segment.color = "grey40",
        segment.size = 0.4,
        seed = 123
    ) +

    # SFARI labels on the RIGHT
    geom_text_repel(
        data = subset(label_df, label_side == "right"),
        aes(label = gene_name),
        color = "black",
        size = 6,
        max.overlaps = Inf,
        box.padding = 0.5,
        point.padding = 0.3,
        force = 1.5,
        force_pull = 1,
        nudge_x = 0.3,
        direction = "y",
        hjust = 0,
        min.segment.length = 0,
        segment.color = "grey40",
        segment.size = 0.4,
        seed = 123
    ) +

    # Zero line
    geom_vline(
        xintercept = 0,
        linetype = "dashed"
    ) +

    theme_bw() +

    xlab("logFC") +
    ylab(expression(-log[10](FDR))) +

    coord_cartesian(
        xlim = c(
            min(volcano_df$logFC),
            max(volcano_df$logFC) + 0.7
        )
    ) +

    theme(
        axis.text.x = element_text(
            size = 25,
            color = "black"
        ),
        axis.text.y = element_text(
            size = 25,
            color = "black"
        ),
        axis.title.x = element_text(
            size = 25
        ),
        axis.title.y = element_text(
            size = 25
        ),
        legend.position = "none",
        panel.border = element_rect(
            color = "black",
            fill = NA,
            linewidth = 1.3
        )
    )

plot_file <- file.path(plot_dir, "LA_volcano_GO_heatmap.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)


#############
# layer 5
#############
deg_model_vmf_5 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L5.rds"))
DEGs_vmf_5 <- read.csv(file = here(data_dir_vmf,"DEG_L5_FDR0.05.csv"), stringsAsFactors = FALSE)

#SFARI_gene <- c("SHANK1", "SHANK3", "CNOT3", "PTEN", "FOXG1")
SFARI_gene <- c("CASP1", "CHPT1", "SBDS") # derived from CUX1
volcano_df <- deg_model_vmf_5 |>
    mutate(
        neg_log10_p = -log10(adj.P.Val),
        marker_type = case_when(gene_name %in% DEGs_vmf_5$gene_name ~ "L5 DEGs",
            TRUE ~ "Other"),
        logFC_plot = logFC * 0.01
    )

label_df <- volcano_df |> filter(gene_name %in% SFARI_gene)

p <- ggplot(volcano_df, aes(x = logFC_plot, y = neg_log10_p)) +

    # Plot background genes first
    geom_point(
        data = subset(volcano_df, marker_type == "Other"),
        color = "grey60",
        alpha = 0.5
    )+

    # Plot marker genes on top
    geom_point(
        data = subset(volcano_df, marker_type != "Other"),
        color = "#FEAF16",
        size = 1
    ) +

    geom_text_repel(data = label_df, #subset(volcano_df, marker_type != "Other"),
        aes(x = logFC_plot, # x coordinate of the point
            y = neg_log10_p, # y coordinate of the point
            label = gene_name),
        color = "black",
        #family= "sans", #fontface="bold",
        size = 8, max.overlaps = Inf, # allow all labels
        box.padding = 1.2,
        force = 6,
        force_pull = 0.1,
        nudge_y = 0.2,
        nudge_x = 0.2,
        point.padding = 0.3,
        direction = "both"
  ) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    theme_bw()+
    xlab(expression(Delta ~ log[2] * FC ~ "per 1% increase in Mito Ratio")) +
    ylab(expression(-log[10](FDR)))

p <-p+ coord_cartesian(
    xlim = c(min(volcano_df$logFC_plot), max(volcano_df$logFC_plot) + 0.5)
) + theme(
    axis.text.x = element_text(size = 25, color = "black"),     # tick labels
    axis.text.y = element_text(size = 25, color = "black"),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.3)
)

p <- p +
    annotate("segment",
           x = -1.8, xend = -1.8, y = 0.25, yend = 0.1,
           color = "#B66353", linewidth = 1.1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed")) +
    annotate("segment",
           x = 0.55, xend = 0.55, y = 0.1, yend = 0.25,
           color = "#B66353", linewidth = 1.1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"))+

    annotate("text", x = -1.24, y = 0.1, label = "ASD", vjust = 0,
        color="#B66353", size=12) +

    annotate("text", x = 1, y = 0.1, label = "ASD", vjust = 0,
        color="#B66353", size=12)

plot_file <- file.path(plot_dir, "L5_volcano1.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)


#############
##layer 4
#############
deg_model_vmf_4 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L4.rds"))
DEGs_vmf_4 <- read.csv(file = here(data_dir_vmf,"DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
deg_model_vmf_4 |>
  filter(-log10(adj.P.Val) > 1.8) |>
  select(gene_name)
SFARI_gene <- c("SHANK1", "SHANK3", "CNTNAP2", "KCNB1", "CUX1", "CUX2", "HNRNPK", "CAMK2A",  "SIN3A", "CNOT3", "PTEN") #"FOXG1",  
volcano_df <- deg_model_vmf_4 |>
    mutate(
        neg_log10_p = -log10(adj.P.Val),
        marker_type = case_when(gene_name %in% DEGs_vmf_4$gene_name ~ "L4 DEGs",
            TRUE ~ "Other")
    )
label_df <- volcano_df |>
    filter(gene_name %in% SFARI_gene, gene_name %in% DEGs_vmf_4$gene_name)
p <- ggplot(volcano_df, aes(x = logFC*0.01, y = neg_log10_p)) +

    # Plot background genes first
    geom_point(
        data = subset(volcano_df, marker_type == "Other"),
        color = "grey60",
        alpha = 0.5
    ) +

    # Plot marker genes on top
    geom_point(
        data = subset(volcano_df, marker_type != "Other"),
        col = "#FE00FA",
        size = 1
    ) +

    geom_text_repel(
        data = label_df, #subset(volcano_df, marker_type != "Other"),
        aes(x = logFC * 0.01, # x coordinate of the point
            y = neg_log10_p, # y coordinate of the point
            label = gene_name),
        color = "black",
        #family= "sans", #fontface="bold",
        size = 8,
        max.overlaps = Inf, # allow all labels
        box.padding = 0.5,
        force = 6,
        force_pull=0.2,
        nudge_y = 0.4,
        nudge_x = 0.5
    )+
    geom_vline(xintercept = 0, linetype = "dashed") +
    theme_bw()+
    xlab(expression(Delta ~ log[2] * FC ~ "per 1% increase in Mito Ratio")) +
    ylab(expression(-log[10](FDR)))
p <-p+ coord_cartesian(
    xlim = c(min(volcano_df$logFC*0.01), max(volcano_df$logFC*0.01) + 0.5)
) + theme(
    axis.text.x = element_text(size = 25, color = "black"),     # tick labels
    axis.text.y = element_text(size = 25, color = "black"),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.3),
    plot.margin = margin(t = 10, b=10, r=10, l=10) #to fix clip off issue on top left
)

p <- p +
    annotate("segment",
           x = -1.9, xend = -1.9, y = 0.25, yend = 0.1,
           color = "#B66353", linewidth = 1.1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed")) +
    annotate("segment",
           x = 0.7, xend = 0.7, y = 0.1, yend = 0.25,
           color = "#B66353", linewidth = 1.1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"))+

    annotate("text", x = -1.3, y = 0.1, label = "ASD", vjust = 0,
        color="#B66353", size=12) +

    annotate("text", x = 1.3, y = 0.1, label = "ASD", vjust = 0,
        color="#B66353", size=12)
plot_file <- file.path(plot_dir, "L4_volcano1.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)

#############
##layer 3
#############
deg_model_vmf_3 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L3.rds"))
DEGs_vmf_3 <- read.csv(file = here(data_dir_vmf,"DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
deg_model_vmf_3 |>
  filter(-log10(adj.P.Val) > 1.8) |>
  select(gene_name)
SFARI_gene <- c("SHANK3", "SHANK1", "KCNB1", "CUX2", "CUX1", "HNRNPK", "CAMK2A", "CNTNAP2", "FOXG1", "SIN3A", "CNOT3", "PTEN")
volcano_df <- deg_model_vmf_3 |>
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    marker_type = case_when(
      gene_name %in% DEGs_vmf_3$gene_name ~ "L3 DEGs",
      TRUE ~ "Other"
    )
  )

label_df <- volcano_df |>
    filter(gene_name %in% SFARI_gene, gene_name %in% DEGs_vmf_3$gene_name)
p <- ggplot(volcano_df, aes(x = logFC*0.01, y = neg_log10_p)) +

  # Plot background genes first
  geom_point(
    data = subset(volcano_df, marker_type == "Other"),
    color = "grey60",
    alpha = 0.5
  ) +

  # Plot marker genes on top
  geom_point(
    data = subset(volcano_df, marker_type != "Other"),
    color = "#16FF32",
    size = 1
  ) +

  geom_text_repel(
    data = label_df, #subset(volcano_df, marker_type != "Other"),
       aes(
      x = logFC*0.01,       # x coordinate of the point
      y = neg_log10_p,      # y coordinate of the point
      label = gene_name
    ),
    color = "black",
    #family= "sans", #fontface="bold",
    size = 8,
    max.overlaps = Inf,# allow all labels
    box.padding = 1.5,
    force = 6,
      force_pull=0.01,
      nudge_y = 0.1,
      nudge_x = 0.2,
    point.padding = 0.3,
  ) +

  geom_vline(xintercept = 0, linetype = "dashed") +

  theme_bw() +

  xlab(expression(Delta ~ log[2]*FC ~ "per 1% increase in Mito Ratio")) +
  ylab(expression(-log[10](FDR)))
p <-p+ theme(
    axis.text.x = element_text(size = 25, color = "black"),     # tick labels
    axis.text.y = element_text(size = 25, color = "black"),
    axis.title.x = element_text(size = 25),
    axis.title.y = element_text(size = 25),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.3)
)

p <- p +
    annotate("segment",
           x = -1.6, xend = -1.6, y = 0.35, yend = 0.1,
           color = "#B66353", linewidth = 1.1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed")) +
    annotate("segment",
           x = 0.8, xend = 0.8, y = 0.1, yend = 0.35,
           color = "#B66353", linewidth = 1.1,
           arrow = arrow(length = unit(0.3, "cm"), type = "closed"))+

    annotate("text", x = -1.19, y = 0.1, label = "ASD", vjust = 0,
        color="#B66353", size=12) +

    annotate("text", x = 1.21, y = 0.1, label = "ASD", vjust = 0,
        color="#B66353", size=12)

plot_file <- file.path(plot_dir, "L3_volcano1.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
