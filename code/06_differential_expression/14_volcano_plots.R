## September 2026, Manisha Barse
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
library("ggplot2")
library("ggrepel")
library("grid")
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
SFARI_gene <- c("GSTM1", "PRODH", "ELOVL2", "BBOX1", "PLA2G5","GPAM", "PIPOX", "SLC13A5", "SLC7A10", "EDNRB", "PAQR8", "HYDIN", "HNRNPK","ZNF559", "ERCC5", "MGMT", "MERTK", "GLI3", "BOC", "ADAMTS16",  "MAPK15", "VEGFA", "GJB6", "CLDN10", "GRIN2C", "GPC6") 
## these are custom heatmap degs, not all are SFARI 
## these also include the list of DEGs mentioned in the manuscript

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
        size = 5,
        max.overlaps = Inf,
        box.padding = 1.1,
        point.padding = 0.5,
        force = 3,
        force_pull = 0.5,
        nudge_x = -0.99,#0.5,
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
        size = 5,
        max.overlaps = Inf,
        box.padding = 0.5,
        point.padding = 0.3,
        force = 1.5,
        force_pull = 1,
        nudge_x = 0.6,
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


########################
# LSIM volcano plots
########################
make_volcano <- function(data,
    deg_genes,
    sfari_genes,
    point_color,
    label_only_deg = TRUE) {
    volcano_df <- data |>
        mutate(
            neg_log10_p = -log10(adj.P.Val),
            
            marker_type = case_when(gene_name %in% deg_genes ~ "DEGs", TRUE ~ "Other"),
            
            logFC_plot = logFC * 0.01
        )
    
    # Select genes to label
    if (label_only_deg) {
        label_df <- volcano_df |>
            filter(gene_name %in% sfari_genes, gene_name %in% deg_genes)
        
    } else {
        label_df <- volcano_df |>
            filter(gene_name %in% sfari_genes)
        
    }
    
    # Divide labels according to the location of their points
    label_df <- label_df |>
        mutate(label_side = if_else(logFC_plot < 0, "left", "right"))
    
    # -----------------------------------------------------
    # Plot
    # -----------------------------------------------------
    
    p <- ggplot(volcano_df, aes(x = logFC_plot, y = neg_log10_p)) +
        
        # Background genes
        geom_point(
            data = subset(volcano_df, marker_type == "Other"),
            color = "grey60",
            alpha = 0.5
        ) +
        
        # DEGs
        geom_point(
            data = subset(volcano_df, marker_type != "Other"),
            color = point_color,
            size = 1
        ) +
        
    # -------------------------------------------------
    # SFARI labels on LEFT
    # -------------------------------------------------
    
    geom_text_repel(
        data = subset(label_df, label_side == "left"),
        
        aes(label = gene_name),
        
        color = "black",
        size = 7,
        
        max.overlaps = Inf,
        
        box.padding = 1.0,
        point.padding = 0.25,
        
        force = 2.5,
        force_pull = 0.5,
        
        nudge_x = -0.45,
        
        direction = "y",
        
        hjust = 1,
        
        min.segment.length = 0,
        
        segment.color = "grey40",
        segment.size = 0.35,
        
        seed = 123
    ) +
        
    # -------------------------------------------------
    # SFARI labels on RIGHT
    # -------------------------------------------------
    
    geom_text_repel(
        data = subset(label_df, label_side == "right"),
        
        aes(label = gene_name),
        
        color = "black",
        size = 7,
        
        max.overlaps = Inf,
        
        box.padding = 0.7,
        point.padding = 0.25,
        
        force = 2,
        force_pull = 0.6,
        
        nudge_x = 0.45,
        
        direction = "y",
        
        hjust = 0,
        
        min.segment.length = 0,
        
        segment.color = "grey40",
        segment.size = 0.35,
        
        seed = 123
    ) +
        
        # Zero line
        geom_vline(xintercept = 0, linetype = "dashed") +
        
        # Consistent x-axis
        scale_x_continuous(
            breaks = -2:2,
            limits = c(-2.3, 2.3),
            expand = c(0, 0)
        ) +
        
        # Y-axis
        scale_y_continuous(expand = expansion(mult = c(0.03, 0.15))) +
        
        xlab(x_label) +
        ylab(y_label) +
        
        common_theme
    
    return(p)
}

# ------------------------
# Common settings
# ------------------------
x_label <- expression(
    Delta ~ log[2] * FC ~
    "per 1% increase in Mito Ratio"
)

y_label <- expression(
    -log[10](FDR)
)

common_theme <- theme_bw() +
    theme(
        axis.text.x = element_text(size = 25, color = "black"),
        axis.text.y = element_text(size = 25, color = "black"),
        axis.title.x = element_text(size = 25),
        axis.title.y = element_text(size = 25),
        panel.border = element_rect(
            color = "black",
            fill = NA,
            linewidth = 1.3
        ),
        plot.margin = margin(
            t = 20,
            r = 20,
            b = 20,
            l = 20
        )
    )

#############
##layer 5
#############
deg_model_vmf_5 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L5.rds"))
DEGs_vmf_5 <- read.csv(file = here(data_dir_vmf,"DEG_L5_FDR0.05.csv"), stringsAsFactors = FALSE)

SFARI_gene_L5 <- c(
    "CASP1",
    "CHPT1",
    "SBDS"
)

p5 <- make_volcano(
    data = deg_model_vmf_5,
    deg_genes = DEGs_vmf_5$gene_name,
    sfari_genes = SFARI_gene_L5,
    point_color = "#FEAF16",
    label_only_deg = FALSE
)

p5 <- p5 +
    
    annotate(
        "segment",
        x = -1.8,
        xend = -1.8,
        y = 0.25,
        yend = 0.1,
        color = "#B66353",
        linewidth = 1.1,
        arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ) +
    
    annotate(
        "segment",
        x = 0.55,
        xend = 0.55,
        y = 0.1,
        yend = 0.25,
        color = "#B66353",
        linewidth = 1.1,
        arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ) +
    
    annotate(
        "text",
        x = -1.24,
        y = 0.1,
        label = "ASD",
        vjust = 0,
        color = "#B66353",
        size = 12
    ) +
    
    annotate(
        "text",
        x = 1,
        y = 0.1,
        label = "ASD",
        vjust = 0,
        color = "#B66353",
        size = 12
    )

plot_file <- file.path(plot_dir, "L5_volcano1.pdf")
ggsave(filename = plot_file, plot = p5, width = 7, height = 6, dpi = 300)

#############
##layer 4
#############
deg_model_vmf_4 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L4.rds"))
DEGs_vmf_4 <- read.csv(file = here(data_dir_vmf,"DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)

SFARI_gene_L4 <- c(
    "SHANK1", "SHANK3", "CNTNAP2", "KCNB1", "CUX1", "CUX2", "HNRNPK", "CAMK2A", 
    "SIN3A", "CNOT3", "PTEN", "GABRA3", "CNTN6", "GRM5", "PAX6", "SYT17", "ACTB",
    "CCNG1", "TRIO", "SERPINB1", "VGF"
)

deg_model_vmf_4 |>
    filter(-log10(adj.P.Val) > 1.66) |>
    select(gene_name) 

p4 <- make_volcano(
    data = deg_model_vmf_4,
    deg_genes = DEGs_vmf_4$gene_name,
    sfari_genes = SFARI_gene_L4,
    point_color = "#FE00FA",
    label_only_deg = TRUE
)
p4 <- p4 +
    
    annotate(
        "segment",
        x = -1.9,
        xend = -1.9,
        y = 0.25,
        yend = 0.1,
        color = "#B66353",
        linewidth = 1.1,
        arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ) +
    
    annotate(
        "segment",
        x = 0.7,
        xend = 0.7,
        y = 0.1,
        yend = 0.25,
        color = "#B66353",
        linewidth = 1.1,
        arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ) +
    
    annotate(
        "text",
        x = -1.3,
        y = 0.1,
        label = "ASD",
        vjust = 0,
        color = "#B66353",
        size = 12
    ) +
    
    annotate(
        "text",
        x = 1.3,
        y = 0.1,
        label = "ASD",
        vjust = 0,
        color = "#B66353",
        size = 12
    )
plot_file <- file.path(plot_dir, "L4_volcano1.pdf")
ggsave(filename = plot_file, plot = p4, width = 7, height = 6, dpi = 300)

#############
##layer 3
#############
deg_model_vmf_3 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L3.rds"))
DEGs_vmf_3 <- read.csv(file = here(data_dir_vmf,"DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)

SFARI_gene_L3 <- c(
    "SHANK3", "SHANK1", "KCNB1", "CUX2", "HNRNPK", "CAMK2A", "CNOT3", "CHD2", 
    "GABRG3", "GPHN", "DLG1", "DPP10", "RXFP3"#, "CCNG1"
)

deg_model_vmf_3 |>
    filter(-log10(adj.P.Val) > 1.5) |>
    select(gene_name) ## "RXFP3"

p3 <- make_volcano(
    data = deg_model_vmf_3,
    deg_genes = DEGs_vmf_3$gene_name,
    sfari_genes = SFARI_gene_L3,
    point_color = "#16FF32",
    label_only_deg = TRUE
)

p3 <- p3 +
    
    annotate(
        "segment",
        x = -1.8,
        xend = -1.8,
        y = 0.3,
        yend = 0.1,
        color = "#B66353",
        linewidth = 1.1,
        arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ) +
    
    annotate(
        "segment",
        x = 0.8,
        xend = 0.8,
        y = 0.1,
        yend = 0.3,
        color = "#B66353",
        linewidth = 1.1,
        arrow = arrow(length = unit(0.3, "cm"), type = "closed")
    ) +
    
    annotate(
        "text",
        x = -1.19,
        y = 0.1,
        label = "ASD",
        vjust = 0,
        color = "#B66353",
        size = 12
    ) +
    
    annotate(
        "text",
        x = 1.3,
        y = 0.1,
        label = "ASD",
        vjust = 0,
        color = "#B66353",
        size = 12
    )

plot_file <- file.path(plot_dir, "L3_volcano1.pdf")
ggsave(filename = plot_file, plot = p3, width = 7, height = 6, dpi = 300)

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
