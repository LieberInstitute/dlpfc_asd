#Manisha Barse May 2026
#reference from https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/devel/code/publication/Figure3/module-DEGs_dotplot.r

library(SpatialExperiment)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(here)

set.seed(123)

### #TODO: separate LSIM categories into unique and full

data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
data_dir_LSIM_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")

plot_dir <- here("plots", "06_differential_expression", "15_figure3")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

LA_DEGs = read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))
LSIM_layer3 <- read.csv(file = here(data_dir_LSIM_DEGs, "DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
LSIM_layer4 <- read.csv(file = here(data_dir_LSIM_DEGs, "DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
LSIM_layer5a <- read.csv(file = here(data_dir_LSIM_DEGs, "DEG_L5a_FDR0.05.csv"), stringsAsFactors = FALSE)
LSIM_layer3$Regulation <- ifelse(LSIM_layer3$logFC < 0, "Downregulated", "Upregulated")
LSIM_layer4$Regulation <- ifelse(LSIM_layer4$logFC < 0, "Downregulated", "Upregulated")
LSIM_layer5a$Regulation <- ifelse(LSIM_layer5a$logFC < 0, "Downregulated", "Upregulated")
LSIM_all_layers <- dplyr::bind_rows(
  LSIM_layer3,
  LSIM_layer4,
  LSIM_layer5a
) #3200

LSIM_unique_DEGs = read.csv(here("processed-data", "06_differential_expression","09_GO", "post_drop", "unique_dataset_DEGs_by_cluster.csv")) #1800

cluster_map <- c(
  "L3"   = "L3",
  "L4"   = "L4",
  "L5_4" = "L5a"   #  key fix
)
# LSIM_unique_DEGs <- LSIM_unique_DEGs |>
#     mutate(cluster_short = sub("~.*", "", cluster))
LSIM_unique_DEGs <- LSIM_unique_DEGs |>
  mutate(
    cluster_raw = sub("~.*", "", cluster),
    cluster_short = recode(cluster_raw, !!!cluster_map)
  )
LA_DEGs_std <- LA_DEGs |>
    mutate(Dataset = "LA") |>
    select(gene_name, Dataset, Regulation, logFC, adj.P.Val)
LSIM_unique_DEGs_std <- LSIM_unique_DEGs |>
    mutate(Dataset = cluster_short) |>
    select(gene_name, Dataset, Regulation, logFC, adj.P.Val)
LSIM_full_DEGs_std <- LSIM_all_layers |>
    mutate(Dataset = cluster) |>
    select(gene_name, Dataset, Regulation, logFC, adj.P.Val)
DEG_all <- bind_rows(LA_DEGs_std, LSIM_full_DEGs_std, LSIM_unique_DEGs_std)

data_dir_GO <- here("processed-data", "06_differential_expression", "09_GO", "post_drop")

# plot main figure modules 2.3 | Transcriptional Regulation and DNA Repair
GO_LA <- read.csv(here(data_dir_GO, "filtered_LA_covar_Dx_only_GO_padjust_0.2.csv"))
GO_unique_LSIM <- read.csv(here(data_dir_GO, "unique_DEGs_GO_results_by_clusters.csv"))
GO_unique_LSIM <- GO_unique_LSIM |>
    mutate(Cluster_short = paste0(sub("~.*", "", Cluster),
        "_", sub(".*_", "", Cluster)))

GO_full_LSIM <- readRDS(here(data_dir_GO,"GO_result_voomLMFit_full.rds"))
GO_all_LSIM_filtered <- map(GO_full_LSIM, function(x) {
    df <- x@compareClusterResult |>
        filter(p.adjust < 0.05)
    x@compareClusterResult <- df
    x
})
## make the list of 3 to dataframe
GO_all_LSIM_filtered_df <- imap_dfr(GO_all_LSIM_filtered,
    ~ .x@compareClusterResult |>
        mutate(Ontology = .y))

GO_LA_filt <- GO_LA |>
    filter(Cluster %in% c("up", "down")) |>
    mutate(Dataset = "LA", Regulation = Cluster)

GO_all_LSIM_filt <- GO_all_LSIM_filtered_df |>
    mutate(
        Dataset = case_when(
            Cluster %in% c("L3_up", "L4_up", "L5a_up") ~ paste0(gsub("_up|_down", "", Cluster), ""),
            TRUE ~ gsub("_up|_down", "", Cluster)
        ),
        Regulation = ifelse(grepl("_up", Cluster), "up", "down")
    )

GO_unique_LSIM_filt <- GO_unique_LSIM |>
    mutate(
        Dataset = case_when(
            grepl("L3", Cluster_short) ~ "L3_unique",
            grepl("L4", Cluster_short) ~ "L4_unique",
            grepl("L5_4", Cluster_short) ~ "L5a_unique"
        ),
        Regulation = ifelse(grepl("_up", Cluster_short), "up", "down")
    )

GO_all <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)
#check
# GO_all <- GO_all |>
#     mutate(Dataset = case_when(
#         grepl("L3", Dataset) ~ "L3",
#         grepl("L4", Dataset) ~ "L4",
#         grepl("L5a", Dataset) ~ "L5a",
#         Dataset == "LA" ~ "LA",
#         TRUE ~ Dataset
#     ))
# GO_all_expanded <- GO_all |>
#     separate_rows(geneID, sep = "/") |>
#     mutate(gene_name = geneID)
#
# plot_df <- GO_all_expanded |>
#   left_join(
#     DEG_all,
#     by = c("gene_name", "Dataset")
#   )
# plot_df <- plot_df |>
#     mutate(Regulation = Regulation.y) |>
#     select(-Regulation.x, -Regulation.y) #(x is up and down)
# plot_df <- plot_df |> distinct(ID, gene_name, Dataset, .keep_all = TRUE)
GO_plot <- bind_rows(GO_LA_filt, GO_all_LSIM_filt)
selected_GO <- c(
    "GO:0016591",
    "GO:0005669",
    "GO:0016251",
    "GO:0140223",
    "GO:1902554"
)
GO_plot <- GO_plot |> filter(ID %in% selected_GO)
GO_plot <- GO_plot |>
    mutate(Layer = case_when(
        Dataset == "LA" ~ "LA",
        grepl("L3", Cluster) ~ "L3",
        grepl("L4", Cluster) ~ "L4",
        grepl("L5a", Cluster) ~ "L5a",
        TRUE ~ "Other"
    ))

GO_plot <- GO_plot |>
    distinct(ID, Layer, Regulation, .keep_all = TRUE)


# Order GO terms
GO_plot <- GO_plot |>
    mutate(Description = factor(Description, levels = rev(unique(Description))))

##########################################
## extract GO term -> gene relationships
#########################################

GO_genes <- GO_plot |>
    select(ID, Description, Layer, geneID) |>
    distinct() |>
    separate_rows(geneID, sep = "/") |>
    rename(gene = geneID)

##############################
## add DEG logFC information
#############################

GO_genes2 <- GO_genes |>
    left_join(
        DEG_all |>
            filter(Dataset %in% c("L3", "L4", "L5a")) |>
            select(gene_name, Dataset, logFC),
        by = c("gene" = "gene_name", "Layer" = "Dataset")
    )

#################################
## Select top genes per GO term
#################################

top_genes <- GO_genes2 |>
    group_by(ID, Description, gene) |>
    summarise(
        max_abs_logFC = max(abs(logFC), na.rm = TRUE),
        .groups = "drop"
    ) |>
    group_by(ID) |>
    slice_max(max_abs_logFC, n = 5, with_ties = FALSE)

GO_genes_top <- GO_genes2 |>
    semi_join(top_genes, by = c("ID", "Description", "gene")) |>
    filter(!is.na(Description), !is.na(gene))
####################################
## Create GO x gene x layer matrix
####################################

layers <- c("L3", "L4", "L5a")

heatmap_df <- expand_grid(
    ID = unique(GO_genes_top$ID),
    gene = unique(GO_genes_top$gene),
    Layer = layers
) |>
    left_join(
        GO_genes_top |>
            mutate(present = TRUE) |>
            select(ID, Description, gene, Layer, present),
        by = c("ID", "gene", "Layer")
    ) |>
    mutate(present = replace_na(present, FALSE))

###################
## Order factors
##################

gene_order <- unique(heatmap_df$gene)
# go_order <- unique(heatmap_df$Description)
go_order <- GO_genes_top |>
    distinct(Description) |>
    pull(Description)

heatmap_df <- heatmap_df |>
    mutate(
        gene_factor = factor(gene, levels = gene_order),
        go_factor = factor(Description, levels = rev(go_order))
    )

#############################
## Position stacked layers
###########################

heatmap_df <- heatmap_df |>
    mutate(
        layer_offset = case_when(
            Layer == "L3"  ~  0.3,
            Layer == "L4"  ~  0,
            Layer == "L5a" ~ -0.3
        ),
        x = as.numeric(gene_factor),
        y = as.numeric(go_factor) + layer_offset,
        fill_group = ifelse(present, Layer, "Absent")
    )
heatmap_df <- heatmap_df |>
    filter(!is.na(Description), !is.na(gene))
#########################
## FULL grid for borders 
##########################

cell_df <- expand_grid(
    gene_factor = factor(gene_order, levels = gene_order),
    go_factor = factor(go_order, levels = go_order)
) |>
    mutate(
        x_cell = as.numeric(gene_factor),
        y_cell = as.numeric(go_factor)
    )

###################################
## Top annotation data (logFC)
###################################

genes_used <- gene_order

logfc_df <- DEG_all |>
    filter(
        Dataset %in% layers,
        gene_name %in% genes_used
    ) |>
    mutate(logFC = logFC / 100) |>
    select(gene_name, Dataset, logFC) |>
    distinct()

#####################################
## Complete grid for annotation
#####################################

logfc_df <- expand_grid(
    gene_name = genes_used,
    Dataset = layers
) |>
    left_join(logfc_df, by = c("gene_name", "Dataset"))

######################################
## Position annotation ABOVE heatmap 
######################################

n_go <- length(go_order)
gap <- 0.6

logfc_df <- logfc_df |>
    mutate(
        gene_factor = factor(gene_name, levels = genes_used),
        x = as.numeric(gene_factor),
        y = case_when(
            Dataset == "L3"  ~ n_go + gap + 1.2,
            Dataset == "L4"  ~ n_go + gap + 0.8,
            Dataset == "L5a" ~ n_go + gap + 0.4
        )
    )

annotation_border_df <- logfc_df |>
    distinct(x, y)

############
## Plot
############

p <- ggplot() +

    # TOP border
    geom_tile(
        data = annotation_border_df,
        aes(x = x, y = y),
        width = 0.9, height = 0.35,
        fill = NA, color = "black", linewidth = 0.4
    ) +

    # TOP logFC heatmap
    geom_tile(
        data = logfc_df,
        aes(x = x, y = y, fill = logFC),
        width = 0.9, height = 0.35,
        color = "black", linewidth = 0.4
    ) +

    scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        na.value = "grey20",
        name = "logFC"
    ) +

    ggnewscale::new_scale_fill() +

    # FULL outer grid (FIXED)
    geom_tile(
        data = cell_df,
        aes(x = x_cell, y = y_cell),
        width = 1, height = 1,
        fill = NA,
        color = "black",
        linewidth = 0.4
    ) +

    # stacked heatmap
    geom_tile(
        data = heatmap_df,
        aes(x = x, y = y, fill = fill_group),
        width = 0.9, height = 0.3,
        color = "black", linewidth = 0.2
    ) +

    scale_fill_manual(
        values = c(
            L3 = "#2ED9FF",
            L4 = "#E4E1E3",
            L5a = "#FEAF16",
            Absent = "grey50"
        ),
        name = "GO overlap"
    ) +

    scale_x_continuous(
        breaks = seq_along(gene_order),
        labels = gene_order,
        expand = c(0, 0)
    ) +

    scale_y_continuous(
        breaks = c(
            seq_along(go_order),
            n_go + gap + c(1.2, 0.8, 0.4)
        ),
        labels = c(go_order, "logFC_L3", "logFC_L4", "logFC_L5a"),
        expand = c(0, 0)
    ) +

    coord_fixed(clip = "off") +

    theme_minimal(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 14),
        legend.title = element_text(face = "bold"),
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
    ) +

    labs(x = "Genes", y = "Enriched Term")

##############
## Save
##############
plot_file <- file.path(plot_dir, "TF_heatmap_tile_stack.pdf")
ggsave(plot_file, p, width = 15, height = 10, dpi = 300)

# label_df <- GO_plot |>
#   group_by(ID, Description) |>
#   summarise(
#     x = max(Count) + 0.5,   # or slightly beyond longest bar
#     y = Description,
#     .groups = "drop"
#   )
# p1 <- ggplot(GO_plot, aes(x = Count, y = Description, fill = Layer)) +
#     
#     geom_col(
#         position = position_dodge2(width = 0.5, preserve = "single"),
#         # alpha = 0.8,
#         width = 0.7,
#         color = "black",
#         linewidth = 0.3
#     ) +
#     scale_fill_manual(values = c(
#         "LA" = "#B279A2",
#         "L3" = "#2ED9FF",
#         "L4" = "#E4E1E3",
#         "L5a" = "#FEAF16"
#     )) +
#     
#     geom_text(
#         data = label_df,
#         aes(x = 0.3, y = Description, label = Description),
#         inherit.aes = FALSE,
#         hjust = 0,
#         size = 3
#     ) +
#     
#     facet_wrap( ~ Regulation, nrow = 1) +
#     
#     theme_bw() +
#     
#     labs(x = "Gene Count", y = NULL, fill = "Layer") +
#     
#     theme(
#         axis.text.y = element_blank(),
#         axis.ticks.y = element_blank(),
#         legend.position = "bottom"
#     ) +
#     coord_cartesian(clip = "off")
# 
# 
# plot_file <- file.path(plot_dir, "TF_bar_plot.pdf")
# ggsave(filename = plot_file, plot = p1, width = 10, height = 5, dpi = 300)





## story 2: Cellular Metabolic Deficiencies and Mitochondrial Dysfunction
GO_all <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)
#GO_plot <- bind_rows(GO_LA_filt, GO_all_LSIM_filt)
selected_GO2 <- c(
"GO:0003954",
"GO:0098803",
"GO:0005743",
"GO:0033108",
"GO:0005744",
"GO:0045259",
"GO:0140662",
"GO:0051082",
"GO:0004601",
"GO:0016209",
"GO:0051409",
"GO:0006631",
"GO:0047617")

# Prepare plotting dataframe

GO_plot2 <- GO_all |>
    
    filter(ID %in% selected_GO2) |>
    
    mutate(
        Layer = case_when(
    Dataset == "LA" ~ "LA",

    grepl("^L3", Cluster) |
        grepl("^L3", Cluster_short) ~ "L3",

    grepl("^L4", Cluster) |
        grepl("^L4", Cluster_short) ~ "L4",

    grepl("^L5a", Cluster) |
        grepl("^L5_4", Cluster) |
        grepl("^L5a", Cluster_short) |
        grepl("^L5_4", Cluster_short) ~ "L5a",

    TRUE ~ "Other"
),
        
        # use FDR
        FDR = p.adjust,
        
        # better plotting scale
        neglogFDR = -log10(FDR),
        
        # wrap GO descriptions
        Description_wrap = str_wrap(Description, width = 35)
    ) |>
    
    distinct(
        ID,
        Layer,
        Regulation,
        .keep_all = TRUE
    )

# Order GO terms
GO_order <- GO_plot2 |>
    group_by(Description_wrap) |>
    summarise(maxFDR = max(neglogFDR, na.rm = TRUE)) |>
    arrange(maxFDR)

GO_plot2$Description_wrap <- factor(
    GO_plot2$Description_wrap,
    levels = GO_order$Description_wrap
)



p_custom <- ggplot(
    GO_plot2,
    aes(
        y = Description_wrap,
        x = neglogFDR,
        color = Layer
    )
) +

    # horizontal lines
    geom_segment(
        aes(
            x = 0,
            xend = neglogFDR,
            y = Description_wrap,
            yend = Description_wrap
        ),
        linewidth = 1.2#,
       # alpha = 0.9
    ) +

    # endpoint dots
    geom_point(
        aes(size = Count, fill= Layer),
        shape = 21,
        stroke = 0.7,      # black border thickness
        color = "black"
        #fill = "white"
    ) +

    # custom layer colors
    scale_color_manual(
        values = c(
            "LA" = "#B279A2",
            "L3" = "#2ED9FF",
            "L4" = "#E4E1E3",
            "L5a" = "#FEAF16")
    ) +
scale_fill_manual(
    values = c(
        "LA" = "#B279A2",
        "L3" = "#2ED9FF",
        "L4" = "#E4E1E3",
        "L5a" = "#FEAF16"
    )
) +
    scale_size_continuous(
        name = "Gene Count",
        range = c(3, 10)
    ) +

    facet_wrap(
        ~ Regulation,
        nrow = 1
    ) +

    labs(
        x = expression(-log[10]("FDR")),
        y = NULL,
        color = "Layer"
    ) +

    theme_bw() +

    theme(
        legend.position = "bottom",
        
        strip.background = element_blank(),
        
        panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        
        axis.text.y = element_text(size = 10),
        
        axis.text.x = element_text(size = 10)
    )

plot_file <- file.path(plot_dir, "story2.1.pdf")
ggsave(filename = plot_file, plot = p_custom, width = 8, height = 5, dpi = 300)



