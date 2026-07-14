#Manisha Barse May 2026
#reference from https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/devel/code/publication/Figure3/module-DEGs_dotplot.r

library(SpatialExperiment)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(here)

set.seed(123)

### #TODO: separate LSIM categories into unique and full-- the DEGs have same statistics from Full- so okay

data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
data_dir_LSIM_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")

plot_dir <- here("plots", "06_differential_expression", "15_figure3")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

LA_DEGs = read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))
LSIM_layer3 <- readRDS(here(data_dir_LSIM_DEGs, "i_voomLmFit_L3.rds"))
LSIM_layer4 <- readRDS(here(data_dir_LSIM_DEGs, "i_voomLmFit_L4.rds"))
LSIM_layer5a <- readRDS(here(data_dir_LSIM_DEGs, "i_voomLmFit_L5a.rds"))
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
  "L5_4" = "L5a"   # fix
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

##########################################
## story 1: Transcription Factor
#########################################

GO_plot <- bind_rows(GO_LA_filt, GO_all_LSIM_filt)
selected_GO <- c(
    "GO:0016591",
    "GO:0005669",
    "GO:0016251",
    "GO:0140223",
    "GO:1902554"
)
# Prepare plotting dataframe
GO_plot <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)

GO_plot <- GO_plot |> filter(ID %in% selected_GO)

table(GO_plot$Dataset, GO_plot$ID)

##########################################################################
## story 2: Cellular Metabolic Deficiencies and Mitochondrial Dysfunction
##########################################################################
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
    "GO:0047617"
)

GO_plot2 <- bind_rows(
    GO_LA_filt,
    GO_all_LSIM_filt,
    GO_unique_LSIM_filt
)

GO_plot2 <- GO_plot2 |>
    filter(ID %in% selected_GO2)

table(GO_plot2$Dataset, GO_plot2$ID)


################################################################################
#story3: Synaptic Dysfunction, Membrane Excitability, and Homeostatic Dysregulation
################################################################################
selected_GO3 <- c(
    "GO:0014069",
    "GO:0032279",
    "GO:0099560",
    "GO:0099175",
    "GO:0008021",
    "GO:0048786",
    "GO:0005267",
    "GO:0034702",
    "GO:0043197",
    "GO:0002274",
    "GO:0006909",
    "GO:0050321",
    "GO:0048156",
    "GO:0030426",
    "GO:0150034"
)

# Prepare plotting dataframe
GO_plot3 <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)

GO_plot3 <- GO_plot3 |> filter(ID %in% selected_GO3)

table(GO_plot3$Dataset, GO_plot3$ID)


####################################
## start prepping data for heatmap
###################################
### #TODO: make it a function; currently usung the code interactively
## Define plotting layers
GO_plot3 <- GO_plot2 |>
    mutate(
        Layer = case_when(
            Dataset == "L3" ~ "L3",
            Dataset == "L4" ~ "L4",
            Dataset == "L5a" ~ "L5a",

            Dataset == "L3_unique" ~ "L3_unique",
            Dataset == "L4_unique" ~ "L4_unique",
            Dataset == "L5a_unique" ~ "L5a_unique",

            TRUE ~ NA_character_
        )
    ) |>
    filter(!is.na(Layer))

## Ordered layers
layers <- c("L3", "L3_unique", "L4", "L4_unique", "L5a", "L5a_unique")

####################################
## extract GO -> gene relationships
###################################

GO_genes <- GO_plot3 |>
    select(ID, Description, Layer, geneID) |>
    distinct() |>
    separate_rows(geneID, sep = "/") |>
    rename(gene = geneID)

#############################
## add DEG logFC information
############################

GO_genes2 <- GO_genes |>

    ## map unique layers back to parent DEG layer
    mutate(
        DEG_layer = case_when(
            Layer %in% c("L3", "L3_unique") ~ "L3",
            Layer %in% c("L4", "L4_unique") ~ "L4",
            Layer %in% c("L5a", "L5a_unique") ~ "L5a"
        )
    ) |>

    ## join DEG values
    left_join(
        DEG_all |>
            filter(Dataset %in% c("L3", "L4", "L5a")) |>
            select(
                gene_name,
                Dataset,
                logFC
            ) |>
            distinct(),

        by = c(
            "gene" = "gene_name",
            "DEG_layer" = "Dataset"
        )
    )

#####################
## select top genes
####################

top_genes <- GO_genes2 |>
    group_by(ID, Description, gene) |>
    summarise(
        ##using max abs value- +, -
        max_abs_logFC = ifelse( 
            all(is.na(logFC)),
            NA,
            max(abs(logFC), na.rm = TRUE)
        ),
        .groups = "drop"
    ) |>
    filter(!is.na(max_abs_logFC)) |>
    group_by(ID) |>
    slice_max(
        max_abs_logFC,
        n = 5,
        with_ties = FALSE
    )

genes_used <- top_genes |>
    distinct(gene) |>
    pull(gene)
GO_genes_plot <- GO_genes2 |>
    filter(
        gene %in% genes_used
    ) |>
    filter(
        !is.na(Description),
        !is.na(gene)
    )

###########################
## create plotting matrix
#########################

heatmap_df <- expand_grid(
    ID = unique(GO_genes_plot$ID),
    gene = unique(GO_genes_plot$gene),
    Layer = layers
) |>
    left_join(
        GO_genes_plot |>
            mutate(present = TRUE) |>
            select(
                ID,
                Description,
                gene,
                Layer,
                present
            ),
        by = c("ID", "gene", "Layer")
    ) |>
    filter(!is.na(Description)) |>
    mutate(
        present = replace_na(present, FALSE)
    )

#####################
## factor ordering
####################

gene_order <- heatmap_df |> distinct(gene) |> pull(gene)

# ##story 1 ## keep genes prsent in all 3 layers, drop layer unique iDEGs
# gene_order <- setdiff(gene_order, c("PRKX"))

# ##story 3 ## keep genes prsent in all 3 layers, drop layer unique iDEGs
# gene_order <- setdiff(gene_order, c("TLR2", "FCGR1BP", "KCNK15"))

library(stringr)

go_labels <- GO_plot3 |>
    filter(ID %in% unique(GO_genes_plot$ID)) |>
    distinct(ID, Description) |>
    mutate(
        Description_wrapped = str_wrap(Description, width = 25)
    )
heatmap_df <- heatmap_df |>
    select(-Description) |>
    left_join(
        go_labels,
        by = "ID"
    ) |>
    mutate(
        Description = Description_wrapped
    ) |>
    select(-Description_wrapped)
go_order <- go_labels$Description_wrapped

heatmap_df <- heatmap_df |>
    mutate(
        gene_factor = factor(gene, levels = gene_order),
        go_factor = factor(Description, levels = rev(go_order))
    )

# ###########################
# ## top annotation (logFC)
# ###########################
genes_used <- gene_order

logfc_df <- DEG_all |>
    filter(Dataset %in% layers, gene_name %in% genes_used) |>
    mutate(logFC = logFC / 100) |>
    select(gene_name, Dataset, logFC, adj.P.Val ) |>
    distinct()


#########################################
## complete annotation grid
##########################################

logfc_df <- expand_grid(gene_name = genes_used, Dataset = layers) |>
    left_join(logfc_df, by = c("gene_name", "Dataset")) |> 
    mutate( DEG_sig = adj.P.Val < 0.05 )

#########################################
##v2 make stripes for unique LSIM iDEGS
########################################
## OUTER BOX SIZE
## width : height = 1 : 2
cell_width  <- 1.0
cell_height <- 2.0

## INNER TILE SIZE
tile_width  <- 0.90
tile_height <- 0.22

## spacing between GO rows
## must be >= cell_height to avoid overlap
row_spacing <- 2#2.3

## BORDER THICKNESS
outer_border_lwd <- 0.2
tile_border_lwd  <- 0.1

#############################################
## layer offsets
## fit neatly INSIDE the taller box
##############################################

layer_offsets <- c(
    L3          =  0.75,
    L3_unique   =  0.45,
    
    L4          =  0.15,
    L4_unique   = -0.15,
    
    L5a         = -0.45,
    L5a_unique  = -0.75
)

#############################
## top annotation settings
#############################

annotation_gap <- 1.0
annotation_height <- 0.35

################################
##  Heatmap positioning
################################

heatmap_df <- heatmap_df |>
    mutate(
        #########################
        ## unique layer flag
        ##########################
        
        is_unique = grepl("_unique$", Layer),
        
        ########################################
        ## same fill for unique/non-unique
        ########################################
        
        base_layer = case_when(
            str_detect(Layer, "^L3")  ~ "L3",
            str_detect(Layer, "^L4")  ~ "L4",
            str_detect(Layer, "^L5a") ~ "L5a"
        ),
        
        ###################
        ## positions
        ##################
        
        x = as.numeric(gene_factor),
        
        y_base = (seq_along(rev(go_order)) * row_spacing)[as.numeric(go_factor)],
        
        y = y_base + layer_offsets[Layer],
        
        ##############
        ## fills
        ##############
        
        fill_group = ifelse(present, base_layer, "Absent")
    )

###########################
## for full outer grid
###########################

cell_df <- expand_grid(
    gene_factor = factor(gene_order, levels = gene_order),
    go_factor = factor(rev(go_order), levels = rev(go_order))
) |>
    mutate(
        x_cell = as.numeric(gene_factor),
        y_cell = (seq_along(rev(go_order)) * row_spacing)[as.numeric(go_factor)])

##########################
## stripe overlay
############################

stripe_df <- heatmap_df |>
    filter(present, is_unique) |>
    mutate(
        #############################
        ## stripe coordinates
        ###########################
        
        x1 = x - 0.38,
        x2 = x - 0.08,
        x3 = x + 0.22,
        
        x1end = x - 0.18,
        x2end = x + 0.12,
        x3end = x + 0.42,
        
        y1 = y - 0.12,
        y2 = y - 0.12,
        y3 = y - 0.12,
        
        y1end = y + 0.12,
        y2end = y + 0.12,
        y3end = y + 0.12
    )

#################################
## top annotation positions
#################################

n_go <- length(go_order)

top_y <- max(cell_df$y_cell)

annotation_y <- c(
    L3          = top_y + annotation_gap + 2.4,
    L4          = top_y + annotation_gap + 1.6,
    L5a         = top_y + annotation_gap + 0.8
)

################################
## logFC positioning
###############################
genes_used <- unique(genes_used)
logfc_df <- logfc_df |>
    mutate(
        gene_factor = factor(gene_name, levels = genes_used),
        x = as.numeric(gene_factor),
        y = annotation_y[Dataset]
    )

annotation_border_df <- logfc_df |> distinct(x, y)

min_fc <- min(logfc_df$logFC, na.rm = TRUE)
max_fc <- max(logfc_df$logFC, na.rm = TRUE)

##########################################
## HIGHLIGHT GENES FROM SHEMATICS
##########################################
# library(ggtext)

##story1
# bold_genes <- c("GTF2H5", "GTF2B","GTF2A2", "GTF2H4", "POLR2J3", "SNAPC1")

#story2
bold_genes <- c("ATG5","DNAJA1", "GCLC", "MT-ND3", "HSPD1", "NDUFA5", "UQCRFS1", "CYCS", "COX20", "COX7B", "PRDX1", "PRDX3", "ALOX5AP", "S100A9", "ATP5MK", "ATP5F1C", "IL1B", "ABCD3")
    
# #story3
# bold_genes <- c("TTBK1", "BRSK1", "CPLX2", "SLC17A7", "SHANK3", "ARC", "ELFN2", "PTPRS")

gene_labels <- lapply(gene_order, function(g) {
    if (g %in% bold_genes) {
        bquote(bold(.(g)))
    } else {
        g
    }
})
##########################################
             ## PLOT
##########################################

p <- ggplot() +

    #####################################
    ## top annotation borders
    #####################################

    geom_tile(
        data = annotation_border_df,
        aes(x = x, y = y),
        width = tile_width,
        height = annotation_height,
        fill = NA,
        color = "black",
        linewidth = outer_border_lwd
    ) +

    ########################################################
    ## top annotation heatmap
    ########################################################

    geom_tile(
        data = logfc_df,
        aes(x = x, y = y, fill = logFC),
        width = tile_width,
        height = annotation_height,
        color = "black",
        linewidth = outer_border_lwd
    ) +
    geom_text(
        data = subset(logfc_df, DEG_sig),
        aes(x = x, y = y, label = "*"),
        color = "black",
        size = 2,
        fontface = "bold",
        show.legend = FALSE
    )+

    ##########################
    ## logFC scale
    ##########################

    scale_fill_gradient2(
        low = "#7B3294",#"#7D6AAA",#"#2166AC",
        mid = "white",
        high = "#005A24",#"#008837",#"#AD6B2D",#"#B2182B",
        midpoint = 0,
        na.value = "grey20",
        name = "logFC"
    ) +
# scale_fill_gradient2(
#     low = "#7B3294",
#     mid = "white",
#     high = "#005A24",#"#008837",
# 
#     midpoint = 0,
# 
#     limits = c(
#         min(logfc_df$logFC, na.rm = TRUE),
#         max(logfc_df$logFC, na.rm = TRUE)
#     ),
# 
#     na.value = "grey20",
# 
#     name = "logFC"
# )+

    ggnewscale::new_scale_fill() +

    ##################
    ## outer grid
    ################

    geom_tile(
        data = cell_df,
        aes(
            x = x_cell,
            y = y_cell
        ),
        width = cell_width,
        height = cell_height,
        fill = NA,
        color = "black",
        linewidth = outer_border_lwd
    ) +

    ########################
    ## inner stacked tiles
    #######################
    geom_tile(
        data = heatmap_df,
        aes(
            x = x,
            y = y,
            fill = fill_group
        ),
        width = tile_width,
        height = tile_height,
        color = "black",
        linewidth = tile_border_lwd
    ) +

##############
## stripes
##############

geom_segment(
    data = stripe_df,
    aes(
        x = x1,
        xend = x1end,
        y = y1,
        yend = y1end,
        linetype = "Unique"
    ),
    inherit.aes = FALSE,
    linewidth = 0.4,
    color = "black"
) +

geom_segment(
    data = stripe_df,
    aes(
        x = x2,
        xend = x2end,
        y = y2,
        yend = y2end,
        linetype = "Unique"
    ),
    inherit.aes = FALSE,
    linewidth = 0.4,
    color = "black"
) +

geom_segment(
    data = stripe_df,
    aes(
        x = x3,
        xend = x3end,
        y = y3,
        yend = y3end,
        linetype = "Unique"
    ),
    inherit.aes = FALSE,
    linewidth = 0.4,
    color = "black"
) +
    
    ###################
    ## layer colors
    ###################

    scale_fill_manual(
        values = c(
            L3 = "#2ED9FF",
            L4 = "#E4E1E3",
            L5a = "#FEAF16",
            Absent = "grey50"
        ),

        name = "GO overlap"
    ) +
scale_linetype_manual(
    values = c(Unique = "solid"),
    name = "Tile type",
    guide = guide_legend(
    override.aes = list(linewidth = 1.2)
)
) +
    ##############
    ## X axis
    #############

    scale_x_continuous(
        breaks = seq_along(gene_order),
        labels = gene_labels,#gene_order,
        expand = c(0, 0)
    ) +

    #############
    ## Y axis
    #############

    scale_y_continuous(
        breaks = c(unique(cell_df$y_cell), annotation_y), 
        labels = c(rev(go_order), names(annotation_y)), 
        expand = c(0, 0)
    ) +

    #######################
    ## fixed coordinates
    #######################

    coord_fixed(ratio = 1, clip = "off")+

    ##################
    ## theme
    #################

    theme_minimal(base_size = 16) +

    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5,
            size = 16
        ), 
        axis.text.y = element_text(size = 18),
        axis.title.x = element_text(size = 22, face = "bold"),
        axis.title.y = element_text(size = 22, face = "bold"),
        legend.title = element_text(face = "bold")
    ) +

    labs(x = "Genes", y = "Enriched Term")


############
## Save
##########
plot_file <- file.path(plot_dir, "vmf_story1.pdf")
ggsave(filename = plot_file, plot = p, width = 12, height = 6, dpi = 300)

plot_file <- file.path(plot_dir, "vmf_story2.pdf")
ggsave(plot_file, p, width = 24, height = 10, dpi = 300)

plot_file <- file.path(plot_dir, "vmf_story3.pdf")
ggsave(filename = plot_file, plot = p, width = 15, height = 10, dpi = 300)
