#Manisha Barse May 2026
#inspired from https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/devel/code/publication/Figure3/module-DEGs_dotplot.r

library(SpatialExperiment)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(here)

set.seed(123)

### #TODO: separate LSIM categories into unique and full-- the DEGs have same statistics from Full- so okay

#data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
data_dir_LSIM_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "offset")

plot_dir <- here("plots", "06_differential_expression", "15_figure3", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#LA_DEGs = read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))
LSIM_layer3 <- readRDS(here(data_dir_LSIM_DEGs, "i_voomLmFit_L3.rds"))
LSIM_layer4 <- readRDS(here(data_dir_LSIM_DEGs, "i_voomLmFit_L4.rds"))
# LSIM_layer5 <- readRDS(here(data_dir_LSIM_DEGs, "i_voomLmFit_L5.rds"))
LSIM_layer3$Regulation <- ifelse(LSIM_layer3$logFC < 0, "Downregulated", "Upregulated")
LSIM_layer4$Regulation <- ifelse(LSIM_layer4$logFC < 0, "Downregulated", "Upregulated")
# LSIM_layer5$Regulation <- ifelse(LSIM_layer5$logFC < 0, "Downregulated", "Upregulated")
LSIM_all_layers <- dplyr::bind_rows(
  LSIM_layer3,
  LSIM_layer4#,
  #LSIM_layer5
) #3200

LSIM_unique_DEGs = read.csv(here("processed-data", "06_differential_expression","09_GO", "offset", "unique_dataset_DEGs_by_cluster.csv")) #1800

cluster_map <- c(
  "L3"   = "L3",
  "L4"   = "L4"#,
 # "L5" = "L5"   # fixed
)
# LSIM_unique_DEGs <- LSIM_unique_DEGs |>
#     mutate(cluster_short = sub("~.*", "", cluster))
LSIM_unique_DEGs <- LSIM_unique_DEGs |>
  mutate(
    cluster_raw = sub("~.*", "", cluster),
    cluster_short = recode(cluster_raw, !!!cluster_map)
  )
# LA_DEGs_std <- LA_DEGs |>
#     mutate(Dataset = "LA") |>
#     select(gene_name, Dataset, Regulation, logFC, adj.P.Val)
LSIM_unique_DEGs_std <- LSIM_unique_DEGs |>
    mutate(Dataset = cluster_short) |>
    dplyr::select(gene_name, Dataset, Regulation, logFC, adj.P.Val)
LSIM_full_DEGs_std <- LSIM_all_layers |>
    mutate(Dataset = cluster) |>
    dplyr::select(gene_name, Dataset, Regulation, logFC, adj.P.Val)
#DEG_all <- bind_rows(LA_DEGs_std, LSIM_full_DEGs_std, LSIM_unique_DEGs_std)
DEG_all <- bind_rows(LSIM_full_DEGs_std, LSIM_unique_DEGs_std)

data_dir_GO <- here("processed-data", "06_differential_expression", "09_GO", "offset")

# plot main figure modules 2.3 | Transcriptional Regulation and DNA Repair
#GO_LA <- read.csv(here(data_dir_GO, "filtered_LA_covar_Dx_only_GO_padjust_0.2.csv"))
######################################################################
#GO_unique_LSIM <- read.csv(here(data_dir_GO, "unique_DEGs_GO_results_by_clusters.csv"))
unique_genes <- unique(LSIM_unique_DEGs_std$gene_name)


######################################################################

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

# GO_LA_filt <- GO_LA |>
#     filter(Cluster %in% c("up", "down")) |>
#     mutate(Dataset = "LA", Regulation = Cluster)

GO_all_LSIM_filt <- GO_all_LSIM_filtered_df |>
    mutate(
        Dataset = case_when(
            Cluster %in% c("L3_up", "L4_up", "L5_up") ~ paste0(gsub("_up|_down", "", Cluster), ""),
            TRUE ~ gsub("_up|_down", "", Cluster)
        ),
        Regulation = ifelse(grepl("_up", Cluster), "up", "down")
    )

GO_unique_LSIM_filt <- GO_unique_LSIM |>
    mutate(
        Dataset = case_when(
            grepl("L3", Cluster_short) ~ "L3_unique",
            grepl("L4", Cluster_short) ~ "L4_unique",
            grepl("L5", Cluster_short) ~ "L5_unique"
        ),
        Regulation = ifelse(grepl("_up", Cluster_short), "up", "down")
    )

GO_unique_LSIM <- GO_all_LSIM_filt |>
    rowwise() |>
    mutate(
        geneID = paste(
            intersect(
                strsplit(geneID, "/")[[1]],
                unique_genes
            ),
            collapse = "/"
        )
    ) |>
    ungroup() |>
    filter(geneID != "")

GO_unique_LSIM <- GO_unique_LSIM |>
    mutate(Cluster_short = paste0(sub("~.*", "", Cluster),
        "_", sub(".*_", "", Cluster)))
# Prepare plotting dataframe
#GO_all <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)
GO_all <- bind_rows(GO_all_LSIM_filt, GO_unique_LSIM_filt)

###########################################################
# 1. Transcription & Translation Subset (L3_down, L4_down)
##########################################################

tx_tl_terms <- GO_all |>
    filter(str_detect(
        Description, 
        regex("transcript|translat|polymerase|TFIID|ribonucleoprotein|ribosome|tRNA|rRNA|initiation factor", ignore_case = TRUE)))#

drop_terms <- c("DNA-directed RNA polymerase complex", "translation factor activity","translation initiation factor activity", "RNA polymerase II general transcription initiation factor activity")

tx_tl_terms_filtered <- tx_tl_terms |> filter(!Description %in% drop_terms)

selected_GO <-  tx_tl_terms_filtered$ID

GO_plot <- GO_all |> filter(ID %in% selected_GO) 

table(GO_plot$Dataset, GO_plot$ID)

library(writexl)
write_xlsx(tx_tl_terms, "Layer_Transcription_Translation_Terms.xlsx")

################################################################################
#story3: Synaptic Dysfunction, Membrane Excitability, and Homeostatic Dysregulation
################################################################################

library(rrvgo)
library(org.Hs.eg.db)
library(dplyr)
library(tibble)

# Get synaptic GO terms
synaptic_terms <- GO_all |>
    filter(str_detect(
        Description,
        regex(
            "synap|postsynap|presynap|spine|dendrit|vesicle|calyx of Held|trans-synaptic|plasticity|axon",
            ignore_case = TRUE
        )
    )) |>
    # Explicitly remove calyx of Held
    filter(!str_detect(Description, regex("calyx of Held", ignore_case = TRUE)))


# Function to reduce redundancy within each ontology
get_rrvgo_representatives <- function(go_data, ontology, threshold = 0.1) {
    go_terms <- go_data |>
        filter(Ontology == ontology) |>
        distinct(ID) |>
        pull(ID)
    
    if (length(go_terms) < 2) {
        return(tibble(
            go = go_terms,
            cluster = 1,
            term = NA_character_
        ))
    }
    
    # Semantic similarity
    sim_matrix <- calculateSimMatrix(go_terms,
        orgdb = "org.Hs.eg.db",
        ont = ontology,
        method = "Rel")
    
    # Score used by rrvgo to choose representative
    scores <- go_data |>
        filter(Ontology == ontology) |>
        group_by(ID) |>
        summarise(score = max(-log10(p.adjust), na.rm = TRUE),
            .groups = "drop") |>
        tibble::deframe()
    
    # Reduce redundant terms
    reduced_terms <- reduceSimMatrix(
        sim_matrix,
        scores = scores,
        threshold = threshold,
        orgdb = "org.Hs.eg.db"
    )
    
    reduced_terms
}

# Run separately for BP, MF and CC
rrvgo_BP <- get_rrvgo_representatives(synaptic_terms, "BP", threshold = 0.1)
rrvgo_MF <- get_rrvgo_representatives(synaptic_terms, "MF", threshold = 0.1)
rrvgo_CC <- get_rrvgo_representatives(synaptic_terms, "CC", threshold = 0.1)


# combine the three ontologies
rrvgo_synaptic <- bind_rows(
    rrvgo_BP,
    rrvgo_MF,
    rrvgo_CC
)
representative_terms <- rrvgo_synaptic |> filter(termDispensability == 0)
drop_GO <- c("regulation of postsynaptic density organization", "dendritic spine morphogenesis", "dendrite membrane")

selected_GO3 <- representative_terms |> filter(!term %in% drop_GO) |> pull(go)

GO_plot <- GO_all |> filter(ID %in% selected_GO3)

table(GO_plot$Dataset, GO_plot$ID)

write_xlsx(synaptic_terms, "Layer_Synaptic_Plasticity_Terms.xlsx")

####################################
## start prepping data for heatmap
###################################
### #TODO: make it a function; currently usung the code interactively
## Define plotting layers
GO_plot3 <- GO_plot |>
    mutate(
        Layer = case_when(
            Dataset == "L3" ~ "L3",
            Dataset == "L4" ~ "L4",
           # Dataset == "L5" ~ "L5",
            Dataset == "L3_unique" ~ "L3_unique",
            Dataset == "L4_unique" ~ "L4_unique",
            #Dataset == "L5_unique" ~ "L5_unique",

            TRUE ~ NA_character_
        )
    ) |>
    filter(!is.na(Layer))

## Ordered layers
layers <- c("L3", "L3_unique", "L4", "L4_unique")

####################################
## extract GO -> gene relationships
###################################

GO_genes <- GO_plot3 |>
    dplyr::select(ID, Description, Layer, geneID) |>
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
            Layer %in% c("L4", "L4_unique") ~ "L4"#,
            #Layer %in% c("L5", "L5_unique") ~ "L5"
        )
    ) |>

    ## join DEG values
    left_join(
        DEG_all |>
            filter(Dataset %in% c("L3", "L4")) |>
            dplyr::select(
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
        n = 3,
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
            dplyr::select(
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

##story 3 ## keep genes prsent in all 3 layers, drop layer unique iDEGs
# gene_order <- setdiff(gene_order, c("TLR2", "FCGR1BP", "KCNK15"))

library(stringr)

go_labels <- GO_plot3 |>
    filter(ID %in% unique(GO_genes_plot$ID)) |>
    distinct(ID, Description) |>
    mutate(
        Description_wrapped = str_wrap(Description, width = 30)
    )
heatmap_df <- heatmap_df |>
    dplyr::select(-Description) |>
    left_join(
        go_labels,
        by = "ID"
    ) |>
    mutate(
        Description = Description_wrapped
    ) |>
    dplyr::select(-Description_wrapped)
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
    dplyr::select(gene_name, Dataset, logFC, adj.P.Val ) |>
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
cell_height <- 1.8

## INNER TILE SIZE
tile_width  <- 0.90
tile_height <- 0.22

## spacing between GO rows
## must be >= cell_height to avoid overlap
row_spacing <- 1.8#2.3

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
    L4_unique   = -0.15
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
            str_detect(Layer, "^L4")  ~ "L4"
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
        
        x1end = x - 0.16,
        x2end = x + 0.14,
        
        y1 = y - 0.12,
        y2 = y - 0.12,
        
        y1end = y + 0.12,
        y2end = y + 0.12
    )

#################################
## top annotation positions
#################################

n_go <- length(go_order)

top_y <- max(cell_df$y_cell)

annotation_y <- c(
    L3          = top_y + annotation_gap + 2,
    L4          = top_y + annotation_gap + 1.2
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

# #story2
# bold_genes <- c("ATG5","DNAJA1", "GCLC", "MT-ND3", "HSPD1", "NDUFA5", "UQCRFS1", "CYCS", "COX20", "COX7B", "PRDX1", "PRDX3", "ALOX5P", "S100A9", "ATP5MK", "ATP5F1C", "IL1B", "ABCD3")
   
#story3
# bold_genes <- c("TTBK1", "BRSK1", "CPLX2", "SLC17A7", "SHANK3", "ARC", "ELFN2", "PTPRS", "CD93", "SLC11A1", "ADORA1", "DVL1")
#

######### bold genes ###############
# gene_labels <- lapply(gene_order, function(g) {
#     if (g %in% bold_genes) {
#         bquote(bold(.(g)))
#     } else {
#         g
#     }
# })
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
        high = "#005a24",#"#008837",#"#AD6B2D",#"#B2182B",
        midpoint = 0,
        na.value = "grey20",
        name = "logFC"
    ) +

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

    
    ###################
    ## layer colors
    ###################

    scale_fill_manual(
        values = c(
            L3 = "#16FF32",
            L4 = "#FE00FA",
            #L5 = "#FEAF16",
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
        labels = gene_order,#gene_labels,#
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

    theme_minimal(base_size = 14) +

    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5,
            size = 14, color = "black"
        ), 
        axis.text.y = element_text(size = 14, colour = "black"),
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
        legend.title = element_text(face = "bold")
    ) +

    labs(x = "Genes", y = "Enriched Term")


############
## Save
###########
plot_file <- file.path(plot_dir, "lsim_tx_tl2.pdf")
ggsave(filename = plot_file, plot = p, width = 8, height = 6, dpi = 300)

plot_file <- file.path(plot_dir, "lsim_synaptic2.pdf")
ggsave(filename = plot_file, plot = p, width = 10, height = 10, dpi = 300)
