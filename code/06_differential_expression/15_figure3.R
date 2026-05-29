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
## Full grid for borders 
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
## Position annotation above heatmap 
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

# Prepare plotting dataframe
GO_plot2 <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)

GO_plot2 <- GO_plot2 |> filter(ID %in% selected_GO2)

table(GO_plot2$Dataset, GO_plot2$ID)

## Define plotting layers
GO_plot2 <- GO_plot2 |>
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

GO_genes <- GO_plot2 |>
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

GO_genes_top <- GO_genes2 |>
    semi_join(
        top_genes,
        by = c("ID", "Description", "gene")
    ) |>
    filter(
        !is.na(Description),
        !is.na(gene)
    )

###########################
## create plotting matrix
#########################

heatmap_df <- expand_grid(
    ID = unique(GO_genes_top$ID),
    gene = unique(GO_genes_top$gene),
    Layer = layers
) |>
    left_join(
        GO_genes_top |>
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

go_order <- heatmap_df |> distinct(Description) |> pull(Description)

heatmap_df <- heatmap_df |>
    mutate(
        gene_factor = factor(gene, levels = gene_order),
        go_factor = factor(Description, levels = rev(go_order))
    )

######################
## Tile positioning
#####################

heatmap_df <- heatmap_df |>
    mutate(

        ## identify unique layers
        is_unique = grepl("_unique$", Layer),

        ## same fill color for unique/non-unique
        base_layer = case_when(
            str_detect(Layer, "^L3") ~ "L3",
            str_detect(Layer, "^L4") ~ "L4",
            str_detect(Layer, "^L5a") ~ "L5a"
        ),

        ## vertical stacking
        layer_offset = case_when(
            Layer == "L3" ~ 0.50,
            Layer == "L3_unique" ~ 0.30,

            Layer == "L4" ~ 0.10,
            Layer == "L4_unique" ~ -0.10,

            Layer == "L5a" ~ -0.30,
            Layer == "L5a_unique" ~ -0.50
        ),

        ## plot positions
        x = as.numeric(gene_factor),
        y = as.numeric(go_factor) + layer_offset,

        ## fill groups
        fill_group = ifelse(
            present,
            base_layer,
            "Absent"
        )
    )

######################
## Full border grid
####################

cell_df <- expand_grid(
    gene_factor = factor(
        gene_order,
        levels = gene_order
    ),

    go_factor = factor(
        rev(go_order),
        levels = rev(go_order)
    )
) |>
    mutate(
        x_cell = as.numeric(gene_factor),
        y_cell = as.numeric(go_factor)
    )

####################################
## Stripe overlay for unique layers
###################################

stripe_df <- heatmap_df |>
    filter(
        present,
        is_unique
    ) |>
    mutate(

        x1 = x - 0.40,
        x2 = x - 0.15,
        x3 = x + 0.10,

        x1end = x - 0.15,
        x2end = x + 0.10,
        x3end = x + 0.35,

        y1 = y - 0.12,
        y2 = y - 0.12,
        y3 = y - 0.12,

        y1end = y + 0.12,
        y2end = y + 0.12,
        y3end = y + 0.12
    )

###########################
## top annotation (logFC)
###########################

genes_used <- gene_order

logfc_df <- DEG_all |>
    filter(Dataset %in% layers, gene_name %in% genes_used) |>
    mutate(logFC = logFC / 100) |>
    select(gene_name, Dataset, logFC) |>
    distinct()

############################################################
## complete annotation grid
############################################################

logfc_df <- expand_grid(gene_name = genes_used, Dataset = layers) |>
    left_join(logfc_df, by = c("gene_name", "Dataset"))

############################################################
## Annotation positions
############################################################

n_go <- length(go_order)
gap <- 0.8

annotation_y <- c(
    L3 = n_go + gap + 2.4,
    #L3_unique = n_go + gap + 2.0,
    
    L4 = n_go + gap + 1.6,
    #L4_unique = n_go + gap + 1.2,

    L5a = n_go + gap + 0.8#,
    #L5a_unique = n_go + gap + 0.4
)

logfc_df <- logfc_df |>
    mutate(
        gene_factor = factor(gene_name, levels = genes_used),
        x = as.numeric(gene_factor),
        y = annotation_y[Dataset]
    )

annotation_border_df <- logfc_df |> distinct(x, y)

##############
## Plot
##############

p <- ggplot() +

    ## top annotation borders
    geom_tile(
        data = annotation_border_df,
        aes(x = x, y = y),
        width = 0.9,
        height = 0.32,
        fill = NA,
        color = "black",
        linewidth = 0.4
    ) +

    ## top annotation heatmap
    geom_tile(
        data = logfc_df,
        aes(x = x, y = y, fill = logFC),
        width = 0.9,
        height = 0.32,
        color = "black",
        linewidth = 0.4
    ) +

    ## logFC scale
    scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        na.value = "grey20",
        name = "logFC"
    ) +

    ggnewscale::new_scale_fill() +

    ## full outer border grid
    geom_tile(
        data = cell_df,
        aes(x = x_cell, y = y_cell),
        width = 1,
        height = 1,
        fill = NA,
        color = "black",
        linewidth = 0.4
    ) +

    ## stacked heatmap tiles
    geom_tile(
        data = heatmap_df,
        aes(x = x, y = y, fill = fill_group),
        width = 0.9,
        height = 0.18,
        color = "black",
        linewidth = 0.2
    ) +

    ## stripes for unique layers
    geom_segment(
        data = stripe_df,
        aes(x = x1, xend = x1end, y = y1, yend = y1end),
        inherit.aes = FALSE,
        linewidth = 0.35,
        color = "black"
    ) +

    geom_segment(
        data = stripe_df,
        aes(x = x2, xend = x2end, y = y2, yend = y2end),
        inherit.aes = FALSE,
        linewidth = 0.35,
        color = "black"
    ) +

    geom_segment(
        data = stripe_df,
        aes(x = x3, xend = x3end, y = y3, yend = y3end),
        inherit.aes = FALSE,
        linewidth = 0.35,
        color = "black"
    ) +

    ## layer colors
    scale_fill_manual(
        values = c(
            L3 = "#2ED9FF",
            L4 = "#E4E1E3",
            L5a = "#FEAF16",
            Absent = "grey50"
        ),
        name = "GO overlap"
    ) +

    ## axes
    scale_x_continuous(
        breaks = seq_along(gene_order),
        labels = gene_order,
        expand = c(0, 0)
    ) +

    scale_y_continuous(
        breaks = c(seq_along(go_order), annotation_y),
        labels = c(rev(go_order), names(annotation_y)),
        expand = c(0, 0)
    ) +

    coord_fixed(clip = "off") +
    
    ## theme
    theme_minimal(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
        legend.title = element_text(face = "bold")
    ) +

    labs(x = "Genes", y = "Enriched Term")

############
## Save
##########
plot_file <- file.path(plot_dir, "mito_heatmap_unique_layers2.pdf")
ggsave(filename = plot_file, plot = p, width = 16, height = 11, dpi = 300)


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


## Define plotting layers
GO_plot3 <- GO_plot3 |>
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

GO_genes_top <- GO_genes2 |>
    semi_join(
        top_genes,
        by = c("ID", "Description", "gene")
    ) |>
    filter(
        !is.na(Description),
        !is.na(gene)
    )

###########################
## create plotting matrix
#########################

heatmap_df <- expand_grid(
    ID = unique(GO_genes_top$ID),
    gene = unique(GO_genes_top$gene),
    Layer = layers
) |>
    left_join(
        GO_genes_top |>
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

go_order <- heatmap_df |> distinct(Description) |> pull(Description)

heatmap_df <- heatmap_df |>
    mutate(
        gene_factor = factor(gene, levels = gene_order),
        go_factor = factor(Description, levels = rev(go_order))
    )

######################
## Tile positioning
#####################

heatmap_df <- heatmap_df |>
    mutate(

        ## identify unique layers
        is_unique = grepl("_unique$", Layer),

        ## same fill color for unique/non-unique
        base_layer = case_when(
            str_detect(Layer, "^L3") ~ "L3",
            str_detect(Layer, "^L4") ~ "L4",
            str_detect(Layer, "^L5a") ~ "L5a"
        ),

        ## vertical stacking
        layer_offset = case_when(
            Layer == "L3" ~ 0.50,
            Layer == "L3_unique" ~ 0.30,

            Layer == "L4" ~ 0.10,
            Layer == "L4_unique" ~ -0.10,

            Layer == "L5a" ~ -0.30,
            Layer == "L5a_unique" ~ -0.50
        ),

        ## plot positions
        x = as.numeric(gene_factor),
        y = as.numeric(go_factor) + layer_offset,

        ## fill groups
        fill_group = ifelse(
            present,
            base_layer,
            "Absent"
        )
    )

######################
## Full border grid
####################

cell_df <- expand_grid(
    gene_factor = factor(
        gene_order,
        levels = gene_order
    ),

    go_factor = factor(
        rev(go_order),
        levels = rev(go_order)
    )
) |>
    mutate(
        x_cell = as.numeric(gene_factor),
        y_cell = as.numeric(go_factor)
    )

####################################
## Stripe overlay for unique layers
###################################

stripe_df <- heatmap_df |>
    filter(
        present,
        is_unique
    ) |>
    mutate(

        x1 = x - 0.40,
        x2 = x - 0.15,
        x3 = x + 0.10,

        x1end = x - 0.15,
        x2end = x + 0.10,
        x3end = x + 0.35,

        y1 = y - 0.12,
        y2 = y - 0.12,
        y3 = y - 0.12,

        y1end = y + 0.12,
        y2end = y + 0.12,
        y3end = y + 0.12
    )

###########################
## top annotation (logFC)
###########################

genes_used <- gene_order

logfc_df <- DEG_all |>
    filter(Dataset %in% layers, gene_name %in% genes_used) |>
    mutate(logFC = logFC / 100) |>
    select(gene_name, Dataset, logFC) |>
    distinct()

##############################
## complete annotation grid
##############################
logfc_df <- expand_grid(gene_name = genes_used, Dataset = layers) |>
    left_join(logfc_df, by = c("gene_name", "Dataset"))

#############################
## Annotation positions
#############################

n_go <- length(go_order)
gap <- 0.8

annotation_y <- c(
    L3 = n_go + gap + 2.4,
    #L3_unique = n_go + gap + 2.0,
    
    L4 = n_go + gap + 1.6,
    #L4_unique = n_go + gap + 1.2,

    L5a = n_go + gap + 0.8#,
    #L5a_unique = n_go + gap + 0.4
)

logfc_df <- logfc_df |>
    mutate(
        gene_factor = factor(gene_name, levels = genes_used),
        x = as.numeric(gene_factor),
        y = annotation_y[Dataset]
    )

annotation_border_df <- logfc_df |> distinct(x, y)

##############
## Plot
##############

p <- ggplot() +

    ## top annotation borders
    geom_tile(
        data = annotation_border_df,
        aes(x = x, y = y),
        width = 0.9,
        height = 0.32,
        fill = NA,
        color = "black",
        linewidth = 0.4
    ) +

    ## top annotation heatmap
    geom_tile(
        data = logfc_df,
        aes(x = x, y = y, fill = logFC),
        width = 0.9,
        height = 0.32,
        color = "black",
        linewidth = 0.4
    ) +

    ## logFC scale
    scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        na.value = "grey20",
        name = "logFC"
    ) +

    ggnewscale::new_scale_fill() +

    ## full outer border grid
    geom_tile(
        data = cell_df,
        aes(x = x_cell, y = y_cell),
        width = 1,
        height = 1,
        fill = NA,
        color = "gray20",
        linewidth = 0.3
    ) +

    ## stacked heatmap tiles
    geom_tile(
        data = heatmap_df,
        aes(x = x, y = y, fill = fill_group),
        width = 0.9,
        height = 0.18,
        color = "black",
        linewidth = 0.2
    ) +

    ## stripes for unique layers
    geom_segment(
        data = stripe_df,
        aes(x = x1, xend = x1end, y = y1, yend = y1end),
        inherit.aes = FALSE,
        linewidth = 0.35,
        color = "black"
    ) +

    geom_segment(
        data = stripe_df,
        aes(x = x2, xend = x2end, y = y2, yend = y2end),
        inherit.aes = FALSE,
        linewidth = 0.35,
        color = "black"
    ) +

    geom_segment(
        data = stripe_df,
        aes(x = x3, xend = x3end, y = y3, yend = y3end),
        inherit.aes = FALSE,
        linewidth = 0.35,
        color = "black"
    ) +

    ## layer colors
    scale_fill_manual(
        values = c(
            L3 = "#2ED9FF",
            L4 = "#E4E1E3",
            L5a = "#FEAF16",
            Absent = "grey50"
        ),
        name = "GO overlap"
    ) +

    ## axes
    scale_x_continuous(
        breaks = seq_along(gene_order),
        labels = gene_order,
        expand = c(0, 0)
    ) +

    scale_y_continuous(
        breaks = c(seq_along(go_order), annotation_y),
        labels = c(rev(go_order), names(annotation_y)),
        expand = c(0, 0)
    ) +

    coord_fixed(clip = "off") +
    
    ## theme
    theme_minimal(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 13),
        axis.title.x = element_text(size = 18, face = "bold"),
        axis.title.y = element_text(size = 18, face = "bold"),
        legend.title = element_text(face = "bold")
    ) +

    labs(x = "Genes", y = "Enriched Term")

############
## Save
##########
plot_file <- file.path(plot_dir, "synaptic_heatmap_unique_layers.pdf")
ggsave(filename = plot_file, plot = p, width = 16, height = 11, dpi = 300)





##########
##v2
#########
## outer box size
## width : height = 1 : 2
cell_width  <- 1.0
cell_height <- 2.0

## inner tile size
tile_width  <- 0.90
tile_height <- 0.22

## spacing between GO rows
## must be >= cell_height to avoid overlap
row_spacing <- 2#2.3

## border thickness
outer_border_lwd <- 0.2
tile_border_lwd  <- 0.1

############################################################
## Layer offsets
## fit neatly INSIDE the taller box
############################################################

layer_offsets <- c(
    L3          =  0.75,
    L3_unique   =  0.45,
    
    L4          =  0.15,
    L4_unique   = -0.15,
    
    L5a         = -0.45,
    L5a_unique  = -0.75
)

#############################
## top annoataion settings
############################
annotation_gap <- 1.0
annotation_height <- 0.35

#########################
## Heatmap positioning
#########################
heatmap_df <- heatmap_df |>
    mutate(
        ## unique layer flag
        is_unique = grepl("_unique$", Layer),
        
        ## same fill for unique/non-unique
        base_layer = case_when(
            str_detect(Layer, "^L3")  ~ "L3",
            str_detect(Layer, "^L4")  ~ "L4",
            str_detect(Layer, "^L5a") ~ "L5a"
        ),
        
        ## positions
        x = as.numeric(gene_factor),
        
        y_base = (seq_along(rev(go_order)) * row_spacing)[as.numeric(go_factor)],
        
        y = y_base + layer_offsets[Layer],
        
        ## fills
        fill_group = ifelse(present, base_layer, "Absent")
    )

#######################
## full outer grid
#######################

cell_df <- expand_grid(
    gene_factor = factor(gene_order, levels = gene_order),
    
    go_factor = factor(rev(go_order), levels = rev(go_order))
) |>
    mutate(x_cell = as.numeric(gene_factor),
        
        y_cell = (seq_along(rev(go_order)) * row_spacing)[as.numeric(go_factor)])

####################
## stripe overlay
####################
stripe_df <- heatmap_df |>
    filter(
        present,
        is_unique
    ) |>
    mutate(

        ## stripe coordinates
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

###############################
## top annoatation settings
##############################

n_go <- length(go_order)

top_y <- max(cell_df$y_cell)

annotation_y <- c(
    L3          = top_y + annotation_gap + 2.4,
    #L3_unique   = top_y + annotation_gap + 2.0,
    L4          = top_y + annotation_gap + 1.6,
   # L4_unique   = top_y + annotation_gap + 1.2,
    L5a         = top_y + annotation_gap + 0.8#,
    #L5a_unique  = top_y + annotation_gap + 0.4
)

#########################
## logFC positioning
########################

logfc_df <- logfc_df |>
    mutate(
        gene_factor = factor(
            gene_name,
            levels = genes_used
        ),

        x = as.numeric(gene_factor),

        y = annotation_y[Dataset]
    )

annotation_border_df <- logfc_df |>
    distinct(x, y)

##################
## plot
##################

p <- ggplot() +

    ## TOP annotation borders
    geom_tile(
        data = annotation_border_df,
        aes(x = x, y = y), 
        width = tile_width,
        height = annotation_height, 
        fill = NA,
        color = "black",
        linewidth = outer_border_lwd
    ) +

    ## TOP annotation heatmap
    geom_tile(
        data = logfc_df,
        aes(x = x, y = y, fill = logFC), 
        width = tile_width,
        height = annotation_height, 
        color = "black",
        linewidth = outer_border_lwd
    )+
 
    ## logFC scale
    scale_fill_gradient2(
        low = "#2166AC",
        mid = "white",
        high = "#B2182B",
        midpoint = 0,
        na.value = "grey20",
        name = "logFC"
    )+

    ggnewscale::new_scale_fill() +

    ## outer grid
    geom_tile(
        data = cell_df,
        aes(x = x_cell, y = y_cell),
        
        width = cell_width,
        height = cell_height,
        fill = NA,
        color = "black",
        linewidth = outer_border_lwd
    )+

    ## inner stacked tiles
    geom_tile(
        data = heatmap_df,
        aes(x = x, y = y, fill = fill_group),
        
        width = tile_width,
        height = tile_height,
        
        color = "black",
        
        linewidth = tile_border_lwd
    )+


    ## STRIPES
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
    )+
    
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
    )+
    
    ## colors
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
        guide = guide_legend(override.aes = list(linewidth = 1.2))
    )+
  
    ## x-axis
    scale_x_continuous(
        breaks = seq_along(gene_order),
        labels = gene_order,
        expand = c(0, 0)
    )+

    ## y axis
    scale_y_continuous(
        breaks = c(unique(cell_df$y_cell), annotation_y),
        labels = c(rev(go_order), names(annotation_y)),
        expand = c(0, 0)
    ) +

    ## fixed coordinats
    coord_fixed(ratio = 1, clip = "off")+

    ## theme
    theme_minimal(base_size = 14) +
    
    theme(
        panel.grid = element_blank(), 
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), 
        axis.text.y = element_text(size = 14), 
        axis.title.x = element_text(size = 18, face = "bold"), 
        axis.title.y = element_text(size = 18, face = "bold"), 
        legend.title = element_text(face = "bold")
    ) +
    
    labs(x = "Genes", y = "Enriched Term")
############
## Save
##########
plot_file <- file.path(plot_dir, "synaptic_heatmap_unique_layers3.pdf")
ggsave(filename = plot_file, plot = p, width = 14, height = 10, dpi = 300)
