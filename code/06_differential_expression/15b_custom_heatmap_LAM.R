#Manisha Barse May 2026
#adapted from https://github.com/LieberInstitute/dlpfc_asd/blob/0bb4629f4079ae4c0394d768986fcc8c312a79fb/code/06_differential_expression/15_figure3.R#L1

##remove the top annotation bar; color the tiles with logFC values if DEG is present for a enriched term

library(SpatialExperiment)
library(readxl)
library(dplyr)
library(stringr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(here)

set.seed(123)
plot_dir <- here("plots", "06_differential_expression", "15b_custom_heatmap_LAM")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
data_dir_LAM_GO <- here("processed-data", "06_differential_expression", "09_GO","offset")

##read LAM DEGs
LAM_DEGs <- read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))

# 100 DEGs query vector
gene_query <- LAM_DEGs |> pull(gene_name)

# Load LAM clusterProfiler results
go_df <- read.csv(here(data_dir_LAM_GO, "GO_sig_terms_genes_LAM_05.csv"))
go_df$Description

# Filter overall metabolic and mitochondrial GO terms
# metabolic_mito_df <- go_df |>
#     filter(str_detect(Description,
#         regex("metabol|mitochon|respirat|oxidat|energy|respirat|lipid|glycoly|catabol|fatty acid|carnitine|citrate|peroxisom|atp|electron transport", ignore_case = TRUE)))
# # this gives 15 terms out of the 82 terms


mito_keywords <- c(
  # Core processes & bioenergetics
  "metabol", "catabol", "biosyn", "oxidat", "respirat", "mitochon", "energy", "atp",
  # Bioenergetic pathways
  "electron transport", "oxphos", "phosphoryl", "tca", "citrat", "krebs", "glycoly", "gluconeog",
  # Substrates, lipids, and organic acids
  "lipid", "fatty", "carnitine", "acid", "acyl", "acetyl", "keto", "pyruvate", "lactate", "succinate",
  # Substrate transport, coenzymes, and organelles
  "anion", "transport", "carrier", "coenzyme", "cofactor", "glutathion", "peroxisom",
  # Transcriptional regulators of metabolism
  "nuclear receptor", "ligand-modulated"
)

pattern <- paste(mito_keywords, collapse = "|")


################################################################################
## save results for the supplemental table
go_df_categorized <- go_df |>
    mutate(
        Functional_Category = if_else(
            str_detect(
                Description,
                regex(pattern, ignore_case = TRUE)
            ),
            "Metabolic/Mitochondrial",
            "Other"
        )
    )
library(writexl)

write_xlsx(
    go_df_categorized,
    here(data_dir_LAM_GO, "GO_all_LAM_filt_categorized.xlsx")
)
################################################################################

metabolic_mito_df <- go_df |>
  filter(str_detect(Description, regex(pattern, ignore_case = TRUE)))

# Molecular Function (MF) — 2 Terms
# 1. nuclear receptor activity
# 2. ligand-modulated transcription factor activity

# Biological Processes (24 Terms)

#> metabolic_mito_df$Cluster ##all downregulated


###############
## bargraph ##
##############
# 1. Tag terms as Metabolic/Mitochondrial vs Other
go_plot_df <- go_df |>
  mutate(Category = if_else(
    Description %in% metabolic_mito_df$Description,
    "Metabolic / Mitochondrial\n(26 Terms)",
    "Other GO Terms\n(56 Terms)"
  ))

# 2. Generate the bar plot
p <- ggplot(go_plot_df, aes(x = Category, fill = Category)) +
  geom_bar(width = 0.5, show.legend = FALSE) +
  geom_text(
    stat = "count",
    aes(label = after_stat(count)),
    vjust = -0.6,
    size = 5,
    fontface = "bold"
  ) +
  scale_fill_manual(values = c(
    "Metabolic / Mitochondrial\n(26 Terms)" = "#2b5c8f",
    "Other GO Terms\n(56 Terms)" = "#b0bec5"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    title = "GO Terms Overview: ASD vs NTC",
    subtitle = "Total Terms: 82",
    x = NULL,
    y = "Number of GO Terms"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major.x = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray30"),
    axis.text.x = element_text(face = "bold", size = 11)
  )

plot_file <- file.path(plot_dir, "metabolic_mito_bargraph.pdf")
ggsave(filename = plot_file, plot = p, width = 5, height = 5, dpi = 300)


### custom heatmap
# Exclude broad parent terms and generic transporters
drop_terms <- c(
  "small molecule",
  "xenobiotic",
  "tripeptide",
  "organic anion transport"
)

focused_mito_df <- metabolic_mito_df |>
  filter(!str_detect(Description, regex(paste(drop_terms, collapse = "|"), ignore_case = TRUE)))


# 3. Extract subset containing genes from your 100-gene list
metabolic_mito_gene_subset <- focused_mito_df |>
    rowwise() |>
    filter(any(unlist(str_split(genes, ",")) %in% gene_query)) |>
    ungroup()

metabolic_mito_gene_subset |> dplyr::select(ID, Description)
###filter LAM terms
# library(rrvgo)
# library(GOSemSim)
# library(org.Hs.eg.db)

# Unique GO terms
go_terms <- unique(metabolic_mito_gene_subset$ID)

# previous version: metabolic terms based of the semantic similarity
# Calculate semantic similarity
# sim_matrix <- calculateSimMatrix(
#     go_terms,
#     orgdb = "org.Hs.eg.db",
#     ont = "BP",
#     method = "Rel"
# )
# 
# # Use a score for selecting representative terms
# scores <- setNames(
#     metabolic_mito_gene_subset$Count,
#     metabolic_mito_gene_subset$ID
# )
# 
# # Keep one score per GO ID
# scores <- scores[!duplicated(names(scores))]
# 
# reduced_terms <- reduceSimMatrix(
#     sim_matrix,
#     scores = scores,
#     threshold = 0.1,
#     orgdb = "org.Hs.eg.db"
# )
# representative_terms <- reduced_terms |> filter(termDispensability == 0)

## manuscript version: based on the previous version
metabolic_mito_gene_subset |> dplyr::select(ID, Description)

preferred_GO <- c(
    "GO:0006631", # fatty acid metabolic process
    "GO:0009437", # carnitine metabolic process
    "GO:1901605", # alpha-amino acid metabolic process
    "GO:0046942", # carboxylic acid transport 
    "GO:0006575", # modified amino acid metabolic process
    "GO:0032787", # monocarboxylic acid metabolic process
    "GO:0016053", # organic acid biosynthetic process
    "GO:0006749", # glutathione metabolic process
    "GO:0071396", # cellular response to lipid
    "GO:0006790"  # sulfur compound metabolic process
)


representative_terms <- metabolic_mito_gene_subset |>
    dplyr::filter(ID %in% preferred_GO)

####################################
## extract GO -> gene relationships
###################################
# Filter original GO data to representative terms
GO_genes <- metabolic_mito_gene_subset |>
    filter(ID %in% representative_terms$ID) |>
    dplyr::select(ID, Description, genes) |>
    distinct() |>
    separate_rows(genes, sep = ",") |>
    rename(gene = genes)
# GO_genes <- metabolic_mito_gene_subset |>
#     select(ID, Description, genes) |>
#     distinct() |>
#     separate_rows(genes, sep = ",") |>
#     rename(gene = genes)

#############################
## add DEG logFC information
############################
GO_genes2 <- GO_genes |>
    left_join(
        LAM_DEGs |>
            dplyr::select(gene_name, logFC) |>
            distinct(),
        by = c("gene" = "gene_name")
    ) |>
    filter(!is.na(logFC)) ##we want DEGs at FDR=0.05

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
    gene = unique(GO_genes_plot$gene)
) |>
    left_join(
        GO_genes_plot |>
            mutate(present = TRUE) |>
            dplyr::select(
                ID,
                Description,
                gene,
                present
            ),
        by = c("ID", "gene")
    ) |>
    filter(!is.na(Description)) |>
    mutate(
        present = replace_na(present, FALSE)
    )

#####################
## factor ordering
####################
gene_order <- heatmap_df |> distinct(gene) |> pull(gene)
library("stringr")

go_labels <- metabolic_mito_gene_subset |>
    filter(ID %in% unique(GO_genes_plot$ID)) |>
    distinct(ID, Description) |>
    arrange(match(ID, preferred_GO)) |> ## match the order
    mutate(
        Description_wrapped = str_wrap(Description, width = 25)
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

logfc_df <- LAM_DEGs |>
    filter(gene_name %in% genes_used) |>
    mutate(logFC = logFC) |>
    dplyr::select(gene_name, logFC, adj.P.Val ) |>
    distinct()

#########################################
## complete annotation grid
##########################################

logfc_df <- expand_grid(gene_name = genes_used) |>
    left_join(logfc_df, by = c("gene_name")) |>
    mutate( DEG_sig = adj.P.Val < 0.05 )

#########################################
##sizing
########################################

## OUTER BOX SIZE
## width : height = 1 : 2
cell_width  <- 1.0
cell_height <- 1.5#2.0

## spacing between GO rows
## must be >= cell_height to avoid overlap
row_spacing <- 1.5#2#2.3

## BORDER THICKNESS
outer_border_lwd <- 0.4


################################
##  Heatmap positioning
################################

heatmap_df <- heatmap_df |>
    ###############
    ## join logfc
    ##############
    left_join(
        logfc_df |>
            dplyr::select(gene_name, logFC, DEG_sig),
        by = c("gene" = "gene_name")
    ) |>
    mutate(
        ###################
        ## positions
        ##################
        x = as.numeric(gene_factor),

        y = (
            seq_along(rev(go_order)) * row_spacing
        )[as.numeric(go_factor)],

        ## Color only genes that are present
        fill_value = ifelse(
            present,
            logFC,
            NA_real_
        )
    )

################################
## for full outer grid
## Complete gene × GO grid
################################

cell_df <- expand_grid(
    gene_factor = factor(gene_order, levels = gene_order),

    go_factor = factor(rev(go_order), levels = rev(go_order))
) |>
    mutate(
        x_cell = as.numeric(gene_factor),
        y_cell = (seq_along(rev(go_order)) * row_spacing)[as.numeric(go_factor)]
    ) |>
    left_join(
        heatmap_df |>
            dplyr::select(gene_factor, go_factor, present, logFC, DEG_sig),
        by = c("gene_factor", "go_factor")
    ) |>
    mutate(fill_value = ifelse(present, logFC, NA_real_))

##########################################
## Add color bar for two GO categories
##########################################
library(ggnewscale)

antioxidant_GO <- c(
    "GO:0071396", # cellular response to lipid
    "GO:0006749", # glutathione metabolic process
    "GO:0006790"  # sulfur compound metabolic process
)

theme_colors <- c(
    "Glutamate handling"  = "#003A79", # "#8064A2", 
    "Antioxidant defense" = "#D9A441"
)

row_annotation <- go_labels |>
    mutate(
        biological_theme = if_else(
            ID %in% antioxidant_GO,
            "Antioxidant defense",
            "Glutamate handling"
        ),
        biological_theme = factor(
            biological_theme,
            levels = names(theme_colors)
        ),
        go_factor = factor(
            Description_wrapped,
            levels = rev(go_order)
        ),
        y_cell = as.numeric(go_factor) * row_spacing,
        x_cell = 0.1
    )


# ##########################################
# ## HIGHLIGHT GENES FROM SCHEMATICS
# ##########################################
# library(ggtext)
# ##read the genes from neuropil if any overlap with genes_used
# neuropil_degs <- read.csv(here("processed-data", "10_neuropil_analysis", "03_LA_with_covars", "Dx_only_FDR0.05.csv"))
# 
# overlap_neuropil_LAM <- intersect(genes_used, neuropil_degs$gene_name)
# 
# mito/metabolic story
# bold_genes <- c( "EDNRB", "PAQR8")
#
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
gene_labels <- gene_order
p <- ggplot() +
    
    ################################
    ## Biological theme annotation
    ################################

    geom_tile(
        data = row_annotation,
        aes(
            x = x_cell,
            y = y_cell,
            fill = biological_theme
        ),
        width = 0.5,
        height = cell_height,
        color = "white",
        linewidth = 0.3
    ) +

    scale_fill_manual(
        values = theme_colors,
        name = "Biological theme",
        guide = guide_legend(order = 1)
    ) +

    ggnewscale::new_scale_fill() +

    #####################################
    ## entire cells colored by logFC
    #####################################

    geom_tile(
        data = cell_df,
        aes(
            x = x_cell,
            y = y_cell,
            fill = fill_value
        ),
        width = cell_width,
        height = cell_height,
        color = "black",
        linewidth = outer_border_lwd
    ) +

    ################################
    ## logFC color scale
    ################################

    scale_fill_gradient2(
        low = "#7B3294",
        mid = "white",
        high = "#005A24",
        midpoint = 0,
        na.value = "white",
        name = "logFC",
        guide = guide_colorbar(order = 2)
    ) +

    ##############
    ## X axis
    #############

    scale_x_continuous(
        breaks = seq_along(gene_order),
        labels = gene_labels,
        expand = c(0, 0)
    ) +

    #############
    ## Y axis
    #############

    scale_y_continuous(
        breaks = unique(cell_df$y_cell),
        labels = rev(go_order),
        limits = c(
            min(cell_df$y_cell) - cell_height / 2,
            max(cell_df$y_cell) + cell_height / 2
        ),
        expand = c(0, 0)
    ) +

    #######################
    ## fixed coordinates
    #######################

    coord_fixed(ratio = 1.5, clip = "off")+

    ##################
    ## theme
    #################

    theme_minimal(base_size = 18) +

    theme(
        panel.grid = element_blank(),

        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5,
            size = 18,
            colour = "black"
        ),

        axis.text.y = element_text(size = 18, colour = "black"),

        axis.title.x = element_text(size = 18, face = "bold"),

        axis.title.y = element_text(size = 18, face = "bold"),

        legend.title = element_text(face = "bold")
    ) +

    labs(x = "Genes", y = "Enriched Term")


############
## Save
##########
#manuscript version
plot_file <- file.path(plot_dir, "metabolic_story_category.pdf")
ggsave(filename = plot_file, plot = p, width = 10, height = 8, dpi = 300)


## previous version
plot_file <- file.path(plot_dir, "metabolic_story_short.pdf")
ggsave(filename = plot_file, plot = p, width = 10, height = 8, dpi = 300)
