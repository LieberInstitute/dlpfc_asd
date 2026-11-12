## script for comparing different ASD datasets: Satterstrom, SFARI
## this script is making the Upset plot and the venn diagrams
library("spatialLIBD")
library("HDF5Array")
library("readxl")
library("UpSetR")
library("ggplot2")
library("grid")
library("dplyr")
library("tidyr")
library("tibble")
library("scran")
library("VennDiagram")
library("ggvenn")
library("here")
library("sessioninfo")

dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"
#if (!dir.exists(input_dir)) dir.create(input_dir, recursive = TRUE)
data_dir_DEGs <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "offset")
dir_lit <- here("processed-data","06_differential_expression", "literature_files")
# data_dir <- here("processed-data", "06_differential_expression", "13_lit_ASD_genes", "final_dataset")
# if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "13_lit_ASD_genes", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

## DLPFC ASD ##
# load asd data at k =11
# modeling_results_asd <- readRDS(
#     here(
#         "processed-data",
#         "04_spe_correct_cluster",
#         "final_dataset",
#         "07_model_pseudobulk",
#         "BayesSpace_PCA_Harmony",
#         "modeling_results-BayesSpace_PCA_Harmony_k11.rds"
#     ))
# # modeling_results_asd
# names(modeling_results_asd)
# # HumanPilot
# modeling_results <- fetch_data(type = "modeling_results")
# names(modeling_results)
# sig_genes_asd_k11 <- sig_genes_extract(
#     n = 100,
#     modeling_results = modeling_results_asd,
#     model_type = names(modeling_results)[2], ### use results from ASD dataset
#     reverse = FALSE,
#     sce_layer = fetch_data(type = "sce_layer")
# )
# head(sig_genes_asd_k11$gene)
# head(sig_genes_asd_k11$ensembl)
# write.csv(sig_genes_asd_k11,
#     here(data_dir_DEGs, "sig_genes_asd_k11.csv"),
#     row.names = FALSE)
# sig_DLPFC_ASD_k11<- list(sig_DLPFC_ASD_k11=sig_genes_asd_k11 |> pull(ensembl))
# sig_genes_asd_k11 |>dplyr::filter(test == "Sp11D07")|> dplyr::filter(gene == "SHANK3")
####################################
### DEGs from ASD k=11, FDR =0.0.05
####################################

vmf_layer3 <- read.csv(file = here(data_dir_DEGs, "DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
vmf_layer4 <- read.csv(file = here(data_dir_DEGs, "DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
vmf_layer5 <- read.csv(file = here(data_dir_DEGs, "DEG_L5_FDR0.05.csv"), stringsAsFactors = FALSE)
vmf_layer3$Regulation <- ifelse(vmf_layer3$logFC < 0, "Negative", "Positive")
vmf_layer4$Regulation <- ifelse(vmf_layer4$logFC < 0, "Negative", "Positive")
vmf_layer5$Regulation <- ifelse(vmf_layer5$logFC < 0, "Negative", "Positive")
## combine for supplemental table
combined_vmf <- rbind(vmf_layer3, vmf_layer4, vmf_layer5)

asd_deg_List_alt_reg <- list(
    L3_Up = vmf_layer3 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L3_Down = vmf_layer3 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L4_Up = vmf_layer4 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L4_Down = vmf_layer4 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L5_Up = vmf_layer5 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L5_Down = vmf_layer5 |> filter(Regulation == "Downregulated")|> pull(gene_id)
)

asd_deg_List_same_reg <- list(
    L3_Up = vmf_layer3 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L4_Up = vmf_layer4 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L5_Up = vmf_layer5 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L3_Down = vmf_layer3 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L4_Down = vmf_layer4 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L5_Down = vmf_layer5 |> filter(Regulation == "Downregulated")|> pull(gene_id)
)

asd_deg_List_upreg <- list(
    L3_Up = vmf_layer3 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L4_Up = vmf_layer4 |> filter(Regulation == "Upregulated")|> pull(gene_id),
    L5_Up = vmf_layer5 |> filter(Regulation == "Upregulated")|> pull(gene_id)
)
asd_deg_List_down_reg <- list(
    L3_Down = vmf_layer3 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L4_Down = vmf_layer4 |> filter(Regulation == "Downregulated")|> pull(gene_id),
    L5_Down = vmf_layer5 |> filter(Regulation == "Downregulated")|> pull(gene_id)
)
#not separated by reg
asd_deg_List_all <- list(
    L3_all = vmf_layer3 |> pull(gene_id),
    L4_all = vmf_layer4 |> pull(gene_id),
    L5_all = vmf_layer5 |> pull(gene_id)
)

###############
## LA DEGs ##
##############
data_dir_LA <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")

## LA DEGs has gene names
deg_model_LA <- read.csv(file = here(data_dir_LA,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)

LA_deg_List_all <- list(LA_all = deg_model_LA |> pull(gene_id))

## Adapted from https://github.com/LieberInstitute/spatialDLPFC/blob/53fcbf53ec3e03ac41083812695d62b678ea57e4/code/analysis/10_clinical_gene_set_enrichment/01_gene_sets_HumanPilot.R#L25-L74

##################################
## Satterstrom et al, Cell 2020 ##
##################################
asd_exome <- read_excel(file.path(dir_pilot, "/gene_sets/1-s2.0-S0092867419313984-mmc2.xlsx"),
    sheet = 2
)
asd_exome <- as.data.frame(asd_exome)
colnames(asd_exome)
## get ensembl IDs
asd_exome_geneList <- apply(
    asd_exome[
        ,
        c(
            "ASD53",
            "DDID49"
        )
    ], 2,
    function(x) {
        asd_exome$ensembl_gene_id[x == 1]
    }
)
names(asd_exome_geneList) <- gsub("_", ".", names(asd_exome_geneList))
names(asd_exome_geneList) <- paste0(
    "Gene_Satterstrom_",
    names(asd_exome_geneList)
)

# Combine all gene lists into one
all_Satterstrom_genes <- unique(unlist(asd_exome_geneList))

# Check the number of unique genes
length(all_Satterstrom_genes)

satterstrom_all_genes <- list(Satterstrom_all_genes = all_Satterstrom_genes)

###############
### SFARI #####
###############
#"SFARI-Gene_genes_01-14-2026release_03-06-2026export.csv"
asd_sfari <- read.csv(here(dir_lit, "SFARI-Gene_genes_03-14-2026release_03-19-2026export.csv"))
colnames(asd_sfari)
## get gene names
asd_sfari_geneList <- list(
    #Gene_SFARI_all = asd_sfari$ensembl.id#,
    Gene_SFARI_high = asd_sfari$ensembl.id[asd_sfari$gene.score < 3],
    Gene_SFARI_syndromic = asd_sfari$ensembl.id[asd_sfari$syndromic == 1]
)

# Combine all gene lists into one
all_SFARI_genes <- unique(unlist(asd_sfari_geneList))

# Check the number of unique genes
length(all_SFARI_genes) #1081 jan 2026

SFARI_all_genes <- list(SFARI_high_syndromic_genes = all_SFARI_genes)

######################
## psychENCODE DEGs ##
######################
psychENCODE = as.data.frame(read_excel(file.path(dir_pilot,"gene_sets/aat8127_Table_S1.xlsx"), sheet = "DGE"))

pe_geneList = with(
    psychENCODE,
    list(DE_PE_ASD.Up = ensembl_gene_id[ASD.t.value > 0 & ASD.fdr < 0.05],
        DE_PE_ASD.Down = ensembl_gene_id[ASD.t.value < 0 & ASD.fdr < 0.05]
        )
)
DE_psychENCODE_all_genes <- list(DE_psychENCODE_all_genes = unique(unlist(pe_geneList)))

#####################################################
## combined LSIM iDEGs with lit genes for supp table
####################################################
combined_vmf$SFARI <- combined_vmf$gene_id %in% SFARI_all_genes$SFARI_high_syndromic_genes
combined_vmf$DE_PE <- combined_vmf$gene_id %in% DE_psychENCODE_all_genes$DE_psychENCODE_all_genes

combined_vmf$LSIM_unique <- !combined_vmf$SFARI & !combined_vmf$DE_PE

head(combined_vmf)
combined_vmf <- combined_vmf |>
    select(
        -c(
            seqnames, start, end, width, strand, source, type, gene_version, 
            gene_type, gene_search
        )
    )
library(writexl)
file_path <- file.path(here("processed-data","06_differential_expression", "13_degs_literature_ASD_genes", "offset", "LSIM_iDEGs_lit_genes.xlsx"))
write_xlsx(combined_vmf, path = file_path)
####################
### TWAS ASD set ###
####################
## PE
# twas_asd <- as.data.frame(read_excel(
#     file.path(dir_pilot, "gene_sets/aat8127_Table_S4.xlsx"),
#     sheet = "ASD.TWAS"
# ))
# twas_asd$TWAS.FDR <- p.adjust(twas_asd$TWAS.P, "fdr")
# twas_asd_geneList = list(
#     TWAS_PE_ASD.Up = twas_asd$GeneID[twas_asd$TWAS.Z > 0 & twas_asd$TWAS.FDR < 0.05],
#     TWAS_PE_ASD.Down = twas_asd$GeneID[twas_asd$TWAS.Z < 0 & twas_asd$TWAS.FDR < 0.05]
# )
#
# TWAS_PE_ASD_all_genes <- list(TWAS_PE_ASD_all_genes = unique(unlist(twas_asd_geneList)))
#### UpSet plot #####
# deg_sets <- c(
#     asd_deg_List_down_reg,#asd_deg_List_same_reg, asd_deg_List_all, asd_deg_List_down_reg,asd_deg_List_upreg
#     lapply(asd_sfari_geneList, na.omit),
#     asd_exome_geneList,
#     lapply(pe_geneList, na.omit),
#     twas_asd_geneList
# )

##############
## neuropil ##
##############
neu_degs <- read.csv(here("processed-data", "10_neuropil_analysis", "03_LA_with_covars","Dx_only_FDR0.05.csv"))
neu_deg_List <- list(neuropil_LAM = neu_degs |> pull(gene_id))


deg_sets <- c(
    asd_deg_List_all,#asd_deg_List_all asd_deg_List_alt_reg asd_deg_List_same_reg, asd_deg_List_down_reg, asd_deg_List_down_reg,asd_deg_List_upreg
    LA_deg_List_all,
    neu_deg_List,
    lapply(SFARI_all_genes, na.omit),
   # satterstrom_all_genes,
    lapply(DE_psychENCODE_all_genes, na.omit)#,
    #TWAS_PE_ASD_all_genes
)
# Initialize an empty list to store problems
problems <- list()

# Loop through each gene set
for (nm in names(deg_sets)) {
    x <- deg_sets[[nm]]

    # Basic checks
    has_na <- any(is.na(x))
    has_empty <- any(x == "")
    is_not_vector <- !is.vector(x)
    has_attr <- length(attributes(x)) > 0
    is_duplicate <- length(unique(x)) < length(x)

    # Store if any issue is found
    if (has_na ||
            has_empty || is_not_vector || has_attr || is_duplicate) {
        problems[[nm]] <- list(
            has_na = has_na,
            has_empty = has_empty,
            is_not_vector = is_not_vector,
            has_attr = has_attr,
            is_duplicate = is_duplicate,
            original_length = length(x),
            unique_length = length(unique(x))
        )
    }
}

# View all problematic set names
names(problems) ## these are genes with NA
# [1] "Gene_SFARI_all"       "Gene_SFARI_high"      "Gene_SFARI_syndromic"
# [4] "DE_PE_ASD.Up"         "DE_PE_ASD.Down"

deg_sets_clean <- lapply(deg_sets, function(x) {
    x <- as.character(x)
    x <- x[!is.na(x) & x != ""]   # Remove NA and empty strings
    x <- unique(x)                # Keep unique genes
    attributes(x) <- NULL         # Drop leftover attributes
    x
})

#check if any NA still exists
any(sapply(deg_sets_clean, function(x) any(is.na(x)))) #FALSE

names(deg_sets_clean) <- c("LSIM L3", "LSIM L4","LSIM L5","LAM", "Neuropil_LAM", "SFARI", "DE_PE")
#### UpSet plot ####

set_colors <- c(
  "#009E73","#009E73", "#009E73", "#D62728", "blue", "grey50", "grey50" #"#D62728"#,
  # "#8C564B", "#E377C2",  ,"#F5C718"
)
# https://stackoverflow.com/questions/57153428/r-plot-color-combinations-that-are-colorblind-accessible
names(set_colors) <- names(deg_sets_clean)

highlight_sets <- list(
  "LSIM L3", "LSIM L4",#"LSIM L5",
  c("LSIM L3", "LSIM L4")#,
  #c("LSIM L4","LSIM L5"),
  #c("LSIM L3", "LSIM L5"),
  #c("LSIM L3", "LSIM L4","LSIM L5")
)
queries_list <- lapply(highlight_sets, function(x) {
  list(
    query = intersects,
    params = as.list(x),
    color = "#009E73",#"#56B4E9",
    active = TRUE
  )
})
#p <- file.path(plot_dir, "fig2_simplified_UpSet_vmf_ASD_DEGs_vs_lit_DEGs2.pdf")
p <- file.path(plot_dir, "UpSet_vmf_lam_neuropil_DEGs_vs_lit_genes.pdf")
pdf(p, width = 30, height = 18)
upset_data <- fromList(deg_sets_clean)
plot <- UpSetR::upset(
    upset_data,
    sets = rev(names(deg_sets_clean)),
    keep.order = TRUE,
    order.by = "freq",
    nintersects = 200,
    sets.bar.color = rev(set_colors),
    text.scale = 4.8,
    mb.ratio = c(0.5, 0.5),
    point.size = 10,
    line.size = 3,
    queries = queries_list,
    mainbar.y.label = "Intersection Size\n(All)"
)

# Make intersection numbers above bars black
plot$Main_bar$grobs[[6]]$children[[4]]$gp$col <- "black" #grob =graphical object
#this means going down the hierarchy: 
#"go inside the Main_bar graphic, find this particular grob and modify it."

# Make intersection-size y-axis numbers black
axis_text <- plot$Main_bar$grobs[[3]]$children$axis$grobs[[2]]$children[[1]]
axis_text$gp$col <- "black"
plot$Main_bar$grobs[[3]]$children$axis$grobs[[2]]$children[[1]] <- axis_text

# Make all text in Sizes black 
black_text <- function(g) {
    if (inherits(g, "text")) {
        g$gp$col <- "black"
        return(g)
    }
    
    if (inherits(g, "gtable")) {
        for (i in seq_along(g$grobs))
            g$grobs[[i]] <- black_text(g$grobs[[i]])
        return(g)
    }
    
    if (inherits(g, "gTree")) {
        for (i in seq_along(g$children))
            g$children[[i]] <- black_text(g$children[[i]])
        return(g)
    }
    
    g
}

plot$Sizes <- black_text(plot$Sizes) #(setsizes)
print(plot, newpage = FALSE)
dev.off()

pairwise_overlaps <- list(
    Neuropil_LAM_SFARI = intersect(
        deg_sets_clean$Neuropil_LAM,
        deg_sets_clean$SFARI
    ),
    Neuropil_LAM_DE_PE = intersect(
        deg_sets_clean$Neuropil_LAM,
        deg_sets_clean$DE_PE
    ),
    Neuropil_SFARI_DE_PE = intersect(
        deg_sets_clean$SFARI,
        deg_sets_clean$DE_PE
    )
)

# find_text_grobs <- function(g, path = "") {
#     out <- list()
# 
#     if (inherits(g, "text")) {
#         out[[path]] <- list(
#             label = g$label,
#             col = g$gp$col
#         )
#     }
# 
#     if (inherits(g, "gTree")) {
#         for (i in seq_along(g$children)) {
#             child_path <- paste0(path, "/", i)
#             out <- c(
#                 out,
#                 find_text_grobs(g$children[[i]], child_path)
#             )
#         }
#     }
# 
#     out
# }
#find_text_grobs(plot$Sizes)
#plot$Main_bar$grobs[[3]]$children$axis

upset_data <- fromList(deg_sets_clean)
table(upset_data[, c("LSIM L3", "LSIM L4", "LSIM L5")])

######################################################
### combined DEG and Literature genes table #########
######################################################
combined_vmf_df <- rbind(vmf_layer3, vmf_layer4, vmf_layer5)
combined_vmf_df <- combined_vmf_df |> select(cluster, gene_id, gene_name,logFC,
    AveExpr, t,	P.Value, adj.P.Val,	B, Regulation)
# length(unique(combined_vmf_df$gene_id)) ##2155
# length((combined_vmf_df$gene_id)) ##3200
##check for the presence of DEGs

combined_vmf_df$SFARI_high <- combined_vmf_df$gene_id %in% asd_sfari_geneList$Gene_SFARI_high
combined_vmf_df$SFARI_syndromic <- combined_vmf_df$gene_id %in% asd_sfari_geneList$Gene_SFARI_syndromic

# combined_vmf_df$Satterstrom_ASD53 <- combined_vmf_df$gene_id %in% asd_exome_geneList$Gene_Satterstrom_ASD53
# combined_vmf_df$Satterstrom_DDID49 <- combined_vmf_df$gene_id %in% asd_exome_geneList$Gene_Satterstrom_DDID49

combined_vmf_df$DE_psychENCODE_Up <- combined_vmf_df$gene_id %in% pe_geneList$DE_PE_ASD.Up
combined_vmf_df$DE_psychENCODE_Down <- combined_vmf_df$gene_id %in% pe_geneList$DE_PE_ASD.Down
# 
# combined_vmf_df$TWAS_PE_ASD_Up <- combined_vmf_df$gene_id %in% twas_asd_geneList$TWAS_PE_ASD.Up
# combined_vmf_df$TWAS_PE_ASD_Down <- combined_vmf_df$gene_id %in% twas_asd_geneList$TWAS_PE_ASD.Down

file_path <- file.path(here("processed-data","06_differential_expression", "13_degs_literature_ASD_genes", "offset", "ASD_vmf_DEGs_lit_genes.csv"))
write.csv(combined_vmf_df, file=file_path, row.names = FALSE)

# ##################### venn diagram ################

library("ggvenn")
## 4 way venn diagrams
DEG_SFARI_vmf_sets <- list(
    SFARI_high_syndromic = data.frame(SFARI_all_genes) |> pull(SFARI_high_syndromic_genes)|>na.omit(),
    L3 = vmf_layer3 |> pull(gene_id),
    L4= vmf_layer4 |> pull(gene_id),
    L5 = vmf_layer5 |> pull(gene_id)
)

p <- ggvenn(
    DEG_SFARI_vmf_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 5,
    stroke_size = 0.5,
    set_name_size = 5,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(100, 50, 100, 100),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "venn_SFARI_vmf_fdr0.05.png")
ggsave(filename = plot_file, plot = p, width = 8, height = 8, dpi = 300)

#deg_sets_clean_5 <- deg_sets_clean[!names(deg_sets_clean) %in% c("TWAS_PE_ASD_all_genes", "Satterstrom_all_genes")]
deg_sets_clean_5 <- c(deg_sets_clean[!names(deg_sets_clean) %in% c("LSIM L3","LSIM L4","LSIM L4")],
                    combined_ASD_DEGS = list(unique(unlist(deg_sets_clean[c("LSIM L3","LSIM L4","LSIM L5")]))))

library("venn")
plot_file <- file.path(plot_dir, "venn_combined_DEGs_vmf_fdr0.05.pdf")
pdf(plot_file, width = 10, height = 10)
venn(
    deg_sets_clean_5, zcolor = "style", counts  = TRUE, box = FALSE, ellipse =TRUE ##ellipse not useful>7
)
dev.off()

library("ggVennDiagram")
# plot_file <- file.path(plot_dir, "venn_all_lit_vmf_fdr0.05.pdf")
# pdf(plot_file, width = 8, height = 8)
# ggVennDiagram(
#   deg_sets_clean,
#   label = "count",
#   label_size = 2.5,
#   label_geom = "text",
#   show_intersect = FALSE,
#   set_color = "black",
#     nintersects = 100,
#   edge_size = 0.6,
#   force_upset = FALSE
# ) +
#   # scale_fill_gradient(
#   #   low  = "#F7FBFF",
#   #   high = "#6BAED6",
#   #   aesthetics = "fill"
#   # ) +
#   theme_void() +
#   theme(
#     legend.position = "none"
#   )
#
# dev.off()

# intersections_with_LA <- lapply(
#     DEG_iLA_vmf_sets[names(DEG_iLA_vmf_sets) != "LA_interaction"], function(x)
#         intersect(DEG_iLA_vmf_sets$LA_interaction, x)
# )
#
# LA_no_inter_degs <- read.csv(file = here(LA_data_dir_DEGs,"no_interaction_chrM_slope_FDR0.05.csv"), stringsAsFactors = FALSE)
# DEG_LA_vmf_sets <- list(
#     LA_no_interaction = LA_no_inter_degs |> pull(gene_name),
#     L3_Sp11D11 = vmf_layer3 |> pull(gene_name),
#     L4_Sp11D02 = vmf_layer4 |> pull(gene_name),
#     L54_Sp11D07 = vmf_layer54 |> pull(gene_name)
# )
#
# p <- ggvenn(
#     DEG_LA_vmf_sets,
#     fill_alpha = 0.3, # default is 0.5
#     text_size = 4,
#     stroke_size = 0.5,
#     set_name_size = 4,
#     show_percentage = FALSE
# )+
#     coord_cartesian(clip = 'off') +
#     theme_void() +
#     theme(
#         plot.margin = margin(50, 50, 50, 50),
#         legend.position = "none",
#         panel.background = element_rect(fill = "white", color = NA),
#         plot.background = element_rect(fill = "white", color = NA)
#     )
# plot_file <- file.path(plot_dir, "deg_no_inter_LA_vmf_fdr0.05.png")
# ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)
# LA_no_interaction <- lapply(
#     DEG_LA_vmf_sets[names(DEG_LA_vmf_sets) != "LA_no_interaction"], function(x)
#         intersect(DEG_LA_vmf_sets$LA_no_interaction, x)
# )
#
#######################
#### venn diagrams ###
#######################
DEG_LSIM_sets <- list(
    LSIM = combined_vmf |> pull(gene_id)|> unique(),
    SFARI = data.frame(SFARI_all_genes) |> pull(SFARI_high_syndromic_genes)|>na.omit(),
    DE_PE = data.frame(DE_psychENCODE_all_genes) |> pull(DE_psychENCODE_all_genes)|>na.omit()
)

p <- ggvenn(
    DEG_LSIM_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 5,
    stroke_size = 0.5,
    set_name_size = 5,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "LSIM_Lit.pdf")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)



LA_data_dir_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
LA_dx_only_degs <- read.csv(file = here(LA_data_dir_DEGs,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)

LA_dx_only_degs$SFARI <- LA_dx_only_degs$gene_id %in% SFARI_all_genes$SFARI_high_syndromic_genes
LA_dx_only_degs$DE_PE <- LA_dx_only_degs$gene_id %in% DE_psychENCODE_all_genes$DE_psychENCODE_all_genes

#LA_dx_only_degs$LSIM_unique <- !LA_dx_only_degs$SFARI & !LA_dx_only_degs$DE_PE

head(LA_dx_only_degs)
file_path <- file.path(here("processed-data","06_differential_expression", "13_degs_literature_ASD_genes", "offset", "LAM_DEGs_lit_genes.xlsx"))
write_xlsx(LA_dx_only_degs, path = file_path)

#######################
#### venn diagrams ###
#######################
DEG_LA_vmf_sets <- list(
    LAM = LA_dx_only_degs |> pull(gene_name),
    LSIM_L3 = vmf_layer3 |> pull(gene_name),
    LSIM_L4 = vmf_layer4 |> pull(gene_name),
    LSIM_L5 = vmf_layer5 |> pull(gene_name)
)

p <- ggvenn(
    DEG_LA_vmf_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 5,
    stroke_size = 0.5,
    set_name_size = 5,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "deg_dx_only_LA_vmf_fdr0.05.pdf")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)
LA_dx_only <- lapply(
    DEG_LA_vmf_sets[names(DEG_LA_vmf_sets) != "LAM"], function(x)
        intersect(DEG_LA_vmf_sets$LAM, x)
)

# > LA_dx_only
# $LSIM_L3
# [1] "HNRNPK"
# 
# $LSIM_L4
# [1] "ZNF727" "HNRNPK"
# 
# $LSIM_L5
# character(0)

DEG_LA_sets <- list(
    LAM = LA_dx_only_degs |> pull(gene_id),
    SFARI = data.frame(SFARI_all_genes) |> pull(SFARI_high_syndromic_genes)|>na.omit(),
    #Satterstrom_all = data.frame(satterstrom_all_genes) |> pull(Satterstrom_all_genes),
    DE_PE = data.frame(DE_psychENCODE_all_genes) |> pull(DE_psychENCODE_all_genes)|>na.omit()
    #TWAS_PE_ASD_all= data.frame(TWAS_PE_ASD_all_genes) |> pull(TWAS_PE_ASD_all_genes)

)

p <- ggvenn(
    DEG_LA_sets,
    fill_alpha = 0.3, # default is 0.5
    text_size = 5,
    stroke_size = 0.5,
    set_name_size = 5,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "deg_dx_only_LA_Lit.pdf")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)

LA_dx_only <- lapply(
    DEG_LA_sets[names(DEG_LA_sets) != "LAM"], function(x)
        intersect(DEG_LA_sets$LAM, x)
)

id_to_name <- setNames(LA_dx_only_degs$gene_name, LA_dx_only_degs$gene_id)

LA_dx_only_names <- lapply(LA_dx_only, function(x) id_to_name[x])
# > LA_dx_only_names
# $SFARI
# ENSG00000157423 ENSG00000134184 ENSG00000100033 ENSG00000183098 ENSG00000188321 
#         "HYDIN"         "GSTM1"         "PRODH"          "GPC6"        "ZNF559" 
# ENSG00000169439 ENSG00000197977 ENSG00000165119 
#          "SDC2"        "ELOVL2"        "HNRNPK" 
# 
# $DE_PE
# ENSG00000135299 ENSG00000153446 ENSG00000181085 ENSG00000169439 ENSG00000114790 
#        "ANKRD6"      "C16orf89"        "MAPK15"          "SDC2"      "ARHGEF26" 
# ENSG00000131941 ENSG00000064655 
#         "RHPN2"          "EYA2" 

# vmf_unique <- combined_vmf |> dplyr::filter(SFARI == FALSE, DE_PE == FALSE)
# write.csv(vmf_unique, here("processed-data", "06_differential_expression","09_GO", "offset", "unique_dataset_DEGs_by_cluster.csv"))

LSIM_unique_DEGs = read.csv(here("processed-data", "06_differential_expression","09_GO", "offset", "unique_dataset_DEGs_by_cluster.csv"))
LSIM_unique_all <- unique(LSIM_unique_DEGs$gene_id)
DEG_LA_unique <- list(
    LAM = LA_dx_only_degs |> pull(gene_id),
    LSIM_unique = LSIM_unique_all
)

p <- ggvenn(
    DEG_LA_unique,
    fill_alpha = 0.3, # default is 0.5
    text_size = 8,
    stroke_size = 0.5,
    set_name_size = 8,
    show_percentage = FALSE
)+
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
        plot.margin = margin(50, 50, 50, 50),
        legend.position = "none",
        panel.background = element_rect(fill = "white", color = NA),
        plot.background = element_rect(fill = "white", color = NA)
    )
plot_file <- file.path(plot_dir, "LAM_LSIM_unique.pdf")
ggsave(filename = plot_file, plot = p, width = 8, height = 6, dpi = 300)
# only 1 gene "ZNF727"

# DEG_LA_sets <- list(
#     LA_interaction = LA_interaction_degs |> pull(gene_name),
#     LA_no_interaction = LA_no_inter_degs |> pull(gene_name),
#     LA_dx_only = LA_dx_only_degs |> pull(gene_name)
# )
#
#
# p <- ggvenn(
#     DEG_LA_sets,
#     fill_alpha = 0.3, # default is 0.5
#     text_size = 4,
#     stroke_size = 0.5,
#     set_name_size = 4,
#     show_percentage = FALSE
# )+
#     coord_cartesian(clip = 'off') +
#     theme_void() +
#     theme(
#         plot.margin = margin(50, 50, 50, 50),
#         legend.position = "none",
#         panel.background = element_rect(fill = "white", color = NA),
#         plot.background = element_rect(fill = "white", color = NA)
#     )
# plot_file <- file.path(plot_dir, "deg_LA_models_fdr0.05.png")
# ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)
#
#
# ################
# ### UpSet with LA results
# ##################
# degs_LA_sets <- list(
#     LA_interaction = LA_interaction_degs |> pull(gene_id),
#     LA_no_interaction = LA_no_inter_degs |> pull(gene_id),
#     LA_dx_only = LA_dx_only_degs |> pull(gene_id)
# )
#
# degs_LA_sets_clean <- lapply(degs_LA_sets, function(x) {
#   x <- as.character(x)
#   x <- x[!is.na(x) & x != ""]
#   x <- unique(x)
#   attributes(x) <- NULL
#   x
# })
#
# ##Append to data_sets_clean
# deg_sets_clean <- c(deg_sets_clean, degs_LA_sets_clean)
# #### UpSet plot ####
# p <- file.path(plot_dir, "UpSet_vmf_ASD_DEGs_vs_lit_DEGs_sig_genes_LA_degs.pdf")
# pdf(p, width = 15, height = 15)
# upset_data <- fromList(deg_sets_clean)
# upset(
#     upset_data,
#     sets = rev(names(deg_sets_clean)), #reverse to get desired order #names(deg_sets)
#     keep.order = T,
#     order.by = "freq",
#     nintersects = 100,
# )
# dev.off()
