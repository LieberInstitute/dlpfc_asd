## Manisha Barse, January 2026
## script for spotplots for DEGs from voomLmFit using escheR

library("spatialLIBD")
library("HDF5Array")
library("SummarizedExperiment")
library("edgeR")
library("escheR")
library("ggplot2")
library("dplyr")
## utils
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
plot_dir <- here("plots", "06_differential_expression", "14_spotplots", "final_dataset", "voomLmFit")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))

## add lookup table
bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)

#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])
colData(spe)$SpD_11 <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe)$SpD_11))

## pseudobulked object
sce_pb <- readRDS(here(file.path(input_dir, "final_dataset_summed_k11.rds"))) #already dropped spatial coords and images
dim(sce_pb)

colData(sce_pb)$BayesSpace <- as.character(colData(sce_pb)$BayesSpace)
colData(sce_pb)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(sce_pb)$BayesSpace))
table(sce_pb$BayesSpace)


domain_of_interest <- "L3~Sp11D11"#dom #all DEGs from the domain # order MT ratio for plots
keep <- colData(sce_pb)$BayesSpace == domain_of_interest
pb_domain <- sce_pb[, keep]


pd <- colData(pb_domain) |> as.data.frame()
pd$age <- as.numeric(pd$age)
pd$diagnosis <- factor(pd$diagnosis, levels = c("Control", "Autism"))
pd$sample_id <- as.factor(pd$sample_id)

# Order samples within each diagnosis by expr_chrM_ratio (high -> low) in the domain of interest
pd_ordered <- pd |>
    group_by(diagnosis) |>
    arrange(desc(expr_chrM_ratio), .by_group = TRUE) |>
    mutate(row = rep(1:4, each = 2), col = rep(1:2, times = 4)) |>
    ungroup()

pd_ordered |>
    arrange(diagnosis, row, col) |>
    select(sample_id, diagnosis, expr_chrM_ratio, row, col)
# # A tibble: 16 × 5
#    sample_id diagnosis expr_chrM_ratio   row   col
#    <fct>     <fct>               <dbl> <int> <int>
#  1 Br8218    Control            0.131      1     1
#  2 Br6279    Control            0.113      1     2
#  3 Br2701    Control            0.101      2     1
#  4 Br1204    Control            0.0969     2     2
#  5 Br2371    Control            0.0729     3     1
#  6 Br6197    Control            0.0659     3     2
#  7 Br5572    Control            0.0612     4     1
#  8 Br5558    Control            0.0563     4     2
#  9 Br8007    Autism             0.103      1     1
# 10 Br2708    Autism             0.0849     1     2
# 11 Br8469    Autism             0.0796     2     1
# 12 Br8580    Autism             0.0792     2     2
# 13 Br2239    Autism             0.0686     3     1
# 14 Br5311    Autism             0.0618     3     2
# 15 Br5586    Autism             0.0469     4     1
# 16 Br8545    Autism             0.0446     4     2

pd_ordered$global_col <- ifelse(
    pd_ordered$diagnosis == levels(pd_ordered$diagnosis)[1],
    pd_ordered$col,      # first diagnosis stays in columns 1 & 2
    pd_ordered$col + 2   # second diagnosis moves to columns 3 & 4
)

#table(pd_ordered$sample_id, pd_ordered$expr_chrM_ratio)

library("Polychrome")

n_spd <- length(unique(sce_pb$BayesSpace))
spd_cols <- Polychrome::palette36.colors(n_spd)

levels_var <- levels(sce_pb$BayesSpace)
# Sort levels by numeric part (if last 2 characters encode numbers)
levels_var_sorted <- levels_var[order(as.numeric(substr(levels_var, nchar(levels_var)-1, nchar(levels_var))))]
names(spd_cols) <- levels_var_sorted

##########
gene_of_interest <- "SHANK3" #"CNTNAP2" # replace with DEGs

# Find the Ensembl ID 
gene_id <- which(rowData(sce_pb)$gene_name == gene_of_interest)

# # Extract expression for that gene
spe$gene_expr <- assays(spe)$logcounts[gene_id, ]


#####################
# Spot plot

plots <- vector("list", length = nrow(pd_ordered))
names(plots) <- pd_ordered$sample_id

for (i in seq_len(nrow(pd_ordered))) {

  sid <- pd_ordered$sample_id[i]

  # subset ONE sample (spot-level!)
  spe_sub <- spe[, spe$sample_id == sid]

  plots[[sid]] <-
    make_escheR(spe_sub) |>
    add_ground(var = "SpD_11", colors = spd_cols, point_size = 0.7) |>
    add_fill(var = "gene_expr", point_size = 0.5) +
    ggtitle(paste0(
      sid,
      " | chrM=",
      round(pd_ordered$expr_chrM_ratio[i], 3)
    )) +
      scale_fill_gradient(low = "white", high = "black")+
      scale_color_manual(values = spd_cols)+
      coord_fixed() +
      theme(
          plot.margin = margin(2, 2, 2, 2),
          axis.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()
      )
}

library("patchwork")

# Compute 4x4 grid order
plots_grid <- vector("list", length = nrow(pd_ordered))
for (i in seq_len(nrow(pd_ordered))) {
  # row = row order, column = global_col
  row_idx <- pd_ordered$row[i]
  col_idx <- pd_ordered$global_col[i]
  # patchwork arranges by vector order, so we convert row/col to a single index:
  plots_grid[[(row_idx - 1) * 4 + col_idx]] <- plots[[ pd_ordered$sample_id[i] ]]
}
p_all <- wrap_plots(plots_grid, ncol = 4, nrow = 4, guides = "collect")
# ensures correct aspect ratio


ggsave(
    filename = file.path(plot_dir, paste0("SHANK3_escheR_spotplots.pdf")),
    plot = p_all,
    width = 10,
    height = 16,
    units = "in",
    dpi = 300
)

#   
#   make_escheR(spe_sub) |>
#     add_ground(var = "BayesSpace", colors = spd_cols) |>
#     add_fill(var = "gene_expr") +
#     ggtitle(paste0(sample_id))
# })
