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

input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "offset")
plot_dir <- here("plots", "06_differential_expression", "16_escher_spotplots", "offset", "LSIM")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "spe_ASD_offset"
))


message("Column names in spe:")
colnames(colData(spe))

ncol(spe)
ncol(spe)
 dim(spe) # 18019 66097

## add layer names
domain_to_layer <- c(
  "Sp09D09" = "Vasc",
  "Sp09D04" = "L1",
  "Sp09D03" = "L2",
  "Sp09D08" = "L3",
  "Sp09D07" = "L4",
  "Sp09D05" = "L5",
  "Sp09D02" = "L6",
  "Sp09D01" = "SWM",
  "Sp09D06" = "DWM"
)

spe$layer <- domain_to_layer[as.character(spe$BayesSpace_PCA_Harmony_k09)]

spe$layer <- factor(spe$layer,
levels = c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM", "DWM"))
levels(spe$layer)

## pseudobulked object
sce_pb <- readRDS(here(file.path(input_dir, "offset_summed_k09.rds"))) #already dropped spatial coords and images
dim(sce_pb)

table(sce_pb$layer)


domain_of_interest <- "L4"#dom #all DEGs from the domain # order MT ratio for plots
keep <- colData(sce_pb)$layer == domain_of_interest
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
    dplyr::select(sample_id, diagnosis, expr_chrM_ratio, row, col)


pd_ordered$global_col <- ifelse(
    pd_ordered$diagnosis == levels(pd_ordered$diagnosis)[1],
    pd_ordered$col,      # first diagnosis stays in columns 1 & 2
    pd_ordered$col + 2   # second diagnosis moves to columns 3 & 4
)

#table(pd_ordered$sample_id, pd_ordered$expr_chrM_ratio)

library("Polychrome")


domain_levels <- c("Vasc", "L1", "L2", "L3", "L4", "L5", "L6", "SWM","DWM")
 # spd_cols <- c("#FE00FA", "#1CFFCE", "#B00068", "#2ED9FF", "#E4E1E3", "#FEAF16", "#3283FE", "#90AD1C", "#F6222E", "#16FF32")
spd_cols <- c("grey70", "grey70", "grey70", "#16FF32", "#FE00FA", "#FEAF16", "grey70", "grey70", "grey70", "grey70")
names(spd_cols) <- domain_levels


gene_of_interest <- "SHANK3" #"CNTNAP2" # replace with DEGs

# Find the Ensembl ID 
gene_id <- which(rowData(sce_pb)$gene_name == gene_of_interest)

# # Extract expression for that gene
spe$gene_expr <- assays(spe)$logcounts[gene_id, ]
expr_range <- range(
    spe$gene_expr,
    na.rm = TRUE
)
expr_range

spe$mito_expr <- spe$expr_chrM

range(spe$mito_expr, na.rm = TRUE)
summary(spe$mito_expr)
# expr_limits <- quantile(
#     spe$gene_expr,
#     probs = c(0, 0.98),
#     na.rm = TRUE
# )
#####################
# Spot plot
library(scales)

spd_cols_light <- spd_cols#alpha(spd_cols, 0.5)
plots <- vector("list", length = nrow(pd_ordered))
names(plots) <- pd_ordered$sample_id

for (i in seq_len(nrow(pd_ordered))) {

  sid <- pd_ordered$sample_id[i]

  # subset ONE sample (spot-level!)
  spe_sub <- spe[, spe$sample_id == sid]
  spe_sub$SHANK3 <- ifelse(
    spe_sub$layer == c("L3","L4","L5"),
    spe_sub$gene_expr,
    NA
)

  plots[[sid]] <-
    make_escheR(spe_sub) |>
    # add_ground(var = "layer", colors = spd_cols, point_size = 0.7) |>
    # add_fill(var = "gene_expr", point_size = 0.5) +
       add_ground(
      var = "layer",
      colors = c(
          "Vasc" = "white",
          "L1" = "white",
          "L2" = "white",
          "L3" = "black",
          "L4" = "black",
          "L5" = "black",
          "L6" = "white",
          "SWM" = "white",
          "DWM" = "white"
      ),
      point_size = 0.8, stroke = 0.2
  ) |>
  add_fill(
      var = "SHANK3",
      point_size = 0.78
  )+
    ggtitle(paste0(
      sid,
      " | MitoRatio=",
      round(pd_ordered$expr_chrM_ratio[i], 3)
    )) +
      scale_fill_gradient(low = "lightsalmon", high = "firebrick4", na.value = "transparent", limits = expr_range)+#, oob = scales::squish)+
      scale_color_manual(values = spd_cols_light)+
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
    filename = file.path(plot_dir, paste0("SHANK3_escheR_spotplots-positve-association.pdf")),
    plot = p_all,
    width = 10,
    height = 16,
    units = "in",
    dpi = 300
)


##############
#### spotplots with mito ratio
# Spot plot
library(scales)
expr_range <- range(spe$expr_chrM_ratio, na.rm = TRUE ) 
expr_range
expr_limits <- c(0, #to explicitly show 0 on the scale
    quantile(spe$expr_chrM_ratio, probs = 0.98, na.rm = TRUE))
# quantile(spe$expr_chrM_ratio,
#     probs = c(0, 0.98),
#     na.rm = TRUE)
spd_cols_light <- spd_cols#alpha(spd_cols, 0.5)
plots <- vector("list", length = nrow(pd_ordered))
names(plots) <- pd_ordered$sample_id

for (i in seq_len(nrow(pd_ordered))) {

  sid <- pd_ordered$sample_id[i]

  # subset ONE sample (spot-level!)
  spe_sub <- spe[, spe$sample_id == sid]
  spe_sub$MitoRatio <- ifelse(
    spe_sub$layer == c("L3","L4","L5"),
    spe_sub$expr_chrM_ratio,
    NA
)

  plots[[sid]] <-
    make_escheR(spe_sub) |>
    # add_ground(var = "layer", colors = spd_cols, point_size = 0.7) |>
    # add_fill(var = "gene_expr", point_size = 0.5) +
       add_ground(
      var = "layer",
      colors = c(
          "Vasc" = "white",
          "L1" = "white",
          "L2" = "white",
          "L3" = "black",
          "L4" = "black",
          "L5" = "black",
          "L6" = "white",
          "SWM" = "white",
          "DWM" = "white"
      ),
      point_size = 0.8, stroke = 0.2
  ) |>
  add_fill(
      var = "MitoRatio",
      point_size = 0.78
  )+
    ggtitle(paste0(
      sid,
      " | MitoRatio=",
      round(pd_ordered$expr_chrM_ratio[i], 3)
    )) +
      scale_fill_gradient(low = "lightblue3", high = "navyblue", na.value = "transparent", limits = expr_limits, oob = scales::squish)+
      scale_color_manual(values = spd_cols_light)+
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
    filename = file.path(plot_dir, paste0("SHANK3_escheR_MitoRatio.pdf")),
    plot = p_all,
    width = 10,
    height = 16,
    units = "in",
    dpi = 300
)

###################
# ##boxplots
# spe_sub <- spe[, spe$sample_id == "Br8580"] #ASD #Br2371 NTC
# plot_df <- data.frame(
#     Layer = spe_sub$layer,
#     gene_expr = spe_sub$gene_expr
# ) |>
#     subset(Layer %in% c("L3","L4","L5a"))
# 
# p<-ggplot(plot_df,
#        aes(x = Layer,
#            y = gene_expr,
#            fill = Layer)) +
#     geom_boxplot(
#         na.rm = TRUE,
#         outlier.shape = NA
#     ) +
#     scale_fill_manual(
#         values = c(
#             L3 = "#2ED9FF",
#             L4 = "#E4E1E3",
#             L5a = "#FEAF16"
#         )
#     ) +
#     theme_bw() +
#     labs(
#         x = "Layer",
#         y = "SHANK3 expression"
#     ) + coord_cartesian(ylim = c(0, 3))+
#     theme(
#         axis.text.x = element_text(size = 18, color = "black"),
#         axis.text.y = element_text(size = 18, color = "black"),
#         axis.title.x = element_text(size = 18, face = "bold"),
#         axis.title.y = element_text(size = 20, face = "bold"),
#         legend.title = element_text(face = "bold")
#     )
# ggsave(
#     filename = file.path(plot_dir, paste0("SHANK3_LSIM_boxplots_Br8580.pdf")),
#     plot = p,
#     width = 5,
#     height = 5,
#     units = "in",
#     dpi = 300
# )
# ###############
# ##LAM######
# plot_dir <- here("plots", "06_differential_expression", "16_escher_spotplots", "post_drop", "LAM")
# if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
# 
# spd_cols <- c("grey70", "grey70", "grey70", "grey70", "grey70", "grey70", "grey70", "grey70", "grey70", "grey70")
# names(spd_cols) <- domain_levels
# gene_of_interest <- "PRODH" 
# 
# # Find the Ensembl ID 
# gene_id <- which(rowData(sce_pb)$gene_name == gene_of_interest)
# 
# # # Extract expression for that gene
# spe$gene_expr_lam <- assays(spe)$logcounts[gene_id, ]
# 
# # expr_limits <- quantile(
# #     spe$gene_expr_lam,
# #     probs = c(0, 1),
# #     na.rm = TRUE
# # )
# expr_range <- range(
#     spe$gene_expr_lam,
#     na.rm = TRUE
# )
# expr_range
# #####################
# # Spot plot
# library(scales)
# 
# spd_cols_light <- spd_cols#alpha(spd_cols, 0.5)
# plots <- vector("list", length = nrow(pd_ordered))
# names(plots) <- pd_ordered$sample_id
# 
# for (i in seq_len(nrow(pd_ordered))) {
# 
#   sid <- pd_ordered$sample_id[i]
# 
#   # subset ONE sample (spot-level!)
#   spe_sub <- spe[, spe$sample_id == sid]
# 
#   plots[[sid]] <-
#     make_escheR(spe_sub) |>
#     # add_ground(var = "layer", colors = spd_cols, point_size = 0.7) |>
#     # add_fill(var = "gene_expr", point_size = 0.5) +
#        add_ground(
#       var = "layer",
#       colors = c(
#           "Vasc" = "black",
#           "L1" = "black",
#           "L2" = "black",
#           "L3" = "black",
#           "L4" = "black",
#           "L5a" = "black",
#           "L5b" = "black",
#           "L6" = "black",
#           "SWM" = "black",
#           "DWM" = "black"
#       ),
#       point_size = 0.9, stroke = 0.2
#   ) |>
#   add_fill(
#       var = "gene_expr_lam",
#       point_size = 0.8
#   )+
#     ggtitle(paste0(
#       sid,
#       " | MitoRatio=",
#       round(pd_ordered$expr_chrM_ratio[i], 3)
#     )) +
#       scale_fill_gradient(low = "white", high = "firebrick4", na.value = "transparent", limits = expr_range)+
#       scale_color_manual(values = spd_cols_light)+
#       coord_fixed() +
#       theme(
#           plot.margin = margin(2, 2, 2, 2),
#           axis.title = element_blank(),
#           axis.text = element_blank(),
#           axis.ticks = element_blank()
#       )
# }
# 
# library("patchwork")
# 
# # Compute 4x4 grid order
# plots_grid <- vector("list", length = nrow(pd_ordered))
# for (i in seq_len(nrow(pd_ordered))) {
#   # row = row order, column = global_col
#   row_idx <- pd_ordered$row[i]
#   col_idx <- pd_ordered$global_col[i]
#   # patchwork arranges by vector order, so we convert row/col to a single index:
#   plots_grid[[(row_idx - 1) * 4 + col_idx]] <- plots[[ pd_ordered$sample_id[i] ]]
# }
# p_all <- wrap_plots(plots_grid, ncol = 4, nrow = 4, guides = "collect")
# # ensures correct aspect ratio
# 
# 
# ggsave(
#     filename = file.path(plot_dir, paste0("PRODH_escheR_spotplots-no-layers.pdf")),
#     plot = p_all,
#     width = 10,
#     height = 16,
#     units = "in",
#     dpi = 300
# )
