## March 2026, Manisha Barse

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

data_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir_LA <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")
plot_dir <- here("plots", "06_differential_expression", "14_volcano_plots", "post_drop")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

LA_model<- readRDS(here(data_dir_LA, "tt_diagnosis_only.rds"))

## LA DEGs has gene names
deg_model_LA <- read.csv(file = here(data_dir_LA,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)
LA_DEGs <- deg_model_LA$gene_name
SFARI_gene <- c("HYDIN", "GSTM1", "GPC6", "HNRNPK", "SLC17A7", "PRODH", "ELOVL2", "SDC2", "ZNF559")

volcano_df <- LA_model |>
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    marker_type = case_when(
      gene_name %in% LA_DEGs ~ "LA DEGs",
      #gene_name %in% SFARI_gene ~ "SFARI_high_syndromic",
      TRUE ~ "Other"
    )
  )

label_df <- volcano_df |> filter(gene_name %in% SFARI_gene)

p <- ggplot(volcano_df, aes(x = logFC, y = neg_log10_p)) +

  # Plot background genes first
  geom_point(
    data = subset(volcano_df, marker_type == "Other"),
    color = "grey40",
    alpha = 0.5
  ) +

  # Plot marker genes on top
  geom_point(
    data = subset(volcano_df, marker_type != "Other"),
    aes(color = marker_type),
    #size = 2
  ) +

  geom_text_repel(
    data = label_df,#subset(volcano_df, marker_type != "Other"),
    aes(label = gene_name),
    size = 3,
      max.overlaps = Inf# allow all labels
  ) +

  scale_color_manual(values = c(
    "LA DEGs" = "maroon3"
  )) +

  geom_vline(xintercept = 0, linetype = "dashed") +

  theme_bw() +

  xlab("logFC") +
  ylab("-log10(adj.P.Val)")


plot_file <- file.path(plot_dir, "LA_volcano.pdf")
ggsave(filename = plot_file, plot = p, width = 5, height = 5, dpi = 300)

#############
# layer 5a
#############
deg_model_vmf_5a <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L5a.rds"))
DEGs_vmf_5a <- read.csv(file = here(data_dir_vmf,"DEG_L5a_FDR0.05.csv"), stringsAsFactors = FALSE)

SFARI_gene <- c("SHANK1", "SHANK3", "CNOT3", "PTEN", "FOXG1")
volcano_df <- deg_model_vmf_5a |>
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    marker_type = case_when(
      gene_name %in% DEGs_vmf_5a$gene_name ~ "L5a DEGs",
      TRUE ~ "Other"
    ),
    logFC_plot = logFC * 0.01
          #sign(logFC) * log10(abs(logFC) + 1),  # compress extremes #pmax(pmin(logFC, 10), -10)
  )

label_df <- volcano_df |> filter(gene_name %in% SFARI_gene)

p <- ggplot(volcano_df, aes(x = logFC_plot, y = neg_log10_p)) +

  # Plot background genes first
  geom_point(
    data = subset(volcano_df, marker_type == "Other"),
    color = "grey40",
    alpha = 0.5
  ) +

  # Plot marker genes on top
  geom_point(
    data = subset(volcano_df, marker_type != "Other"),
    aes(color = marker_type),
    #size = 2
  ) +

  geom_text_repel(
    data = label_df,#subset(volcano_df, marker_type != "Other"),
    aes(label = gene_name),
    size = 3,
      max.overlaps = Inf# allow all labels
  ) +

  scale_color_manual(values = c(
    "L5a DEGs" = "maroon3"
  )) +

  geom_vline(xintercept = 0, linetype = "dashed") +

  theme_bw() +

  xlab(expression("Interaction Effect: " * Delta ~ log[2]*FC ~ "per 1% increase in MitoRatio")) +
  ylab("-log10(adj.P.Val)")
p <-p+ theme(
    panel.background = element_rect(fill = "#FFC78A"),
    plot.background  = element_rect(fill = "white")
)


plot_file <- file.path(plot_dir, "L5a_volcano2.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)


#############
##layer 4
#############
deg_model_vmf_4 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L4.rds"))
DEGs_vmf_4 <- read.csv(file = here(data_dir_vmf,"DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
deg_model_vmf_4 |>
  filter(-log10(adj.P.Val) > 1.8) |>
  select(gene_name)
SFARI_gene <- c("SHANK1", "SHANK3", "CNTNAP2", "FOXG1", "SIN3A")
volcano_df <- deg_model_vmf_4 |>
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    marker_type = case_when(
      gene_name %in% DEGs_vmf_4$gene_name ~ "L4 DEGs",
      TRUE ~ "Other"
    )
  )
label_df <- volcano_df |> filter(gene_name %in% SFARI_gene)
p <- ggplot(volcano_df, aes(x = logFC*0.01, y = neg_log10_p)) +

  # Plot background genes first
  geom_point(
    data = subset(volcano_df, marker_type == "Other"),
    color = "grey40",
    alpha = 0.5
  ) +

  # Plot marker genes on top
  geom_point(
    data = subset(volcano_df, marker_type != "Other"),
    aes(color = marker_type),
    #size = 2
  ) +

  geom_text_repel(
    data = label_df, #subset(volcano_df, marker_type != "Other"),
    aes(label = gene_name),
    size = 3,
      max.overlaps = Inf# allow all labels
  ) +

  scale_color_manual(values = c(
    "L4 DEGs" = "maroon3"
  )) +

  geom_vline(xintercept = 0, linetype = "dashed") +

  theme_bw() +

  xlab(expression("Interaction Effect: " * Delta ~ log[2]*FC ~ "per 1% increase in MitoRatio")) +
  ylab("-log10(adj.P.Val)")
p <-p+ theme(
    panel.background = element_rect(fill = "#E4E1E3"),
    plot.background  = element_rect(fill = "white")
)


plot_file <- file.path(plot_dir, "L4_volcano2.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)

##layer 3
deg_model_vmf_3 <- readRDS(file = here(data_dir_vmf,"i_voomLmFit_L3.rds"))
DEGs_vmf_3 <- read.csv(file = here(data_dir_vmf,"DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
deg_model_vmf_3 |>
  filter(-log10(adj.P.Val) > 1.8) |>
  select(gene_name)
SFARI_gene <- c("SHANK3", "SHANK1", "KCNB1", "CUX2", "HNRNPK", "CAMK2A")
volcano_df <- deg_model_vmf_3 |>
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    marker_type = case_when(
      gene_name %in% DEGs_vmf_3$gene_name ~ "L3 DEGs",
      TRUE ~ "Other"
    )
  )

label_df <- volcano_df |> filter(gene_name %in% SFARI_gene)
p <- ggplot(volcano_df, aes(x = logFC*0.01, y = neg_log10_p)) +

  # Plot background genes first
  geom_point(
    data = subset(volcano_df, marker_type == "Other"),
    color = "grey40",
    alpha = 0.5
  ) +

  # Plot marker genes on top
  geom_point(
    data = subset(volcano_df, marker_type != "Other"),
    aes(color = marker_type),
    #size = 2
  ) +

  geom_text_repel(
    data = label_df, #subset(volcano_df, marker_type != "Other"),
    aes(label = gene_name),
    size = 3,
      max.overlaps = Inf# allow all labels
  ) +

  scale_color_manual(values = c(
    "L3 DEGs" = "maroon3"
  )) +

  geom_vline(xintercept = 0, linetype = "dashed") +

  theme_bw() +

  xlab(expression("Interaction Effect: " * Delta ~ log[2]*FC ~ "per 1% increase in MitoRatio")) +
  ylab("-log10(adj.P.Val)")
p <-p+ theme(
    panel.background = element_rect(fill = "#91E4FF"),
    plot.background  = element_rect(fill = "white")
)


plot_file <- file.path(plot_dir, "L3_volcano2.pdf")
ggsave(filename = plot_file, plot = p, width = 7, height = 6, dpi = 300)
