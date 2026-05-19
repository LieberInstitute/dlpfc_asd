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

LSIM_unique_DEGs <- LSIM_unique_DEGs |>
    mutate(cluster_short = sub("~.*", "", cluster))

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
            grepl("L5a", Cluster_short) ~ "L5a_unique"
        ),
        Regulation = ifelse(grepl("_up", Cluster_short), "up", "down")
    )

GO_all <- bind_rows(GO_LA_filt, GO_all_LSIM_filt, GO_unique_LSIM_filt)
#check
GO_all <- GO_all |>
    mutate(Dataset = case_when(
        grepl("L3", Dataset) ~ "L3",
        grepl("L4", Dataset) ~ "L4",
        grepl("L5a", Dataset) ~ "L5a",
        Dataset == "LA" ~ "LA",
        TRUE ~ Dataset
    ))
GO_all_expanded <- GO_all |>
    separate_rows(geneID, sep = "/") |>
    mutate(gene_name = geneID)

plot_df <- GO_all_expanded |>
  left_join(
    DEG_all,
    by = c("gene_name", "Dataset")
  )
plot_df <- plot_df |>
    mutate(Regulation = Regulation.y) |>
    select(-Regulation.x, -Regulation.y) #(x is up and down)
plot_df <- plot_df |> distinct(ID, gene_name, Dataset, .keep_all = TRUE)

selected_GO <- c(
    "GO:0016591",
    #"GO:0000428",
    "GO:0005669",
    "GO:0016251",
    "GO:0140223",
    "GO:1902554"
   # "GO:0001710"
)

plot_df <- plot_df |> filter(ID %in% selected_GO)

# Optional: shorten GO labels
go_labels <- plot_df |>
    distinct(ID, Description) |>
    mutate(GO_short = paste0("GO", row_number()))

plot_df <- plot_df |> left_join(go_labels, by = c("ID", "Description"))

plot_df <- plot_df |>
    group_by(ID) |>
    mutate(gene_name = factor(gene_name, levels = unique(gene_name))) |>
    ungroup()


p <- ggplot(plot_df,
            aes(
              x = GO_short,
              y = gene_name,
              fill = logFC,
              size = -log10(adj.P.Val)
            )) +

  geom_point(shape = 21, color = "black") +

  facet_grid(
    Regulation ~ Dataset,
    scales = "free_y",
    space = "free_y"
  ) +

  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "logFC"
  ) +

  scale_size_continuous(
    name = "-log10(adj.P.Val)"
  ) +

  theme_bw() +

  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_blank(),
    panel.grid.major = element_line(color = "grey90"),
    legend.position = "bottom"
  ) +

  labs(
    x = "GO Terms",
    y = "Genes",
    caption = paste(unique(go_labels$GO_short),
                    unique(go_labels$Description),
                    collapse = "\n")
  )

##fix logFC scale for LSIM
plot_dir <- here("plots", "06_differential_expression", "15_figure3")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

plot_file <- file.path(plot_dir, "TF_custom_plot.pdf")
ggsave(filename = plot_file, plot = p, width = 20, height = 10, dpi = 300)


