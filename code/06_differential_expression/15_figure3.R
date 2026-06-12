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


