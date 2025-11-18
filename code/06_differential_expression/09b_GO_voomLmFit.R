library("SpatialExperiment")
library("SingleCellExperiment")
library("dplyr")
library("clusterProfiler")
library("enrichplot")
library("org.Hs.eg.db")
library("ggplot2")
library("rrvgo")
library("here")
library("sessioninfo")

# set up directories
input_dir <- here("processed-data", "06_differential_expression", "03d_voomLmFit","final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "09_GO","final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "09_GO_plots","final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

##compile rds files##
vlmf_fn <- list.files(here(input_dir),
                      full.names = TRUE, pattern = "i_.*.rds") #^i_.*\\.rds$
names(vlmf_fn) <- map_chr(vlmf_fn, ~gsub("voomLmFit.rds", "", basename(.x)))

## read data
vlmf_data <- map(vlmf_fn, readRDS)
vlmf_data <- list_transpose(vlmf_data)

names(vlmf_data)
head(vlmf_data[[1]][[1]])
str(vlmf_data)
# Number of domains/samples
n_domains <- length(vlmf_data$cluster)

# Create tibble per domain
vlmf_data_tb <- map(1:n_domains, function(i) {
    tibble(
        cluster = factor(gsub("_", "~", vlmf_data$cluster[[i]])),# factor without predefined levels
        gene_id = vlmf_data$gene_id[[i]],
        gene_name = vlmf_data$gene_name[[i]],
        gene_type = vlmf_data$gene_type[[i]],
        vlmf_logFC = vlmf_data$logFC[[i]],
        vlmf_AveExpr = vlmf_data$AveExpr[[i]],
        vlmf_t = vlmf_data$t[[i]],
        vlmf_P.Value = vlmf_data$P.Value[[i]],
        vlmf_adj.P.Val = vlmf_data$adj.P.Val[[i]],
        vlmf_B = vlmf_data$B[[i]]
    )
})

# Combine all domains into one big tibble
vlmf_data_tb_all <- bind_rows(vlmf_data_tb)
map(vlmf_data_tb, ~.x |> filter(vlmf_adj.P.Val < 0.05) |> count(cluster))
map(vlmf_data_tb, ~.x |> filter(vlmf_adj.P.Val < 0.05))

## make sure vlmf_data_tb is named
names(vlmf_data_tb) <- paste0("Domain", seq_along(vlmf_data_tb))  # domain names

#  summarize per cluster and domain
vlmf_model_summary <- map2_dfr(vlmf_data_tb, names(vlmf_data_tb),
                               ~.x |>
                                   mutate(mod = .y) |>
                                   group_by(cluster, mod) |>
                                   summarize(
                                     n_FDR05 = sum(vlmf_adj.P.Val < 0.05, na.rm = TRUE),
                                     nUP = sum(vlmf_adj.P.Val < 0.05 & vlmf_logFC > 0, na.rm = TRUE),
                                     nDown = sum(vlmf_adj.P.Val < 0.05 & vlmf_logFC < 0, na.rm = TRUE),
                                     .groups = "drop"
                                   )
)

saveRDS(vlmf_data_tb, file = here(data_dir,"i_vlmf_DGE_results.rds"))
write.csv(vlmf_model_summary, file = here(data_dir, "i_vlmf_DGE_summary.csv"), row.names = FALSE)





#### Reproducibility information ####
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()

