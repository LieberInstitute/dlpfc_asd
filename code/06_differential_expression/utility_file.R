##### k11
k_nice =11
data_file <- file.path(input_dir, paste0("final_dataset_summed_k", k_nice, ".rds"))
data <- readRDS(data_file)



de_results_1 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age + RIN, "diagnosisAutism:expr_chrM_ratio", "voom") ## 0.05,0.1,0.2 : L3,4,5/4 and L5(0.1, 0.2)
de_results_1_2 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age + RIN, "diagnosisAutism:expr_chrM_ratio", "edgeR")#0.2 : L5/4, L5
# de_results_2 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age + pmi, "diagnosisAutism:expr_chrM_ratio", "voom")#L3, 4,5
de_results_2 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age + RIN +sample_processing, "diagnosisAutism:expr_chrM_ratio", "voom")#0.2 : L5/4
de_results_2_2 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + nspots + age + RIN +sample_processing, "diagnosisAutism:expr_chrM_ratio", "edgeR")#0
de_results_3 <- run_pseudoBulkDGE(data, ~ diagnosis + expr_chrM_ratio + nspots + age + RIN, "diagnosisAutism", "edgeR")#0
de_results_3_2 <- run_pseudoBulkDGE(data, ~ diagnosis + expr_chrM_ratio + nspots + age + RIN, "diagnosisAutism", "voom")#0
de_results_4 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + sample_processing + nspots + age, "diagnosisAutism:expr_chrM_ratio", "edgeR")#0
de_results_4_2 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + sample_processing + nspots + age, "diagnosisAutism:expr_chrM_ratio", "voom")
# de_results_6 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + sum_umi + age, "diagnosisAutism:expr_chrM_ratio", "edgeR")#0
# de_results_6 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + sum_umi + age, "diagnosisAutism:expr_chrM_ratio", "voom")#0
# de_results_7 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio + sample_processing + sum_umi + age, "diagnosisAutism:expr_chrM_ratio", "edgeR")#0
# de_results_8 <- run_pseudoBulkDGE(data, ~ diagnosis * expr_chrM_ratio, "diagnosisAutism:expr_chrM_ratio", "edgeR")#0

# is.de <- decideTestsPerLabel(de_results_2,threshold = 0.2)
# summarizeTestsPerLabel(is.de)

thresholds <- c(0.05, 0.1, 0.2)
library(tidyverse)
summary_tbl <- map_dfr(thresholds, ~ {
    res <- decideTestsPerLabel(de_results_3_2, threshold = .x)
    sum_tbl <- summarizeTestsPerLabel(res)
    sum_tbl |>
        as_tibble(rownames = "label") |>
        mutate(threshold = .x)
})

summary_tbl <- summary_tbl |> relocate(threshold, .before = label)

print(summary_tbl, n = Inf)


save_filtered_results <- function(results, model_name, output_dir, adj_p_cutoff = 0.1) {
  filtered_list <- list()

  for (domain in names(results)) {
    filtered_genes <- as.data.frame(results[[domain]]) |>
      filter(!is.na(adj.P.Val), !is.na(logFC), adj.P.Val < adj_p_cutoff) |>
      mutate(Regulation = ifelse(
        logFC > 0, "Upregulated",
        ifelse(logFC < 0, "Downregulated", "NoChange")
      )) |>
      mutate(Regulation = as.character(Regulation)) |>  # 🔹 enforce character
      select(gene_name, adj.P.Val, logFC, Regulation, gene_id, AveExpr)

    # ensure it's still a data frame even if empty
    filtered_list[[domain]] <- as.data.frame(filtered_genes)
  }

  combined_results <- bind_rows(filtered_list, .id = "BayesSpace_Domain")

  write.csv(
    combined_results,
    file = file.path(output_dir, paste0("voom_combined_", model_name, "_fdr1.csv")),
    row.names = FALSE
  )

  return(combined_results)
}

save_filtered_results(de_results_1, "model1",data_dir)

## combine voomLMFit
combine_all_degs <- function(data_dir, fdr = 0.1) {
  # find all FDR-specific CSVs
    files <- list.files(data_dir, pattern = paste0("FDR", fdr, "\\.csv$"), full.names = TRUE)
    if (length(files) == 0) {
        message("No DEG files found for FDR ", fdr)
        return(invisible(NULL))
  }

    # read and combine all cluster CSVs
    combined <- dplyr::bind_rows(lapply(files, read.csv))

    # ensure Regulation column exists (if not already in files)
    if (!"Regulation" %in% names(combined)) {
        combined <- combined |>
            dplyr::mutate(
                Regulation = dplyr::case_when(
                    logFC > 0 ~ "Upregulated",
                    logFC < 0 ~ "Downregulated",
                    TRUE ~ "NoChange")
                )
    }

    # select relevant columns (and drop others)
    combined <- combined |>
        select(cluster, gene_name, adj.P.Val, logFC, Regulation, gene_id, AveExpr)
    combined <- rename(combined, BayesSpace_Domain = cluster) # rename colum
    # save combined file
    out_path <- file.path(data_dir, sprintf("DEG_combined_FDR%s.csv", fdr))
    write.csv(combined, out_path, row.names = FALSE)
    message("voomLMFit Combined file saved: ", out_path)

    return(combined)
}

combined_deg_0.1 <- combine_all_degs(data_dir, fdr = 0.1)


voom <- read.csv(file.path(here("processed-data", "06_differential_expression", "03_pseudoBulkDGE", "final_dataset", "voom_combined_model1_fdr1.csv")))
voomlm <- read.csv(file.path(here("processed-data", "06_differential_expression", "03d_voomLmFit", "final_dataset", "DEG_combined_FDR0.1.csv")))
plot_dir <- here("plots", "06_differential_expression", "03d_voomLmFit", "final_dataset")

library(tidyverse)
library(ggvenn)
voom$BayesSpace_Domain <- gsub("/", "_", voom$BayesSpace_Domain)

# create up/down lists for both
deg_sets_all <- list(
  voom_Up = voom |> filter(Regulation == "Upregulated") |> pull(gene_name),
  voom_Down = voom |> filter(Regulation == "Downregulated") |> pull(gene_name),
  voomLMFit_Up = voomlm |> filter(Regulation == "Upregulated") |> pull(gene_name),
  voomLMFit_Down = voomlm |> filter(Regulation == "Downregulated") |> pull(gene_name)
)

# plot venn diagram
p_all <- ggvenn(
  deg_sets_all,
  fill_alpha = 0.3,
  text_size = 4,
  stroke_size = 0.5,
  set_name_size = 4,
  show_percentage = FALSE
) +
  coord_cartesian(clip = 'off') +
  theme_void() +
  theme(
    plot.margin = margin(50, 100, 100, 50),
    legend.position = "none",
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave(
  filename = file.path(plot_dir, "voom_vs_voomLmFit_AllUpDown.pdf"),
  plot = p_all, width = 6, height = 6, dpi = 300
)


# unique BayesSpace domains
domains <- intersect(unique(voom$BayesSpace_Domain), unique(voomlm$BayesSpace_Domain))

for (dom in domains) {
  deg_sets_dom <- list(
    voom_Up = voom |> filter(BayesSpace_Domain == dom, Regulation == "Upregulated") |> pull(gene_name),
    voom_Down = voom |> filter(BayesSpace_Domain == dom, Regulation == "Downregulated") |> pull(gene_name),
    voomLMFit_Up = voomlm |> filter(BayesSpace_Domain == dom, Regulation == "Upregulated") |> pull(gene_name),
    voomLMFit_Down = voomlm |> filter(BayesSpace_Domain == dom, Regulation == "Downregulated") |> pull(gene_name)
  )

  p_dom <- ggvenn(
    deg_sets_dom,
    fill_alpha = 0.3,
    text_size = 4,
    stroke_size = 0.5,
    set_name_size = 4,
    show_percentage = FALSE
  ) +
    ggtitle(paste("Domain:", dom)) +
    coord_cartesian(clip = 'off') +
    theme_void() +
    theme(
      plot.margin = margin(50, 100, 100, 50),
      legend.position = "none",
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    )

  ggsave(
    filename = file.path(plot_dir, paste0("voom_vs_voomLmFit_", dom, "_UpDown.pdf")),
    plot = p_dom, width = 6, height = 6, dpi = 300
  )
}

### NOTE: round covar incorrect- WM L1
