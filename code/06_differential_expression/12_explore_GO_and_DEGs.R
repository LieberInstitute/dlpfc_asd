library("dplyr")
library("tidyr")
library("VennDiagram")
library("ggplot2")
library("here")

# load directories with  GO and DEGs csv
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
data_dir_GO <- here("processed-data", "06_differential_expression", "09_GO","test_probeset","redefine_models")

# read fdr 20% results
deg_model4 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model4_k12_fdr2.csv"), stringsAsFactors = FALSE)
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr2.csv"), stringsAsFactors = FALSE)
go_model4 <- read.csv(file = here(data_dir_GO, "filtered_model4_k12_GO_fdr2_q0.05.csv"), stringsAsFactors = FALSE)
go_model6 <- read.csv(file = here(data_dir_GO, "filtered_model6_k12_GO_fdr2_q0.05.csv"), stringsAsFactors = FALSE)

# After splitting
go_genes <- go_model6 |>
  separate_rows(geneID, sep = "/") |>
  pull(geneID) |> unique() |> trimws()

deg_genes <- unique(deg_model6$gene_name)

# Check how many genes from DEG are actually in GO
sum(deg_genes %in% go_genes) # model4: 232; model6: 312
length(deg_genes) # model4: 1237; model6: 1216





