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


# Function to annotate gene data
annotate_with_go <- function(deg_df, go_df) {
  # Separate GO entries into long format
  go_long <- go_df |>
    separate_rows(geneID, sep = "/") |>
    mutate(geneID = trimws(geneID)) |>
    rename(gene_name = geneID)
  #print(setdiff(deg_model4$gene_name, go_long$gene_name))

  # Filter DEGs to only those with GO info
  deg_with_go <- deg_df |>
      filter(gene_name %in% unique(go_long$gene_name))

  # For each gene, get list of ontologies and descriptions
  go_annot <- go_long |>
    group_by(gene_name) |>
    summarise(
      GO_ONT = paste(unique(ONTOLOGY), collapse = ";"),
      GO_DESC = paste(unique(Description), collapse = ";"),
      .groups = "drop"
    )

  # Join with DEG
  deg_annot <- deg_with_go |>
    left_join(go_annot, by = "gene_name")

  return(deg_annot)
}

deg4_annot <- annotate_with_go(deg_model4, go_model4)
deg6_annot <- annotate_with_go(deg_model6, go_model6)


# Add regulation labels
deg4_labeled <- deg4_annot|>select(gene_name, Regulation)|>rename(model4 = Regulation)
deg6_labeled <- deg6_annot|>select(gene_name, Regulation)|>rename(model6 = Regulation)

# Join to find overlapping genes and quadrant
deg_quadrants <- full_join(deg4_labeled, deg6_labeled, by = "gene_name") |> # creates NA where no regulation match
  mutate(
    model4 = ifelse(is.na(model4), "None", model4),
    model6 = ifelse(is.na(model6), "None", model6),
    category = paste0(model4, "-", model6)
  )
