library("dplyr")
library("tidyr")
library("VennDiagram")
library("ggvenn")
library("ggplot2")
library("here")

# load directories with  GO and DEGs csv
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
data_dir_GO <- here("processed-data", "06_differential_expression", "09_GO","test_probeset","redefine_models")
plot_dir <- here("plots", "06_differential_expression", "12_explore_GO_and_DEGs")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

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

# # Join to find overlapping genes and quadrant
# deg_quadrants <- full_join(deg4_labeled, deg6_labeled, by = "gene_name") |> # creates NA where no regulation match
#   mutate(
#     model4 = ifelse(is.na(model4), "None", model4),
#     model6 = ifelse(is.na(model6), "None", model6),
#     category = paste0(model4, "-", model6)
#   )

# Create 4-way venn diagram
gene_sets <- list(
  Model4_Up = deg4_annot |> filter(Regulation == "Upregulated") |> pull(gene_name),
  Model4_Down = deg4_annot |> filter(Regulation == "Downregulated") |> pull(gene_name),
  Model6_Up = deg6_annot |> filter(Regulation == "Upregulated") |> pull(gene_name),
  Model6_Down = deg6_annot |> filter(Regulation == "Downregulated") |> pull(gene_name)
)

intersect_up4_down6 <- intersect(gene_sets$Model4_Up, gene_sets$Model6_Down)
intersect_up6_down4 <- intersect(gene_sets$Model6_Up, gene_sets$Model4_Down)

cat("Genes Up in Model4 and Down in Model6:\n")
print(intersect_up4_down6) #155
cat("Genes Up in Model6 and Down in Model4:\n")
print(intersect_up6_down4) #54

# https://cran.r-project.org/web/packages/ggvenn/readme/README.html
# default colors are light red, light blue, light green, light orange
p <- ggvenn(
  gene_sets,
  fill_alpha = 0.3, # default is 0.5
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
plot_file <- file.path(plot_dir, "gene_sets_4way_venn_light.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)


# Create 4-way venn diagram for all DEGs
DEG_gene_sets <- list(
  Model4_Up = deg_model4 |> filter(Regulation == "Upregulated") |> pull(gene_name),
  Model4_Down = deg_model4 |> filter(Regulation == "Downregulated") |> pull(gene_name),
  Model6_Up = deg_model6 |> filter(Regulation == "Upregulated") |> pull(gene_name),
  Model6_Down = deg_model6 |> filter(Regulation == "Downregulated") |> pull(gene_name)
)

p <- ggvenn(
  DEG_gene_sets,
  fill_alpha = 0.3, # default is 0.5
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
plot_file <- file.path(plot_dir, "deg_gene_sets_4way_venn_fdr2.png")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)


