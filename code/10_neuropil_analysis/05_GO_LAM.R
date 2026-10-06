## GO for neuropil LAM results

library("SpatialExperiment")
library("SingleCellExperiment")
library("dplyr")
library("purrr")
library("clusterProfiler")
library("enrichplot")
library("org.Hs.eg.db")
library("ggplot2")
library("rrvgo")
library("here")
library("sessioninfo")

# set up directories
input_dir <- here("processed-data", "10_neuropil_analysis", "03_LA_with_covars")
data_dir <- here("processed-data", "10_neuropil_analysis", "05_GO_LAM")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "10_neuropil_analysis", "05_GO_LAM", "offset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

LAM_DE_results <- readRDS(here(input_dir, "tt_diagnosis_only.rds"))

entrez_search <- bitr(LAM_DE_results$gene_id,
                      fromType = "ENSEMBL",
                      toType = "ENTREZID",
                      OrgDb = "org.Hs.eg.db")

entrez_search |> count(ENSEMBL) |> count(n)

DE_entrez <- LAM_DE_results |>
    left_join(entrez_search, by = c("gene_id" = "ENSEMBL"), relationship = "many-to-many") |>
    filter(!is.na(ENTREZID)) |>
    mutate(
        DE_class = case_when(
            logFC > 0 & adj.P.Val < 0.05 ~ "up",
            logFC < 0 & adj.P.Val < 0.05 ~ "down",
            TRUE ~ "None"
        )
  )
#DE_entrez |> filter(DE_class != "None")

universe <- unique(DE_entrez$ENTREZID)
length(universe) #8152
head(universe)


ont_list <- c("CC","BP","MF")
names(ont_list) <- ont_list

go_result <- map(ont_list, ~compareCluster(
    ENTREZID ~ DE_class,
    data = DE_entrez |> filter(DE_class != "None"),
    OrgDb = org.Hs.eg.db,
    fun = enrichGO,
    universe = universe,
    ont = .x, ##ALL,CC,BP,MF
    pAdjustMethod = "BH",
    pvalueCutoff = 1,#0.05,
    qvalueCutoff = 1, #0.05,
    readable = TRUE
))


saveRDS(go_result, file = here(data_dir, "GO_result_LAM_full.rds"))

# go_result is a list of compareClusterResult objects
go_result_filtered <- map(go_result, function(x) {
  df <- as.data.frame(x) |> filter(p.adjust < 0.05)

  # Recreate compareClusterResult with filtered df
  # dotplot() works only on compareClusterResult
  # Use enrichplot::dotplot() on filtered data by subsetting original object
  x@compareClusterResult <- df
  x
})

#### dot plots ####
pdf(file = here(plot_dir,"neu_LAM_GO_dotplot_filtered.pdf"), width = 7, height = 10)

walk2(go_result_filtered, names(go_result_filtered), function(x, ont) {
  if(nrow(x@compareClusterResult) > 0) {
    print(
      dotplot(x,
              x = "DE_class",
              showCategory = 10,
              label_format = 50) +
        ggtitle(paste("GO Enrichment:", ont)) +
        theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5))
    )
  }
})

dev.off()


#### Treemaps ###########
library("rrvgo")  # for treemap plotting
# PDF to save all treemaps
pdf(file = here(plot_dir, "neu_LAM_GO_treemap_filtered.pdf"), width = 12, height = 10)
# names(go_result_filtered)
# [1] "CC" "BP" "MF"
for(ont in names(go_result_filtered)) {
    go_subset <- go_result_filtered[[ont]]@compareClusterResult
    if (nrow(go_subset) > 0) {
        simMatrix <- calculateSimMatrix(go_subset$ID,
            orgdb = "org.Hs.eg.db",
            ont = ont,
            method = "Rel")

        scores <- -log10(go_subset$qvalue)
        names(scores) <- go_subset$ID

        reducedTerms <- reduceSimMatrix(
            simMatrix,
            scores = scores,
            threshold = 0.7,
            orgdb = "org.Hs.eg.db"
        )

        # Only attempt plot if reducedTerms has content
        if (!is.null(reducedTerms) && nrow(reducedTerms) > 0) {
            treemapPlot(reducedTerms, title=paste("Ontology:", ont))
        } else {
            message(paste("No terms to plot for ontology:", ont))
        }
    }
}

dev.off()

message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
