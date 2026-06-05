## GO for neuropil LSIM results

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
input_dir <- here("processed-data", "10_neuropil_analysis", "postdrop")
data_dir <- here("processed-data", "10_neuropil_analysis", "04_GO_LSIM")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "10_neuropil_analysis", "04_GO_LSIM")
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
#str(vlmf_data)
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
# library(writexl)
# write_xlsx(vlmf_data_tb_all, path = here(data_dir, "i_vlmf_DGE_results_all.xlsx"))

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
# 
# # A tibble: 7 × 5
#   cluster mod     n_FDR05   nUP nDown
#   <fct>   <chr>     <int> <int> <int>
# 1 L1      Domain1       0     0     0
# 2 L2      Domain2      37    28     9
# 3 L3      Domain3       0     0     0
# 4 L4      Domain4       0     0     0
# 5 L5a     Domain5       0     0     0
# 6 L5b     Domain6       0     0     0
# 7 L6      Domain7       0     0     0


DE_data <- bind_rows(vlmf_data_tb)
DE_data |> count(cluster)
head(DE_data)

cluster_levels <- levels(DE_data$cluster)
DE_data <- DE_data |>
    mutate(cluster = factor(cluster, levels = cluster_levels))

DE_data |> count(cluster)
DE_data |> filter(vlmf_adj.P.Val < 0.05) |> count(cluster)

entrez_search <- bitr(DE_data$gene_id,
                      fromType = "ENSEMBL",
                      toType = "ENTREZID",
                      OrgDb = "org.Hs.eg.db")

entrez_search |> count(ENSEMBL) |> count(n)

DE_entrez <- DE_data |>
    left_join(entrez_search, by = c("gene_id" = "ENSEMBL"), relationship = "many-to-many") |>
    filter(!is.na(ENTREZID)) |>
    mutate(
        DE_class = case_when(
            vlmf_logFC > 0 & vlmf_adj.P.Val < 0.05 ~ "up",
            vlmf_logFC < 0 & vlmf_adj.P.Val < 0.05 ~ "down",
            TRUE ~ "None"
        ),
        DE_class_cluster = paste0(gsub("\\.", "-", cluster), "_", DE_class)
  )
DE_entrez |> count(cluster)
DE_entrez |> filter(DE_class != "None") |> count(DE_class_cluster)

universe <- unique(DE_entrez$ENTREZID)
length(universe) #10269
head(universe) #[1] "5455"   "6002"   "11007"  "140710" "2752"   "54776" 
DE_entrez |>
    filter(DE_class != "None") |>
    count(DE_class_cluster)

# # A tibble: 2 × 2
#   DE_class_cluster     n
#   <chr>            <int>
# 1 L2_down              9
# 2 L2_up               28

ont_list <- c("CC","BP","MF")
names(ont_list) <- ont_list

go_result <- map(ont_list, ~compareCluster(
    ENTREZID ~ DE_class_cluster,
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

saveRDS(go_result, file = here(data_dir, "GO_result_LSIM_full.rds"))


# go_result is a list of compareClusterResult objects
go_result_filtered <- map(go_result, function(x) {
  df <- as.data.frame(x) |> filter(p.adjust < 0.05)

  # Recreate compareClusterResult with filtered df
  # dotplot() works only on compareClusterResult
  # Use enrichplot::dotplot() on filtered data by subsetting original object
  x@compareClusterResult <- df
  x
})


#saveRDS(go_result, file = here(data_dir, "GO_result_LSIM.rds"))


# ---------------------------------------
# extract DEG list per GO term
# ---------------------------------------
extract_go_genes <- function(res, ontology) {

    res <- res |>
        filter(p.adjust < 0.05)

    if (nrow(res) == 0) {
        return(
            tibble(
                ID = character(),
                Ontology = character(),
                Description = character(),
                genes = character(),
                clusters = character(),
                n_genes = integer()
            )
        )
    }

    res |>
        separate_rows(geneID, sep = "/") |>
        group_by(ID, Description) |>
        summarise(
            genes = paste(unique(geneID), collapse = ","),
            clusters = paste(unique(DE_class_cluster), collapse = ","),
            n_genes = n_distinct(geneID),
            .groups = "drop"
        ) |>
        mutate(Ontology = ontology) |>
        dplyr::select(ID, Ontology, Description, genes, clusters, n_genes)
}

# ---------------------------------------
# loop for BP / CC / MF
# ---------------------------------------
ont_list <- c("BP", "CC", "MF")

go_genes_all <- map_dfr(
    ont_list,
    ~ extract_go_genes(
        go_result[[.x]]@compareClusterResult,
        ontology = .x
    )
)

write_csv(
    go_genes_all,
    here(data_dir, "GO_sig_terms_genes_all.csv")
)

# ---------------------------------------
# extract DEG list per GO term
# ---------------------------------------
extract_go_genes <- function(res, ontology) {

    res <- res |>
        filter(p.adjust < 0.05)

    if (nrow(res) == 0) {
        return(
            tibble(
                ID = character(),
                Ontology = character(),
                Description = character(),
                genes = character(),
                clusters = character(),
                n_genes = integer()
            )
        )
    }

    res |>
        separate_rows(geneID, sep = "/") |>
        group_by(ID, Description) |>
        summarise(
            genes = paste(unique(geneID), collapse = ","),
            clusters = paste(unique(DE_class), collapse = ","),
            n_genes = n_distinct(geneID),
            .groups = "drop"
        ) |>
        mutate(Ontology = ontology) |>
        dplyr::select(ID, Ontology, Description, genes, clusters, n_genes)
}

# ---------------------------------------
# loop for BP / CC / MF
# ---------------------------------------
ont_list <- c("BP", "CC", "MF")

go_genes_all <- map_dfr(
    ont_list,
    ~ extract_go_genes(
        go_result[[.x]]@compareClusterResult,
        ontology = .x
    )
)

write_csv(
    go_genes_all,
    here(data_dir, "neu_LAM_GO_sig_terms_genes_all.csv")
)


#### dot plots ####
pdf(file = here(plot_dir,"neu_LSIM_GO_dotplot_filtered.pdf"), width = 6, height = 10)

walk2(go_result_filtered, names(go_result_filtered), function(x, ont) {
  if(nrow(x@compareClusterResult) > 0) {
    print(
      dotplot(x,
              x = "DE_class_cluster",
              showCategory = 15,
              label_format = 60) +
        ggtitle(paste("GO Enrichment:", ont)) +
        theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5))
    )
  }
})

dev.off()


#### Treemaps ###########
library("rrvgo")  # for treemap plotting
# PDF to save all treemaps
pdf(file = here(plot_dir, "neu_LSIM_GO_treemap_filtered.pdf"), width = 12, height = 10)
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


