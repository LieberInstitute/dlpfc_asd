## Adapted from https://github.com/LieberInstitute/LFF_spatial_ERC/blob/devel/code/15_spot_deconvolution/03_results_RCTD.R
## Compile, analyse, and plot RCTD spot deconvolution data

#### set up ####
library("ggplot2")
library("SpatialExperiment")
library("spacexr")
library("HDF5Array")
library("here")
library("sessioninfo")
library("spatialLIBD")
library("tidyverse")
library("scatterpie")
library("patchwork")

cell_type_col <- "cellType_broad_hc"
# cell_type_col <- "cellType_layer"

plot_dir <- here("plots", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

data_dir <- here("processed-data", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# load(here("processed-data", "SpD_colors.Rdata"), verbose = TRUE)
# load(here("processed-data", "00_project_prep", "cell_type_colors.V2.Rdata"), verbose = TRUE)
#
# cell_type_broad_levels <- names(cell_type_colors$broad)
# cell_type_broad_levels <- cell_type_broad_levels[cell_type_broad_levels != "Other"]
# # table: cellType_broad_hc
# #     Astro EndoMural     Micro     Oligo       OPC     Excit     Inhib Ambiguous
# #      3979      2157      1601     10894      1940     24809     11067     21157

#### load results ####
rctd_fn <- list.files(here("processed-data", "09_spot_deconvolution", "02_run_RCTD", cell_type_col), full.names = TRUE)
names(rctd_fn) <- gsub(sprintf("RCTD_%s-|.rds", cell_type_col), "", basename(rctd_fn))

rctd_data <- map(rctd_fn, function(fn){

    rctd_data <- readRDS(fn)

    return(list(coldata = colData(rctd_data), assays = assays(rctd_data)))

})

# rctd_data[[1]]$assays$weights[1:5,1:5]

##transpose to datatype
rctd_data <- list_transpose(rctd_data)
names(rctd_data)

## merge coldata
rcdt_colData <- do.call("rbind", rctd_data$coldata)

rcdt_colData$sample_id <- NULL

dim(rcdt_colData)
head(rcdt_colData)

## merge assays
rctd_assays <- rctd_data$assays
# unique((rctd_data$assays))
# [[1]]
# List of length 3
# names(3): weights weights_unconfident weights_full

rctd_assays <- list("weights" = map(rctd_data$assays, ~.x$"weights"),
                    "weights_unconfident" = map(rctd_data$assays, ~.x$"weights_unconfident"),
                    "weights_full" = map(rctd_data$assays, ~.x$"weights_full"))

rctd_assays <- map(rctd_assays, ~do.call(cbind, .x))
map(rctd_assays, dim)

#### Load HD5F spe  ####
spe <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "test_probeset",
    "spe_ASD"
))
message("spots failed RCDT: ", ncol(spe) - nrow(rcdt_colData)) #1

spe <- spe[,rownames(rcdt_colData)]
message("Dimension spe after drppoing failed RCTD spots:")
dim(spe)

#### replace our assays with RCDT results ####
message("replace spe assays with RCDT results")
spe_rctd <- SpatialExperiment(sample_id = spe$sample_id,
                  colData = cbind(colData(spe), rcdt_colData),
                  assays = rctd_assays,
                  spatialCoords = spatialCoords(spe),
                  imgData = imgData(spe)
                  )

#### Add updated cell counts ####
nuc_count_fn <- list.files(here("processed-data","08_nuclear_counts"), pattern = ".csv.gz", full.names = TRUE)

nuc_count <- map_dfr(nuc_count_fn, ~read.csv(gzfile(.x), row.names = 1))
dim(nuc_count)
head(nuc_count)

# match key
spe_rctd$key2 <- sub("_Br[0-9]+$", paste0("_", spe$spaceranger_id), spe$key)

table(spe_rctd$key2 %in% rownames(nuc_count))
#  TRUE
# 67820

spe_rctd$num_nuclei_within <- nuc_count[spe_rctd$key2, "num_nuclei_within"]
spe_rctd$num_nuclei_intersect <- nuc_count[spe_rctd$key2, "num_nuclei_intersect"]

pd <- colData(spe_rctd) |> as.data.frame()

message("summary by SpD: nuclei_within")
pd |>
    group_by(BayesSpace_PCA_Harmony_k12) |>
    summarise(
        median_nuc = median(num_nuclei_within),
        n_0_nuc = sum(num_nuclei_within == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_within, 0.95),
        n_30_nuc = sum(num_nuclei_within > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_within)
    ) |>
    rename(SpD = BayesSpace_PCA_Harmony_k12)

# print(a, n = Inf, width = Inf)
# print(as.data.frame(a))

message("summary across all SpDs by sample id")
pd |>
    group_by(sample_id) |>
    summarise(
        median_nuc = median(num_nuclei_within),
        n_0_nuc = sum(num_nuclei_within == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_within, 0.95),
        n_30_nuc = sum(num_nuclei_within > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_within)
    )

message("summary for Sp12D08 by sample id")
pd |>
    filter(BayesSpace_PCA_Harmony_k12 == "Sp12D08") |>
    group_by(sample_id) |>
    summarise(
        median_nuc = median(num_nuclei_within),
        n_0_nuc = sum(num_nuclei_within == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_within, 0.95),
        n_30_nuc = sum(num_nuclei_within > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_within)
    )

message("summary by SpD: nuclei_intersect")
pd |>
    group_by(BayesSpace_PCA_Harmony_k12) |>
    summarise(
        median_nuc = median(num_nuclei_intersect),
        n_0_nuc = sum(num_nuclei_intersect == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_intersect, 0.95),
        n_30_nuc = sum(num_nuclei_intersect > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_intersect)
    ) |>
    rename(SpD = BayesSpace_PCA_Harmony_k12)

message("summary for nuclei_intersect- Sp12D08 by sample id")
pd |>
    filter(BayesSpace_PCA_Harmony_k12 == "Sp12D08") |>
    group_by(sample_id) |>
    summarise(
        median_nuc = median(num_nuclei_intersect),
        n_0_nuc = sum(num_nuclei_intersect == 0),
        p_0_nuc = n_0_nuc / n(),
        q95 = quantile(num_nuclei_intersect, 0.95),
        n_30_nuc = sum(num_nuclei_intersect > 30),
        p_30_nuc = n_30_nuc / n(),
        max = max(num_nuclei_intersect)
    )

## add cell count assays based on nuc counts
assay(spe_rctd, "cell_counts") <- assay(spe_rctd, "weights") * spe_rctd$num_nuclei_within
# assay(spe_rctd, "cell_counts")[1:7, 1:5]


message("check major cell type")
which.max(assay(spe_rctd, "weights")[, 1]) ## Excit, 6

major_cell_index <- apply(assay(spe_rctd, "weights"), 2, which.max)
spe_rctd$major_cell <- rownames(spe_rctd)[major_cell_index]

message("major cells table:")
table(spe_rctd$major_cell)

message(Sys.time(), " - Save Data")
saveRDS(spe_rctd, file = here(data_dir, sprintf("spe_RCTD-%s.rds", cell_type_col)))

# spe_rctd <- readRDS(here(data_dir, sprintf("spe_RCTD-%s.rds", cell_type_col)))
library("Polychrome")
# domain_colors_k12 <- setNames(
#     Polychrome::palette36.colors(length(domain_names_k12)),
#     domain_names_k12)


### classify neuropil and non-neuropil ####
##look at DEGs gene expression at Sp12D08
data_dir_DEGs <- here("processed-data", "06_differential_expression", "07_summarise_DE_results","test_probeset","redefine_models")
deg_model6 <- read.csv(file = here(data_dir_DEGs, "DEG_names_model6_k12_fdr1.csv"), stringsAsFactors = FALSE)

counts <- assays(spe)$counts
log2_cpm <- edgeR::cpm(counts, log = TRUE, prior.count = 1)

# match key
spe$key2 <- sub("_Br[0-9]+$", paste0("_", spe$spaceranger_id), spe$key)

table(spe$key2 %in% rownames(nuc_count))
#  TRUE
# 67820

spe$num_nuclei_within <- nuc_count[spe$key2, "num_nuclei_within"]
spe$num_nuclei_intersect <- nuc_count[spe$key2, "num_nuclei_intersect"]

domain_of_interest <- "Sp12D08" # all DEGs
keep <- colData(spe)$BayesSpace_PCA_Harmony_k12 == domain_of_interest
spe_domain <- spe[, keep]

## residualize expression
gexprs = assays(spe_domain)$log2_cpm #gene expression for domain 8

pd <- colData(spe_domain) |> as.data.frame()
neuropil_threshold <- 0

# Subset the spe_domain object to neuropil and non-neuropil
spe_neuropil <- spe_domain[, spe_domain$num_nuclei_intersect <= neuropil_threshold]
dim(spe_neuropil)
spe_non_neuropil <- spe_domain[, spe_domain$num_nuclei_intersect > neuropil_threshold]
dim(spe_non_neuropil)
# save to file
saveHDF5SummarizedExperiment(spe_neuropil, dir = here(data_dir, "spe_neuropil_SpD8"), replace = TRUE)
saveHDF5SummarizedExperiment(spe_non_neuropil, dir = here(data_dir, "spe_non_neuropil_SpD8"), replace = TRUE)

pd <- pd |>
  mutate(neuropil_status = ifelse(num_nuclei_within <= neuropil_threshold,
                                  "Neuropil",
                                  "Non-neuropil"))

##check
pd <- pd[match(colnames(gexprs), rownames(pd)), ]
#table(colnames(gexprs)==rownames(pd)) ##TRUE


deg_ids <- deg_model6$EnsemblID
deg_ids <- deg_ids[deg_ids %in% rownames(gexprs)]  # check- to keep only those present in gexprs

deg_expr <- gexprs[deg_ids, ]


expr_df <- deg_expr |>
    as.data.frame() |>
    rownames_to_column("gene_id") |>
    pivot_longer(-gene_id, names_to = "spot_id", values_to = "expression") |>
    left_join(pd |> rownames_to_column("spot_id") |> select(spot_id, neuropil_status),
        by = "spot_id") |>
    left_join(deg_model6 |> select(EnsemblID, gene_name),
        by = c("gene_id" = "EnsemblID"))


pdf("deg_neuropil_vs_non.pdf", width = 6, height = 4)  # set page size
for (g in unique(expr_df$gene_name)) {
    regulation <- deg_model6$Regulation[deg_model6$gene_name == g]
    p <- ggplot(filter(expr_df, gene_name == g),
              aes(x = neuropil_status, y = expression, fill = neuropil_status)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.4, size = 0.4) +
    scale_fill_manual(values = c("Neuropil" = "orange", "Non-neuropil" = "skyblue")) +
    theme_bw() +
    labs(title = paste0("Expression of ", g, "(",regulation,") in Sp12D08"),
         x = NULL, y = "Gene Expression (log2cpm)")
    print(p)  # each print() is a new page in the PDF
}
dev.off()

pdf("deg_neuropil_vs_non_violin.pdf", width = 6, height = 4)  # set page size
for (g in unique(expr_df$gene_name)) {
    regulation <- deg_model6$Regulation[deg_model6$gene_name == g]
    p <- ggplot(filter(expr_df, gene_name == g),
              aes(x = neuropil_status, y = expression, fill = neuropil_status)) +
    geom_violin(trim = FALSE) +
    geom_jitter(width = 0.2, alpha = 0.4, size = 0.4) +
    scale_fill_manual(values = c("Neuropil" = "orange", "Non-neuropil" = "skyblue")) +
    theme_bw() +
    labs(title = paste0("Expression of ", g, "(",regulation,") in Sp12D08"),
         x = NULL, y = "Gene Expression (log2cpm)")
    print(p)  # each print() is a new page in the PDF
}
dev.off()
# #"C1QC", "ATAD3B". "MSL3"
# expr_df |>
#   filter(gene_name == "HINT1") |>
#   group_by(neuropil_status) |>
#   summarise(
#     min = min(expression),
#     q1 = quantile(expression, 0.25),
#     median = median(expression),
#     q3 = quantile(expression, 0.75),
#     max = max(expression),
#     n = n()
#   )

expr_df_long <- expr_df |>
  left_join(pd |> rownames_to_column("spot_id") |> select(spot_id, sample_id, diagnosis), by = "spot_id")

pdf("deg_neuropil_vs_non_sample.pdf", width = 8, height = 4)  # set page size
for (g in unique(expr_df$gene_name)) {
  # Get regulation info for this gene (handle multiple matches safely)
    regulation <- deg_model6$Regulation[deg_model6$gene_name == g]

    p <- ggplot(filter(long, gene_name == g),
              aes(x = sample_id, y = expression, fill = neuropil_status)) +
    geom_boxplot(outlier.shape = NA, position = position_dodge(width = 0.8)) +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
                alpha = 0.4, size = 0.4) +
    scale_fill_manual(values = c("Neuropil" = "orange", "Non-neuropil" = "skyblue")) +
    theme_minimal() +
    labs(title = paste0("Expression of ", g, " (", regulation, ") in Sp12D08"),
         x = "Sample ID", y = "Gene Expression (log2cpm)") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

    print(p)
}
dev.off()
