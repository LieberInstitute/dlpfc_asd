### DE analysis for WM1 and WM2
library("spatialLIBD")
library("HDF5Array")
library("scater")
library("compositions")
library("tidyr")
library("readxl")
library("here")
library("sessioninfo")

spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(
    "processed-data",
    "04_spe_correct_cluster",
    "final_dataset",
    "spe_ASD"
))
message("Column names in spe:")
colnames(colData(spe_original))

## drop image data for pseudobulked objects
spatialCoords(spe_original) <- NULL
imgData(spe_original) <- NULL

#make a cope of original spe.
spe <- spe_original
spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
ncol(spe_original)
ncol(spe)
 dim(spe) # 18019 65631

## add RIN information
asd_demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))

# match and add the RIN column to colData(spe)
colData(spe)$RIN <- asd_demo_info$RIN[match(spe$sample_id, asd_demo_info$sample_id)]

## add lookup table
bayes_layers_final_dataset <-
    get(load(
        here(
            "processed-data",
            "04_spe_correct_cluster",
            "final_dataset",
            "08_spatial_registration_DLPFC",
            "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"
        )
    ))
library("tidyverse")
hp_k11 <- bayes_layers_final_dataset$BayesSpace_PCA_Harmony_k11$layer_anno_1$HumanPilot
hp_k11 <- hp_k11 |> mutate(layer_combo = paste(layer_label_simple, cluster, sep = "~"))
lookup <- hp_k11 |>
    select(cluster, layer_combo)

#add HP annotation to colData()
colData(spe)$SpD_11 <- factor(lookup$layer_combo[
    match(colData(spe)$BayesSpace_PCA_Harmony_k11, lookup$cluster)
    ])

problematic_samples <- c("Br2371", "Br5311", "Br6197", "Br5586", "Br5558", "Br8545")
message("------------------------------------------------------------")
library(SummarizedExperiment)
library(edgeR)
library(limma)
library(dplyr)

k_nice ="11"
# Subset only WM1 and WM2 spots
wm_spe <- spe[, spe[[paste0("SpD_", k_nice)]] %in% c("WM~Sp11D03", "WM~Sp11D05")]
table(wm_spe[[paste0("SpD_", k_nice)]])
  # L1~Sp11D04   L1~Sp11D08   L2~Sp11D09   L3~Sp11D11   L4~Sp11D02 L5/4~Sp11D07
  #          0            0            0            0            0            0
  # L5~Sp11D06   L6~Sp11D10   WM~Sp11D03   WM~Sp11D05
  #          0            0         5921         5677

#  Pseudobulk aggregation per donor × domain
wm_pb <- aggregateAcrossCells(
  wm_spe,
  DataFrame(
    domain = wm_spe[[paste0("SpD_", k_nice)]],  # WM1 / WM2
    donor  = wm_spe$sample_id                   # donor/sample ID
  )
)
message("Aggregation completed for k=", k_nice)
message("Dimensions of summed data: ", paste(dim(wm_pb), collapse = " x "))

# -----------------------------
#  Rename ncells -> nspots, inspect
# -----------------------------
colData(wm_pb)$nspots <- colData(wm_pb)$ncells
colData(wm_pb)$ncells <- NULL

min_nspots <- 10
message("Total nspots: ", sum(wm_pb$nspots))
message("Number of groups with nspots < ", min_nspots, ": ", sum(wm_pb$nspots < min_nspots))
message("Summary of nspots:")
print(summary(wm_pb$nspots))

# Drop pseudo-bulked samples with low nspots
if (!is.null(min_nspots)) {
  message(
    Sys.time(),
    " dropping ",
    sum(wm_pb$nspots < min_nspots),
    " pseudo-bulked samples that are below 'min_nspots'."
  )
  wm_pb <- wm_pb[, wm_pb$nspots >= min_nspots]
}

# Drop unused factor levels
if (is.factor(wm_pb$domain)) {
  wm_pb$domain <- droplevels(wm_pb$domain)
}

# -----------------------------
#  Compute mitochondrial expression ratio
# -----------------------------
is_mito <- which(seqnames(wm_pb) == "chrM")
wm_pb$expr_chrM <- colSums(counts(wm_pb)[is_mito, , drop = FALSE])
wm_pb$sum_umi <- colSums(counts(wm_pb))
wm_pb$expr_chrM_ratio <- wm_pb$expr_chrM / wm_pb$sum_umi
tapply(wm_pb$expr_chrM_ratio, wm_pb$domain, mean)
# WM~Sp11D03 WM~Sp11D05
# 0.07161643 0.07744246
# -----------------------------
#  Convert covariates
# -----------------------------
wm_pb$diagnosis <- factor(wm_pb$diagnosis, levels = c("Control", "Autism"))
wm_pb$age <- as.numeric(wm_pb$age)
wm_pb$pmi <- as.numeric(wm_pb$pmi)
wm_pb$domain <- as.factor(wm_pb$domain)
wm_pb$round <- as.factor(wm_pb$round)

# Add sample_processing (batch)
wm_pb$sample_processing <- ifelse(wm_pb$sample_id %in% problematic_samples, "batch_2", "batch_1")
wm_pb$sample_processing <- as.factor(wm_pb$sample_processing)
tapply(colData(wm_pb)$age, colData(wm_pb)$domain, summary)
  #  Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
  # 21.69   23.74   25.93   26.92   29.21   37.15
tapply(colData(wm_pb)$sample_processing, colData(wm_pb)$domain, summary)
# batch_1 batch_2
#      10       6
tapply(colData(wm_pb)$RIN, colData(wm_pb)$domain, summary)
  #  Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
  # 6.500   7.400   8.350   8.069   8.725   9.100
# -----------------------------
#  Prepare DGEList for voom + limma
# -----------------------------
y <- DGEList(assay(wm_pb, "counts"))
y <- calcNormFactors(y)

# -----------------------------
#  Design matrix including covariates
# -----------------------------
domain <- factor(colData(wm_pb)$domain)         # WM03 / WM05
donor  <- factor(colData(wm_pb)$sample_id)      # donor
age    <- colData(wm_pb)$age
expr_chrM_ratio <- colData(wm_pb)$expr_chrM_ratio
sample_batch <- colData(wm_pb)$sample_processing   # batch effect

design <- model.matrix(~ donor + domain) #+sample_batch

# -----------------------------
# voom + limma fit
# -----------------------------
v <- voom(y, design, plot = FALSE)
fit <- lmFit(v, design)
fit <- eBayes(fit)

# ------------------------------------------------
# extract DE results for WM~Sp11D03 vs WM~Sp11D05
# ------------------------------------------------
coef_name <- "domainWM~Sp11D05"
top_de <- topTable(fit, coef = coef_name, n = Inf, sort.by = "P")
levels(domain)
# [1] "WM~Sp11D03" "WM~Sp11D05" => "WM~Sp11D03" is the reference
### in this logFC of WM03 relative to WM05
# logFC > 0 -> higher in WM~Sp11D05
# logFC < 0  -> higher in WM~Sp11D03

# Convert rownames to a column called "ensembl_id" instead of "gene_id"
top_de <- top_de |> rownames_to_column("ensembl_id")

# Extract gene_id → gene_name mapping from rowData
gene_map <- as.data.frame(rowData(wm_pb)[, c("gene_id", "gene_name")])

# Join top_de with gene_map using gene_id
#  ensembl_id should match gene_id
top_de <- left_join(top_de, gene_map, by = c("ensembl_id" = "gene_id"))

# Now top_de has columns:
# ensembl_id, gene_name, logFC, AveExpr, t, P.Value, adj.P.Val
head(top_de)

swm_markers <- c("NR4A2", "CTGF", "ADRA1A", "CPLX3", "SLC17A7", "GAD1", "GAD2", "NXPH3")
dwm_markers <- c("MOBP", "ST8SIA1", "MOG", "MAG", "SOX10", "PMP2", "PLP1", "MBP")

# Combines subplate identity + neuronal structure + synaptic machinery
swm_master <- c("NR4A2", "CTGF", "ADRA1A", "CPLX3", "SLC17A7", "GAD1", "GAD2", "NXPH3",
                "MAP2", "RBFOX3", "SYT1", "SNAP25", "NEFL", "FOXO6", "SOX3")
# Combines oligo identity + myelin structure + metabolic support
dwm_master <- c("MOBP", "ST8SIA1", "MOG", "MAG", "SOX10", "PMP2", "PLP1", "MBP",
                "CNP", "ABCA2", "SIRT2", "PSEN1", "SEPTIN8", "MAP4K4")
# neuron_genes <- c("MAP2","RBFOX3","SYT1","SNAP25","NEFL","FOXO6","SOX3") #swm
# oligo_genes  <- c("MBP","PLP1","MOG","MAG","CNP","ABCA2","SIRT2","PSEN1","SEPTIN8","MAP4K4")#dwm

top_de$celltype <- ifelse(top_de$gene_name %in% swm_markers, "SWM",
                          ifelse(top_de$gene_name %in% dwm_markers, "DWM","Other"))

top_de$celltype <- ifelse(top_de$gene_name %in% swm_master, "SWM",
                          ifelse(top_de$gene_name %in% dwm_master, "DWM","Other"))
summary_table <- top_de |>
  filter(celltype %in% c("SWM", "DWM")) |>   # focus only on the markers
  group_by(celltype) |>
  summarize(
    n_up_in_WM_Sp11D05 = sum(logFC > 0 & adj.P.Val < 0.05),  # higher in WM_Sp11D05
    n_up_in_WM_Sp11D03 = sum(logFC < 0 & adj.P.Val < 0.05)   # higher in WM_Sp11D03
  )

print(summary_table)

top_de |>
  filter(celltype %in% c("SWM", "DWM"), logFC > 0 & adj.P.Val < 0.05) |>
  select(gene_name, celltype, logFC, adj.P.Val)
# top_de$celltype <- ifelse(top_de$gene_name %in% neuron_genes, "Neuron",
#                           ifelse(top_de$gene_name %in% oligodendrocyte_genes, "Oligodendrocyte","Other"))


##volcano plot
plot_dir <- here("plots", "06_differential_expression", "01_pseudobulk_data", "post_drop")
volcano_df <- top_de |>
  mutate(
    neg_log10_p = -log10(adj.P.Val),
    marker_type = case_when(
      gene_name %in% swm_master ~ "SWM",
      gene_name %in% dwm_master ~ "DWM",
      TRUE ~ "Other"
    )
  )
library(ggrepel)

p <- ggplot(volcano_df, aes(x = logFC, y = neg_log10_p)) +

  # Plot background genes first
  geom_point(
    data = subset(volcano_df, marker_type == "Other"),
    color = "grey70",
    alpha = 0.5
  ) +

  # Plot marker genes on top
  geom_point(
    data = subset(volcano_df, marker_type != "Other"),
    aes(color = marker_type)
  ) +

  # Labels for all genes
  geom_text_repel(
    data = subset(volcano_df, marker_type != "Other"),
    aes(label = gene_name,
        size = case_when(
          marker_type %in% c("SWM", "DWM") ~ 6,  # bigger font for SWM/DWM
          TRUE ~ 4                                # smaller font for others
        )
    ),
    max.overlaps = Inf,
    show.legend = FALSE
  ) +

  scale_color_manual(values = c("SWM" = "red", "DWM" = "green"), guide = "none") +

  theme_bw() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  xlab("logFC") +
  ylab("-log10(adj.P.Val)") +
  theme(
    axis.text.x = element_text(size = 18, colour = "black"),
    axis.text.y = element_text(size = 18, colour = "black"),
    axis.title.x = element_text(size = 20),
    axis.title.y = element_text(size = 20)
  )
plot_file <- file.path(plot_dir, "WM_volcano2.pdf")
ggsave(filename = plot_file, plot = p, width = 6, height = 6, dpi = 300)


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
