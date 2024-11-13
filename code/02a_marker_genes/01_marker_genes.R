## October 2024, Louise Huuki-Myers
## Extract layer marker genes from previous studies in easy to access + annotated table

library("spatialLIBD") 
library("tidyverse")
library("here")

#### Set up dirs ####
data_dir <- here("processed-data", "02a_marker_genes", "01_marker_genes")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "02a_marker_genes", "01_marker_genes")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

spe <- readRDS(here("processed-data", "02_build_spe", "spe_raw.rds"))
colnames(colData(spe))

rownames(spe) <- rowData(spe)$gene_name
sample_order <- sort(unique(spe$sample_id))


#### Human Pilot manual annotations ####
pilot_layer_top100 <- sig_genes_extract(
    n = 100,
    modeling_results = fetch_data(type = "modeling_results"),
    model_type = "enrichment",
    reverse = FALSE,
    sce_layer = fetch_data(type = "sce_layer")
)

dim(pilot_layer_top100)
#[1] 700   9

#### SpatialDLPFC k9 ####
spatialDLPFC_k9_top100 <- sig_genes_extract(
    n = 100,
    modeling_results = fetch_data(type = "spatialDLPFC_Visium_modeling_results"),
    model_type = "enrichment",
    reverse = FALSE,
    sce_layer = fetch_data(type = "spatialDLPFC_Visium_pseudobulk")
) 

dlpfc_anno <- read.csv(here("processed-data", "02a_marker_genes", "spatialDLPFC_Data", "bayesSpace_layer_annotations.csv")) |>
    dplyr::filter(bayesSpace == "k09") |>
    select(SpD = cluster,
           layer = layer_annotation,
           layer_combo)

spatialDLPFC_k9_top100_anno <- spatialDLPFC_k9_top100 |>
    rename(SpD = test) |>
    left_join(dlpfc_anno) |>
    mutate(dataset = "spatialDLPFC",
           marker_anno = layer_combo)

dlpfc_layers_top100 <- pilot_layer_top100 |>
    mutate(dataset = "HumanPilot",
           marker_anno = test) |>
    select(ensembl, gene, dataset, layer=test, top, marker_anno) |>
    bind_rows(spatialDLPFC_k9_top100_anno |>
                  select(ensembl, gene, dataset, SpD, layer, layer_combo, top, marker_anno)) |>
    as_tibble()

write_csv(dlpfc_layers_top100, file = here(data_dir, "dlpfc_layers_top100.csv"))


dlpfc_layer_markers <- read_csv(here(data_dir, "dlpfc_layers_top100.csv")) |>
    rename(Source = dataset) |>
    mutate(layer = gsub("L([0-9])", "Layer\\1", layer)) |>
    arrange(Source, layer) |>
    mutate(layer_combo = ifelse(is.na(SpD), layer, paste0(layer, " ~ ", SpD)))

dlpfc_layer_markers |>
    filter(top == 1, layer == "Layer1") 

# # A tibble: 3 × 8
#   ensembl         gene    Source       layer   top marker_anno SpD   layer_combo
#   <chr>           <chr>   <chr>        <chr> <dbl> <chr>       <chr> <chr>      
# 1 ENSG00000125144 MT1G    HumanPilot   Laye…     1 Layer1      NA    Layer1     
# 2 ENSG00000184113 CLDN5   spatialDLPFC Laye…     1 Sp09D01 ~ … Sp09… Layer1 ~ S…
# 3 ENSG00000228253 MT-ATP8 spatialDLPFC Laye…     1 Sp09D02 ~ … Sp09… Layer1 ~ S…


###=================================================================###
#### Multi gene plots ####
###=================================================================###

# Check the effect of each condition
temp <- dlpfc_layer_markers |> filter(top <= 25)
temp <- temp |> filter(gene %in% rownames(spe))
temp <- temp |> filter(Source == "HumanPilot")



markers_top25 <- dlpfc_layer_markers |>
    mutate(Layer = ifelse(is.na(SpD), layer, paste0(layer,"-", SpD))) |>
    filter(top <= 25, gene %in% rownames(spe), Source == "HumanPilot") |>
    group_by(Source, Layer, marker_anno) |>
    summarise(genes = list(gene),
              n = n())

pmap(markers_top25, function(Source, Layer, marker_anno, genes, n){
    
    filename = sprintf("spe_asd_top25_%s-%s.pdf", Layer, Source)
    message(sprintf("\n%s - %s: %s genes\n", Layer, Source, n))
    message(paste(genes, collapse = ", "))

    vis_grid_gene(
        spe = spe,
        geneid = genes,
        pdf = here::here(plot_dir, filename),
        assayname = "counts",
        point_size = 2.5,
        sample_order = sample_order)
})
