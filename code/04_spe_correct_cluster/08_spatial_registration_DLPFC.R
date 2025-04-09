## Adapted from https://github.com/LieberInstitute/LFF_spatial_asd/blob/c17ff195385ea2c2959d4354e2ed8aa582a92bdd/code/05_spe_correct_cluster/10_spatial_registration_DLPFC.R - Louise Huuki-Myers, September 2024
## Compare ERC spatial Domains to DLPFC layers

library("spatialLIBD")
library("purrr")
library("tidyverse")
library("ComplexHeatmap")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "04_spe_correct_cluster", "test_probeset", "08_spatial_registration_DLPFC")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "04_spe_correct_cluster", "test_probeset", "08_spatial_registration_DLPFC")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### get reference layer enrichment statistics ####
layer_modeling_results <- map(c(HumanPilot = "modeling_results", spatialDLPFC = "spatialDLPFC_Visium_modeling_results"), fetch_data)

#### load data ####
modeling_fn <- list.files(here("processed-data", "04_spe_correct_cluster", "test_probeset", "07_model_pseudobulk", "BayesSpace_PCA_Harmony"),
           pattern = "modeling_results",
           full.names = TRUE)

names(modeling_fn) <- gsub("modeling_results-|.rds", "", basename(modeling_fn))

modeling_fn


## Add spatialDLPFC spatial domain annotations to modeling
dlpfc_anno <- read.csv("/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe/08_spatial_registration/bayesSpace_layer_annotations.csv") |>
    dplyr::filter(bayesSpace == "k09") |>
    mutate(layer_combo2 = gsub(" ", "~", layer_combo2))

dlpfc_anno

dlpfc_colnames <- colnames(layer_modeling_results$spatialDLPFC$enrichment)
pwalk(dlpfc_anno, function(...) dlpfc_colnames <<- gsub(..5, ..3, dlpfc_colnames))
colnames(layer_modeling_results$spatialDLPFC$enrichment) <- dlpfc_colnames
head(layer_modeling_results$spatialDLPFC$enrichment)


cor_anno <- map2(modeling_fn, names(modeling_fn), function(fn, name){

    message(Sys.time()," - ", name)

    asd_modeling_results <- readRDS(fn)

    cor_layer <- map2(layer_modeling_results, names(layer_modeling_results), function(layer_mod, dataset){

        cor_layer <- layer_stat_cor(stats = asd_modeling_results$enrichment,
                                    modeling_results = layer_mod,
                                    model_type = "enrichment",
                                    top_n = 100)

        cor_layer <- cor_layer[,order(colnames(cor_layer))]
        return(cor_layer)

    })

    anno_25 <- map(cor_layer, ~annotate_registered_clusters(
        cor_stats_layer = .x,
        confidence_threshold = 0.25,
        cutoff_merge_ratio = 0.25
    ))

    anno_1 <- map(cor_layer, ~annotate_registered_clusters(
        cor_stats_layer = .x,
        confidence_threshold = 0.25,
        cutoff_merge_ratio = 0.1
    ))

    return(list(cor_layer = cor_layer, layer_anno_25 = anno_25, layer_anno_1 = anno_1))
})

## save data
save(cor_anno, file = here(data_dir, "spatial_registration_asd_v_DLPFC_cor_anno.Rdata"))


cor_anno$BayesSpace_PCA_Harmony_k10$cor_layer$spatialDLPFC

cor_anno$BayesSpace_PCA_Harmony_k10$layer_anno_1$spatialDLPFC
#    cluster layer_confidence           layer_label
# 1  Sp10D01             good            WM~Sp09D09
# 2  Sp10D08             good WM~Sp09D06/WM~Sp09D09
# 3  Sp10D06             good            L1~Sp09D02
# 4  Sp10D07             good            L1~Sp09D01
# 5  Sp10D03             good            L6~Sp09D07
# 6  Sp10D04             good            L5~Sp09D04
# 7  Sp10D09             good            L4~Sp09D08
# 8  Sp10D10             good            L3~Sp09D05
# 9  Sp10D02             good            L2~Sp09D03
# 10 Sp10D05             good            L2~Sp09D03



walk2(cor_anno, names(cor_anno), function(ca, name){

    #get numeric k
    k <- readr::parse_number(name)
    knice <- gsub("BayesSpace_PCA_Harmony_", "", name)
        message(Sys.time(), " - ", knice)

    ## create color pallet
    asd_colors <- Polychrome::palette36.colors(k)
    if(k ==2) asd_colors <- asd_colors[seq(2)] ## fix return 3 colors bug

    names(asd_colors) <- sort(rownames(ca$cor_layer[[1]]))

    pwalk(list(cor_matrix = ca$cor_layer,
               dataset=names(ca$cor_layer),
               anno= ca$layer_anno_1),
          function(cor_matrix, dataset, anno){

        ## spatial domain color bar
        asd_colors <- asd_colors[rownames(cor_matrix)]

        if(dataset == "HumanPilot"){
            ref_color <- spatialLIBD::libd_layer_colors
            } else ref_color <- NULL

        # Create heatmap
        pdf(here(plot_dir, sprintf("spatial_registration_heatmap_asd_%s_v_%s.pdf", knice, dataset)), height = 5, width = 5)
        print(layer_stat_cor_plot(
            cor_stats_layer = cor_matrix,
            query_colors = asd_colors,
            reference_colors = ref_color,
            annotation = anno,
            cluster_columns = FALSE

        ))
        dev.off()
    })

})

# slurmjobs::job_single('08_spatial_registration_DLPFC.R', create_shell = TRUE, memory = '25G', command = "Rscript 08_spatial_registration_DLPFC.R")

## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
