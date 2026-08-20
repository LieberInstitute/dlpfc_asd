## Adapted from https://github.com/LieberInstitute/LFF_spatial_asd/blob/c17ff195385ea2c2959d4354e2ed8aa582a92bdd/code/05_spe_correct_cluster/10_spatial_registration_DLPFC.R - Louise Huuki-Myers, September 2024
## Compare ERC spatial Domains to DLPFC layers

library("spatialLIBD")
library("purrr")
library("tidyverse")
library("ComplexHeatmap")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "04_spe_correct_cluster", "final_dataset", "08_spatial_registration_offset")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "04_spe_correct_cluster", "final_dataset", "08_spatial_registration_offset")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### get reference layer enrichment statistics ####
layer_modeling_results <- map(c(HumanPilot = "modeling_results", spatialDLPFC = "spatialDLPFC_Visium_modeling_results"), fetch_data)

#### load data ####
modeling_fn <- list.files(here("processed-data", "04_spe_correct_cluster", "final_dataset", "07_model_pseudobulk_offset", "BayesSpace_PCA_Harmony"),
           pattern = "modeling_results-BayesSpace",
           full.names = TRUE)
## fix names for R/4.5
names(modeling_fn) <- basename(modeling_fn) |>
  sub("^modeling_results-", "", x = _) |>
  sub("\\.rds$", "", x = _)
#names(modeling_fn) <- gsub("modeling_results-BayesSpace|.rds", "", basename(modeling_fn)) ##worked till R4.4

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


cor_anno$BayesSpace_PCA_Harmony_k09$cor_layer$spatialDLPFC

cor_anno$BayesSpace_PCA_Harmony_k09$layer_anno_1$spatialDLPFC
#   cluster layer_confidence layer_label
# 1 Sp09D01             good  L2~Sp09D03
# 2 Sp09D03             good  L3~Sp09D05
# 3 Sp09D05             good  L5~Sp09D04
# 4 Sp09D06             good  L4~Sp09D08
# 5 Sp09D02             good  L1~Sp09D02
# 6 Sp09D08             good  L1~Sp09D02
# 7 Sp09D09             good  L1~Sp09D01
# 8 Sp09D04             good  L6~Sp09D07
# 9 Sp09D07             good  WM~Sp09D06

anno_summary <- map2_dfr(
    cor_anno$BayesSpace_PCA_Harmony_k09$layer_anno_1,
    names(cor_anno$BayesSpace_PCA_Harmony_k09$layer_anno_1),
    ~ .x |>
        select(cluster, layer_label) |>
        mutate(dataset = .y)
) |>
    pivot_wider(names_from = "dataset", values_from = "layer_label") |>
    arrange(cluster)

anno_summary
# # A tibble: 9 × 3
#   cluster HumanPilot    spatialDLPFC
#   <fct>   <chr>         <chr>
# 1 Sp09D01 Layer2        L2~Sp09D03
# 2 Sp09D02 Layer2/Layer1 L1~Sp09D02
# 3 Sp09D03 Layer3        L3~Sp09D05
# 4 Sp09D04 Layer6        L6~Sp09D07
# 5 Sp09D05 Layer5        L5~Sp09D04
# 6 Sp09D06 Layer4        L4~Sp09D08
# 7 Sp09D07 WM            WM~Sp09D06
# 8 Sp09D08 Layer1        L1~Sp09D02
# 9 Sp09D09 Layer1        L1~Sp09D01

write_csv(anno_summary, file = here(data_dir, "ASD_SpD_spatial_registration_anno_summary.csv"))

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
