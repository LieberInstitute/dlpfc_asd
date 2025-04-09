#adapted from https://github.com/LieberInstitute/spatialDLPFC/blob/53fcbf53ec3e03ac41083812695d62b678ea57e4/code/analysis/08_spatial_registration/01_layer_correlation_annotation.R

library("spatialLIBD")
library("tidyverse")
library("xlsx")
library("jaffelab")
library("ComplexHeatmap")
library("here")
library("sessioninfo")
#library("spatialDLPFC")
## Input dir
dir_input <- file.path("/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/processed-data/rdata/spe/07_layer_differential_expression")


## Set up plotting
data_dir <- here("processed-data", "04_spe_correct_cluster", "test_probeset", "08_spatial_registration_DLPFC")
if(!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "04_spe_correct_cluster", "test_probeset", "08_spatial_registration_DLPFC")
if(!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

## Load data
# load(here("processed-data", "rdata","spe", "01_build_spe", "spe_filtered_final_with_clusters.Rdata"))

## Load Registration Results
k_list <- c(10,11,12)
names(k_list) <-
    paste0("k", sprintf("%02d", k_list)) ## Use paper naming convention

bayesSpace_registration_fn <-
    map(k_list, ~ here(
        dir_input,
        paste0(
            "modeling_results_BayesSpace_k",
            sprintf("%02d", .x),
            ".Rdata"
        )
    ))
bayesSpace_registration <-
    lapply(bayesSpace_registration_fn, function(x) {
        get(load(x))
    })

## Select t-stats from the registration enrichment data

registration_t_stats <-
    map(bayesSpace_registration, function(data) {
        x <- data$enrichment
        t_stats <- x[, grep("^t_stat_", colnames(x))]
        colnames(t_stats) <- gsub("^t_stat_", "", colnames(t_stats))
        return(t_stats)
    })

map(registration_t_stats, jaffelab::corner)

#### Calculate Correlation Matrix ####
## get layer data
layer_modeling_results <- fetch_data(type = "modeling_results")

#### Correlate with modeling results ####
cor_top100 <- map(
    registration_t_stats,
    ~ layer_stat_cor(
        .x,
        layer_modeling_results,
        model_type = "enrichment",
        reverse = FALSE,
        top_n = 100
    )
)

save(cor_top100,
    file = here(data_dir, "manisha_bayesSpacce_layer_cor_top100.Rdata")
)

## Plot all for portability
pdf(here(plot_dir, "cor_top100_spatial_registration.pdf"))
map(cor_top100, layer_stat_cor_plot)
dev.off()

## Plot separately for illustrator
# map2(cor_top100, names(cor_top100), function(data, name){
#
#   pdf(here(plot_dir, paste0("spatial_registration_plot_sn-",name,".pdf")))
#   layer_stat_cor_plot(data)
#   dev.off()
#
# })

#### Annotate Layers ####
layer_anno_easy <-
    map2(cor_top100, names(cor_top100), function(cor, name) {
        anno <- annotate_registered_clusters(
            cor_stats_layer = cor,
            confidence_threshold = 0.25,
            cutoff_merge_ratio = 0.25
        )
        return(anno)
    })

layer_anno_strict <-
    map2(cor_top100, names(cor_top100), function(cor, name) {
        anno <- annotate_registered_clusters(
            cor_stats_layer = cor,
            confidence_threshold = 0.25,
            cutoff_merge_ratio = 0.1
        )
        return(anno)
    })

## We'll use the strict annotations
layer_anno <- layer_anno_strict

#### Annotate Cell Types by Layer ####
anno_abby <-
    data.frame(
        cluster = paste0("Sp09D0", 1:9),
        layer_abby = c("Vas", "L1", "L2/3", "L5", "L3", "WM", "L6A", "L4", "WM")
    )

# layer_anno_strict$k09 |>
#     arrange(cluster) |>
#     left_join(anno_abby)
#   cluster layer_confidence layer_label layer_abby
# 1 Sp09D01             good          L1        Vas
# 2 Sp09D02             good          L1         L1
# 3 Sp09D03             good          L2       L2/3
# 4 Sp09D04             good          L5         L5
# 5 Sp09D05             good          L3         L3
# 6 Sp09D06             good          WM         WM
# 7 Sp09D07             good          L6        L6A
# 8 Sp09D08             good          L4         L4
# 9 Sp09D09             good          WM         WM

# layer_anno_easy$k09 |>
#     arrange(cluster) |>
#     left_join(anno_abby)
#   cluster layer_confidence layer_label layer_abby
# 1 Sp09D01             good          L1        Vas
# 2 Sp09D02             good          L1         L1
# 3 Sp09D03             good        L2/3       L2/3
# 4 Sp09D04             good          L5         L5
# 5 Sp09D05             good          L3         L3
# 6 Sp09D06             good          WM         WM
# 7 Sp09D07             good          L6        L6A
# 8 Sp09D08             good          L4         L4
# 9 Sp09D09             good          WM         WM

## Add additonal annotaitons
source_file_path<-"/dcs04/lieber/lcolladotor/spatialDLPFC_LIBD4035/spatialDLPFC/code/analysis/12_spatial_registration_sn/utils.R"
source(
    source_file_path,
    echo = TRUE,
    max.deparse.length = 500
)

## layer_annotation is the reordered layer label - removes detail from the ordering process but helps group
layer_anno_all <- do.call("rbind", layer_anno) |>
    mutate(
        layer_annotation = fix_layer_order2(layer_label_simple),
        layer_combo = factor(paste(cluster, "~", layer_annotation)),
        layer_combo2 = paste(layer_annotation, cluster),
        bayesSpace = factor(gsub("Sp", "k", ss(cluster, "D")), levels = names(layer_anno)),
        .before = cluster
    ) |>
    mutate(layer_combo = fct_reorder(layer_combo, layer_combo2, .desc = FALSE)) |>
    arrange(layer_combo) |>
    arrange(bayesSpace)

levels(layer_anno_all$layer_combo)
rownames(layer_anno_all) <- layer_anno_all$cluster

layer_anno_all |> count(layer_annotation)
#    layer_annotation  n
# 1                L1 12
# 2                L2  3
# 3              L2/3  2
# 4                L3  7
# 5              L3/4  4
# 6                L4  5
# 7                L5  6
# 8              L5/6  1
# 9                L6  6
# 10            L6/WM  1
# 11               WM 13

## Save for reference
write.csv(
    layer_anno_all,
    file = here(data_dir, "k_10_11_12_bayesSpace_layer_annotations.csv"),
    row.names = FALSE
)
