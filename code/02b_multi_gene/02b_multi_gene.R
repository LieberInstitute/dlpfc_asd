## utils
library("here")
library("sessioninfo")

## vis
library("spatialLIBD")
library("ggplot2")

## Load SPE data
spe <- readRDS(
    here(
        "processed-data",
        "02_build_spe",
        "spe_qc.rds"
    )
)


colnames(colData(spe))


## Find marker genes
white_matter_genes <- c("GFAP", "AQP4", "MBP", "PLP1", "MOBP", "SNAP25")
white_matter_genes <- rowData(spe)$gene_search[
    rowData(spe)$gene_name %in% white_matter_genes
]
# [1] "MOBP; ENSG00000168314"   "GFAP; ENSG00000131095"  
# [3] "AQP4; ENSG00000171885"   "MBP; ENSG00000197971"   
# [5] "SNAP25; ENSG00000132639" "PLP1; ENSG00000123560"  

unique(spe$sample_id)

## Make a grid plot for each marker
for (i in white_matter_genes) {
    message(Sys.time(), " processing gene ", i)
    vis_grid_gene(
        spe = spe,
        assayname = "counts",
        geneid = i,
        pdf = here::here("plots", "02b_multi_gene", paste0(gsub("; ", "_", i), ".pdf")),
        cont_colors = viridisLite::plasma(21)
    )
}

label =c("Br5572","Br8580","Br8218","Br2371","Br5311","Br2701","Br2239", "Br6197", "Br5586", "Br5558", "Br8545")

for (i in label) {
    message(Sys.time(), " processing sample ", i)
    vis_gene(
        spe = spe,
        sampleid = i,
        assayname = "counts",
        geneid = white_matter_genes,
        multi_gene_method = "z_score",
        point_size = 1.5
    )
    ggsave(here::here("plots", "02b_multi_gene",  "z_score", paste0(i,".png")))
}

vis_gene(
    spe = spe,
    assayname = "counts",
    geneid = white_matter_genes,
    multi_gene_method = "z_score",
    point_size = 1.5
)
ggsave(here::here("plots", "02b_multi_gene", "z_score.png"))

for (i in label) {
    message(Sys.time(), " processing sample ", i)
    vis_gene(
        spe = spe,
        sampleid = i,
        assayname = "counts",
        geneid = white_matter_genes,
        multi_gene_method = "pca",
        point_size = 1.5
    )
    ggsave(here::here("plots", "02b_multi_gene",  "pca", paste0(i,".png")))
}

for (i in label) {
    message(Sys.time(), " processing sample ", i)
    vis_gene(
        spe = spe,
        sampleid = i,
        assayname = "counts",
        geneid = white_matter_genes,
        multi_gene_method = "sparsity",
        point_size = 1.5
    )
    ggsave(here::here("plots", "02b_multi_gene",  "sparsity", paste0(i,".png")))
}
    