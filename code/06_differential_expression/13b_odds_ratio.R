## keep this for enrichment plot only
library("spatialLIBD")
library("ggplot2")
library("readxl")
library("tidyverse")
library("tibble")
library("UpSetR")
library("ComplexHeatmap")
library("ggvenn")
library("here")
library("sessioninfo")


gene_set_enrichment_top100 <-
    function(
        gene_list,
        fdr_cut = 0.1,
        modeling_results = fetch_data(type = "modeling_results"),
        model_type = names(modeling_results)[1],
        reverse = FALSE,
        top_n = NULL  #Subset to top_n genes AFTER significance filtering
    ) {
        model_results <- modeling_results[[model_type]]

        ## Keep only the genes present
        geneList_present <- lapply(gene_list, function(x) {
            x <- x[!is.na(x)]
            x[x %in% model_results$ensembl]
        })

        ## warn about low power for small geneLists
        geneList_length <- sapply(geneList_present, length)
        min_genes <- 25
        if (any(geneList_length < min_genes)) {
            warning(
                "Gene list with n < ",
                min_genes,
                " may have insufficent power for enrichment analysis: ",
                paste(
                    names(geneList_length)[geneList_length < 200],
                    collapse = " ,"
                )
            )
        }

        tstats <-
            model_results[, grep("[f|t]_stat_", colnames(model_results))]
        colnames(tstats) <-
            gsub("[f|t]_stat_", "", colnames(tstats))


        if (reverse) {
            tstats <- tstats * -1
            if (model_type == "pairwise") {
                colnames(tstats) <-
                    vapply(
                        strsplit(colnames(tstats), "-"),
                        function(x) {
                            paste(rev(x), collapse = "-")
                        },
                        character(1)
                    )
            } else if (model_type == "anova") {
                stop(
                    "reverse = TRUE does not work with model_type = anova since F-statistics cannot have negative values.",
                    call. = FALSE
                )
            }
        }

        fdrs <-
            model_results[, grep("fdr_", colnames(model_results))]

        ## Subset to top_n genes AFTER significance filtering
        if (!is.null(top_n)) {
            stopifnot(top_n > 0)

            top_idx <- unique(unlist(lapply(seq_len(ncol(
                tstats
            )), function(i) {
                sig_idx <- which(tstats[, i] > 0 & fdrs[, i] < fdr_cut)

                if (length(sig_idx) == 0)
                    return(integer(0))

                ordered <- sig_idx[order(tstats[sig_idx, i], decreasing = TRUE)]

                head(ordered, top_n)
            })))


            ## Subset everything consistently
            tstats <- tstats[top_idx, , drop = FALSE]
            fdrs <- fdrs[top_idx, , drop = FALSE]
            model_results <- model_results[top_idx, , drop = FALSE]
        }

        enrichTab <-
            do.call(
                rbind,
                lapply(seq(along.with = tstats), function(i) {
                    layer <- tstats[, i] > 0 & fdrs[, i] < fdr_cut
                    tabList <- lapply(geneList_present, function(g) {
                        table(
                            Set = factor(
                                model_results$ensembl %in% g,
                                c(FALSE, TRUE)
                            ),
                            Layer = factor(layer, c(FALSE, TRUE))
                        )
                    })

                    ## get list of genes
                    ensembl_list <- model_results$ensembl[layer]
                    gene_name_list <- model_results$gene[layer]

                    sig_geneList <- lapply(geneList_present, function(g) {
                        gene_name_list[ensembl_list %in% g]
                    })

                    enrichList <-
                        lapply(tabList, fisher.test, alternative = "greater")
                    o <- data.frame(
                        OR = vapply(enrichList, "[[", numeric(1), "estimate"),
                        Pval = vapply(enrichList, "[[", numeric(1), "p.value"),
                        test = colnames(tstats)[i],
                        NumSig = vapply(
                            tabList,
                            function(x) {
                                x[2, 2]
                            },
                            integer(1)
                        ),
                        SetSize = vapply(geneList_present, length, integer(1)),
                        GeneList = vapply(
                            sig_geneList,
                            function(x) {
                                paste0(x, collapse = ", ")
                            },
                            character(1)
                        ),
                        stringsAsFactors = FALSE
                    )
                    o$ID <- gsub(".odds ratio", "", rownames(o))
                    rownames(o) <- NULL
                    return(o)
                })
            )

        enrichTab$model_type <- model_type
        if (model_type == "enrichment" && reverse) {
            enrichTab$model_type <- "depletion"
        }
        enrichTab$fdr_cut <- fdr_cut

        enrichTab <- enrichTab[, c(
            'OR',
            'Pval',
            'test',
            'NumSig',
            'SetSize',
            'ID',
            'model_type',
            'fdr_cut',
            'GeneList'
        )]

        return(enrichTab)
    }

# load directories with our DEGs csv
#data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")
dir_pilot <- "/dcs04/lieber/lcolladotor/with10x_LIBD001/HumanPilot/Analysis/Layer_Guesses/"
dir_lit <- here("processed-data","06_differential_expression", "literature_files")
plot_dir <- here("plots", "06_differential_expression", "13_lit_ASD_genes")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
data_dir_SpD <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")

data_dir_vmf <- here("processed-data", "06_differential_expression", "09_GO","post_drop")

# Get the SLURM array task ID
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))

# test interactively :
task_id <- 3#2 #1 #3

# Define your groups in the order of SLURM array
groups <- c("NTC", "ASD", "postdrop")  # extend if more groups
pseudo_groups <- c("SpD_ctrl","SpD_asd", "SpD")
plot_groups <- c("NTC", "ASD", "bothDx")
# Pick the group for this task
group <- groups[task_id]
pseudo_group <- pseudo_groups[task_id]
plot_group <- plot_groups[task_id]

# Construct the file path dynamically
file_name <- paste0("modeling_results_", group, ".rds")
pseudo_file_name <- paste0("postdrop_spe_pseudobulk_only_", pseudo_group, ".rds")
plot_file_name <- paste0("modeling_asd_enrichment_OR_", plot_group, "_FDR05_n100.pdf")

modeling_results_asd <- readRDS(
    here(
        "processed-data",
        "04_spe_correct_cluster",
        "final_dataset",
        "07_model_pseudobulk",
        "BayesSpace_PCA_Harmony",
        file_name #"modeling_results_postdrop.rds" ##both Dx groups
    ))
# modeling_results_asd
names(modeling_results_asd)
# for bar plot rows
asd_layer <- readRDS(here(data_dir_SpD, pseudo_file_name))

vmf_results <- read_excel(here(data_dir_vmf, "i_vlmf_DGE_results_all.xlsx"))
colnames(vmf_results) <- sub("^vlmf_", "", colnames(vmf_results))
vmf_results$cluster <- factor(vmf_results$cluster, levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM"))

# split by layer cluster
vmf_list <- split(vmf_results, vmf_results$cluster)

# list elements follow the order of the factor levels
names(vmf_list)
# [1] "Vasc" "L1"   "L2"   "L3"   "L4"   "L5a"  "L5b"  "L6"   "SWM"  "DWM"

colnames(vmf_list$L5a)
# [1] "cluster"   "gene_id"   "gene_name" "gene_type" "logFC"     "AveExpr"   "t"
# "P.Value"   "adj.P.Val" "B"


## Adapted from https://github.com/LieberInstitute/spatialDLPFC/blob/53fcbf53ec3e03ac41083812695d62b678ea57e4/code/analysis/10_clinical_gene_set_enrichment/01_gene_sets_HumanPilot.R#L25-L74

##################################
## Satterstrom et al, Cell 2020 ##
##################################
asd_exome <- read_excel(file.path(dir_pilot, "/gene_sets/1-s2.0-S0092867419313984-mmc2.xlsx"),
    sheet = 2
)
asd_exome <- as.data.frame(asd_exome)
colnames(asd_exome)
## get ensembl IDs
asd_exome_geneList <- apply(asd_exome[,
        c("ASD53", "DDID49")], 2,
    function(x) {
        asd_exome$ensembl_gene_id[x == 1]
    }
)
names(asd_exome_geneList) <- gsub("_", ".", names(asd_exome_geneList))
names(asd_exome_geneList) <- paste0(
    "Gene_Satterstrom_",
    names(asd_exome_geneList)
)

asd_exome_enrichment <- gene_set_enrichment_top100(
    gene_list = asd_exome_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

###############
#### SFARI #####
###############
### SFARI 2026 ###
asd_sfari <- read.csv(here(dir_lit, "SFARI-Gene_genes_03-14-2026release_03-19-2026export.csv"))

colnames(asd_sfari)
## get gene names
asd_sfari_geneList <- list(
    Gene_SFARI_all = asd_sfari$ensembl.id,
    Gene_SFARI_high = asd_sfari$ensembl.id[asd_sfari$gene.score < 3],
    Gene_SFARI_syndromic = asd_sfari$ensembl.id[asd_sfari$syndromic == 1]
)

asd_sfari_enrichment <- gene_set_enrichment_top100(
    gene_list = asd_sfari_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

######################
## psychENCODE DEGs ##
######################
psychENCODE = as.data.frame(read_excel(file.path(dir_pilot,"gene_sets/aat8127_Table_S1.xlsx"), sheet = "DGE"))

pe_geneList = with(
    psychENCODE,
    list(DE_PE_ASD.Up = ensembl_gene_id[ASD.t.value > 0 & ASD.fdr < 0.05],
        DE_PE_ASD.Down = ensembl_gene_id[ASD.t.value < 0 & ASD.fdr < 0.05]
        )
)

pe_enrichment <- gene_set_enrichment_top100(
    gene_list = pe_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

####################
### TWAS ASD set ###
####################
## PE
twas_asd <- as.data.frame(read_excel(
    file.path(dir_pilot, "gene_sets/aat8127_Table_S4.xlsx"),
    sheet = "ASD.TWAS"
))
twas_asd$TWAS.FDR <- p.adjust(twas_asd$TWAS.P, "fdr")
twas_asd_geneList = list(
    TWAS_PE_ASD.Up = twas_asd$GeneID[twas_asd$TWAS.Z > 0 & twas_asd$TWAS.FDR < 0.05],
    TWAS_PE_ASD.Down = twas_asd$GeneID[twas_asd$TWAS.Z < 0 & twas_asd$TWAS.FDR < 0.05]
)

## warning Gene list with n < 25 may have insufficent power for enrichment analysis
twas_asd_enrichment <- gene_set_enrichment_top100(
    gene_list = twas_asd_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

##########################################
### DEGs from Molecular Cascades paper ###
##########################################
df_cluster_marker <- read.csv(here(dir_lit,"DATA_S1_CELLTYPE_DEG_FILTERED.csv"))
# correct column names
# use package nme to avoid conflicts
df_cluster_marker <- df_cluster_marker |> dplyr::rename(gene_name = gene, cell_type = `CELL.TYPE`)
df_cluster_marker |> count(cell_type)
# paper_counts <- read_xlsx(here(dir_lit, "recount_DEG.xlsx"))
# paper_counts <- paper_counts |> dplyr::rename(cell_type = `CELL TYPE`)
df_de_genes <- df_cluster_marker |>
    dplyr::filter(FDR_pVal_ASD_vs_CTL < 0.05 & abs(logFC_ASD_vs_CTL) >= 0.2 & pVal_ASD_vs_CTL < 0.001) |>
    distinct(gene_name, .keep_all = TRUE) ## additional criteria from github
df_de_genes |> count(cell_type)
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
 dim(spe)

rowdata_df <- as.data.frame(rowData(spe))
# remove invalid gene names (dates, numbers)
df_de_genes <- df_de_genes |>
    filter(!grepl("^[0-9/]+$", gene_name))
# remove isoforms
df_de_genes$gene_name <- gsub("\\..*", "", df_de_genes$gene_name)
df_de_genes <- df_de_genes |>
    distinct(gene_name, .keep_all = TRUE)

df_de_genes <- df_de_genes |> mutate(Regulation = ifelse(logFC_ASD_vs_CTL > 0, "Upregulated",
                             ifelse(logFC_ASD_vs_CTL < 0, "Downregulated", NA)))

# Match gene names and get corresponding gene IDs
df_de_genes_matched <- df_de_genes |>
    left_join(rowdata_df[, c("gene_name", "gene_id")], by = "gene_name")

length(df_de_genes_matched|>pull(gene_id)|>unique()) #3928
#df_de_genes_matched |> pull(gene_id)->unique()->count(cell_type)

Mol_Cascades <- list(
    Mol_Cas_Up = df_de_genes_matched |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    Mol_Cas_Down = df_de_genes_matched |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)

Mol_cascades_enrichment <- gene_set_enrichment_top100(
    gene_list = Mol_Cascades,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

##########################################
### DEGs from Broad Transcriptome 2022 ###
##########################################
whole_cortex <- read_xlsx(here(dir_lit, "41586_2022_5377_MOESM5_ESM.xlsx"), sheet = 2)
whole_cortex_geneList <- list(
    WholeCortex_ASD_Up = whole_cortex |> filter(WholeCortex_ASD_FDR<0.05 & WholeCortex_ASD_logFC >0) |> pull(ensembl_gene_id)|>unique(),
    WholeCortex_ASD_Down = whole_cortex |> filter(WholeCortex_ASD_FDR<0.05 & WholeCortex_ASD_logFC <0) |> pull(ensembl_gene_id)|>unique()
)

whole_cortex_enrichment <- gene_set_enrichment_top100(
    gene_list = whole_cortex_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)


##########################################
### DEGs from Zhang et.al 2023 ###
##########################################
ASD_subtype_I <- read_xlsx(here(dir_lit, "Zhang_et_al.xlsx"), sheet = 2)
ASD_subtype_I_geneList <- list(
    ASD_subtype_I_Up = ASD_subtype_I |> filter(`Change relative to other subtypes` == "up-regulated") |> pull(`Ensemble ID`)|>unique(),
    ASD_subtype_I_Down = ASD_subtype_I |> filter(`Change relative to other subtypes` == "down-regulated") |> pull(`Ensemble ID`)|>unique()
)

ASD_subtype_I_enrichment <- gene_set_enrichment_top100(
    gene_list = ASD_subtype_I_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

ASD_subtype_II <- read_xlsx(here(dir_lit, "Zhang_et_al.xlsx"), sheet = 3)
ASD_subtype_II_geneList <- list(
    ASD_subtype_II_Up = ASD_subtype_II |> filter(`Change relative to other subtypes` == "up-regulated") |> pull(`Ensemble ID`)|>unique(),
    ASD_subtype_II_Down = ASD_subtype_II |> filter(`Change relative to other subtypes` == "down-regulated") |> pull(`Ensemble ID`)|>unique()
)

ASD_subtype_II_enrichment <- gene_set_enrichment_top100(
    gene_list = ASD_subtype_II_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

ASD_subtype_III <- read_xlsx(here(dir_lit, "Zhang_et_al.xlsx"), sheet = 4)
ASD_subtype_III_geneList <- list(
    ASD_subtype_III_Up = ASD_subtype_III |> filter(`Change relative to other subtypes` == "up-regulated") |> pull(`Ensemble ID`)|>unique(),
    ASD_subtype_III_Down = ASD_subtype_III |> filter(`Change relative to other subtypes` == "down-regulated") |> pull(`Ensemble ID`)|>unique()
)

ASD_subtype_III_enrichment <- gene_set_enrichment_top100(
    gene_list = ASD_subtype_III_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)


##########################################
### L5a ###
##########################################
data_dir_vmf <- here("processed-data", "06_differential_expression", "03d_voomLmFit", "post_drop")
DEGs_vmf_5a <- read.csv(file = here(data_dir_vmf,"DEG_L5a_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_vmf_5a_geneList <- list(
    vmf_L5a_DEGs_Up = DEGs_vmf_5a |> filter(logFC >0) |> pull(gene_id)|>unique(),
    vmf_L5a_DEGs_Down = DEGs_vmf_5a |> filter(logFC <0) |> pull(gene_id)|>unique()
)
DEGs_vmf_5a_enrichment <- gene_set_enrichment_top100(
    gene_list = DEGs_vmf_5a_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

##########################################
### L4 ###
##########################################
DEGs_vmf_4 <- read.csv(file = here(data_dir_vmf,"DEG_L4_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_vmf_4_geneList <- list(
    vmf_L4_DEGs_Up = DEGs_vmf_4 |> filter(logFC >0) |> pull(gene_id)|>unique(),
    vmf_L4_DEGs_Down = DEGs_vmf_4 |> filter(logFC <0) |> pull(gene_id)|>unique()
)
DEGs_vmf_4_enrichment <- gene_set_enrichment_top100(
    gene_list = DEGs_vmf_4_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

##########################################
### L3 ###
##########################################
DEGs_vmf_3 <- read.csv(file = here(data_dir_vmf,"DEG_L3_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_vmf_3_geneList <- list(
    vmf_L3_DEGs_Up = DEGs_vmf_3 |> filter(logFC >0) |> pull(gene_id)|>unique(),
    vmf_L3_DEGs_Down = DEGs_vmf_3 |> filter(logFC <0) |> pull(gene_id)|>unique()
)
DEGs_vmf_3_enrichment <- gene_set_enrichment_top100(
    gene_list = DEGs_vmf_3_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

##########################################
### LA ###
##########################################
data_dir_LA <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
DEGs_LA <- read.csv(file = here(data_dir_LA,"Dx_only_FDR0.05.csv"), stringsAsFactors = FALSE)
DEGs_LA_geneList <- list(
    LA_DEGs_Up = DEGs_LA |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    LA_DEGs_Down = DEGs_LA |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)
DEGs_LA_enrichment <- gene_set_enrichment_top100(
    gene_list = DEGs_LA_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

##########################################
### unique vmf DEGs 1800 ###
##########################################
data_dir_vmf <- here("processed-data", "06_differential_expression", "09_GO","post_drop")
unique_vmf_DEGs <- read.csv(file = here(data_dir_vmf,"unique_dataset_DEGs_by_cluster.csv"), stringsAsFactors = FALSE)
unique_vmf_DEGs_geneList <- list(
    unique_vmf_DEGs_Up = unique_vmf_DEGs |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
    unique_vmf_DEGs_Down = unique_vmf_DEGs |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
)
unique_vmf_DEGs_enrichment <- gene_set_enrichment_top100(
    gene_list = unique_vmf_DEGs_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    fdr_cut = 0.05,
    top_n = 100
)

###############
### combine ###
###############
## gene list ##
enrichment_results = bind_rows(
	asd_sfari_enrichment,
	asd_exome_enrichment,
    pe_enrichment,
#	twas_asd_enrichment,
    Mol_cascades_enrichment,
    whole_cortex_enrichment,
    ASD_subtype_I_enrichment,
    ASD_subtype_II_enrichment,
    ASD_subtype_III_enrichment,
    DEGs_vmf_3_enrichment,
    DEGs_vmf_4_enrichment,
    DEGs_vmf_5a_enrichment,
    DEGs_LA_enrichment,
    unique_vmf_DEGs_enrichment

) ##include all domains

# create a lookup table with just the mapping
# lookup <- hp_k12 |>
#     select(cluster, layer_combo)

# join and replace the 'test' column
en_re <- enrichment_results #|>
    # left_join(lookup, by = c("test" = "cluster")) |>
    # mutate(test = layer_combo) |>
    # select(-layer_combo)
# Define the order
desired_order <- c("Vasc","L1","L2","L3","L4","L5a","L5b","L6","SWM","DWM")

# test' is a factor in that order
en_re$test <- factor(en_re$test, levels = desired_order)
## add bar plot annotations for number of enriched genes from layers
asd_layer #<- readRDS(here(data_dir_SpD, "postdrop_spe_pseudobulk_only_SpD.rds"))


sig_genes <- sig_genes_extract(
    modeling_results = modeling_results_asd,
    model_type = names(modeling_results_asd)[2],
    reverse = FALSE,#default
    sce_layer = asd_layer,
    n = nrow(asd_layer) #100
)
# join and replace the 'test' column
sig_gene_labels <- sig_genes #|>
    # left_join(lookup, by = c("test" = "cluster")) |>
    # mutate(test = layer_combo) |>
    # select(-layer_combo)

sig_gene_labels <- sig_gene_labels[sig_gene_labels$fdr < 0.05, ]
n_sig_model <- as.list(table(sig_gene_labels$test)) #for row barplots

## use spatialLIBD::gene_set_enrichment_plot()
unique(enrichment_results$ID)
nested_list = list(
	asd_sfari_geneList,
	asd_exome_geneList,
    pe_geneList,
	#twas_asd_geneList,
    Mol_Cascades,
    whole_cortex_geneList,
    ASD_subtype_I_geneList,
    ASD_subtype_II_geneList,
    ASD_subtype_III_geneList,
    DEGs_vmf_3_geneList,
    DEGs_vmf_4_geneList,
    DEGs_vmf_5a_geneList,
    DEGs_LA_geneList,
    unique_vmf_DEGs_geneList
)
flat_list <- unlist(nested_list, recursive = FALSE)
p <- gene_set_enrichment_plot(
    enrichment = en_re,
    plot_SetSize_bar = TRUE,
    gene_list_length = lapply(flat_list, length),
    model_sig_length = n_sig_model,
    # PThresh = 3,
    # ORcut = 2
)
class(p)
# [1] "Heatmap"
# attr(,"package")
# [1] "ComplexHeatmap"
plot_file <- file.path(plot_dir, plot_file_name) #nAll
pdf(file = plot_file, width = 12, height = 8)
print(p)
dev.off()






# ## Adapted from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/gene_set_enrichment.R
# ## utility file for 13_compare_literature_ASD_genes.R to get OR for ASD DEGs
#
# library("spatialLIBD")
# library("ggplot2")
# library("readxl")
# library("tidyverse")
# library("tibble")
# library("UpSetR")
# library("ComplexHeatmap")
# library("ggvenn")
# library("here")
# library("sessioninfo")
#
# data_dir_vmf <- here("processed-data", "06_differential_expression", "09_GO","post_drop")
#
# modeling_results_asd <- readRDS(
#     here(
#         "processed-data",
#         "04_spe_correct_cluster",
#         "final_dataset",
#         "07_model_pseudobulk",
#         "BayesSpace_PCA_Harmony",
#         "modeling_results_postdrop.rds"
#     ))
# # modeling_results_asd
# names(modeling_results_asd)
# # HumanPilot
# modeling_results <- fetch_data(type = "modeling_results")
# names(modeling_results)
# sig_genes_asd_k11 <- sig_genes_extract(
#     n = 100,
#     modeling_results = modeling_results_asd,
#     model_type = names(modeling_results)[2], ### use results from ASD dataset
#     reverse = FALSE,
#     sce_layer = fetch_data(type = "sce_layer")
# )
# write.csv(sig_genes_asd_k11,
#     here(data_dir_vmf, "sig_genes_asd_postdrop.csv"),row.names = FALSE)
#
# vmf_results <- read_excel(here(data_dir_vmf, "i_vlmf_DGE_results_all.xlsx"))
# colnames(vmf_results) <- sub("^vlmf_", "", colnames(vmf_results))
# vmf_results$cluster <- factor(vmf_results$cluster, levels = c("Vasc", "L1", "L2", "L3", "L4", "L5a", "L5b", "L6", "SWM", "DWM"))
#
# # split by layer cluster
# vmf_list <- split(vmf_results, vmf_results$cluster)
#
# # list elements follow the order of the factor levels
# names(vmf_list)
# # [1] "Vasc" "L1"   "L2"   "L3"   "L4"   "L5a"  "L5b"  "L6"   "SWM"  "DWM"
#
# colnames(vmf_list$L5a)
# # [1] "cluster"   "gene_id"   "gene_name" "gene_type" "logFC"     "AveExpr"   "t"
# # "P.Value"   "adj.P.Val" "B"
#
# dir_lit <- here("processed-data","06_differential_expression", "literature_files")
#
# # de_results_file_6_k12 <- file.path(input_dir, paste0("de_results_6_k12.rds"))
# # de_results_6_k12 <- readRDS(de_results_file_6_k12)
# # de_results_6_k12 ## Model 6 interaction coefficent: diagnosis*expr_chrM_ratio
# # # List of length 12
# # # names(12): Sp12D01 Sp12D02 Sp12D03 Sp12D04 ... Sp12D09 Sp12D10 Sp12D11 Sp12D12
# # colnames(de_results_6_k12$Sp12D08)
# # #  [1] "source"       "type"         "gene_id"      "gene_version" "gene_name"
# # #  [6] "gene_type"    "gene_search"  "logFC"        "logCPM"       "F"
# # # [11] "PValue"       "FDR"
#
# gene_set_enrichment_DE <- function(gene_list,
#                                    fdr_cut = 0.1,
#                                    de_results,
#                                    domain, # = "Sp12D08",
#                                    reverse = FALSE) {
#   if (!domain %in% names(de_results)) {
#     stop("Selected domain not found in de_results list")
#   }
#
#   domain_df <- de_results[[domain]]
#
#   # Use FDR if exists, otherwise fall back to adj.P.Val
#   if ("FDR" %in% colnames(domain_df)) {
#     fdr_col <- domain_df$FDR
#   } else if ("adj.P.Val" %in% colnames(domain_df)) {
#     fdr_col <- domain_df$adj.P.Val
#   } else {
#     stop("No FDR or adj.P.Val column found in domain_df")
#   }
#
#   ## Keep only the genes present in domain_df
#   geneList_present <- lapply(gene_list, function(x) {
#     x <- x[!is.na(x)]
#     x[x %in% domain_df$gene_id]
#   })
#
#   ## warn about low power for small geneLists
#   geneList_length <- sapply(geneList_present, length)
#   min_genes <- 25
#   if (any(geneList_length < min_genes)) {
#     warning(
#       "Gene list with n < ",
#       min_genes,
#       " may have low power: ",
#       paste(names(geneList_length)[geneList_length < min_genes], collapse = ", ")
#     )
#   }
#
#   ## Select direction: reverse = TRUE for downregulated
#   if (reverse) {
#     sig_genes <- fdr_col < fdr_cut & domain_df$logFC < 0  # downregulated
#   } else {
#     sig_genes <- fdr_col < fdr_cut & domain_df$logFC > 0  # upregulated
#   }
#
#   ## Fisher’s test for each gene set
#   tabList <- lapply(geneList_present, function(g) {
#     table(
#       Set = factor(domain_df$gene_id %in% g, c(FALSE, TRUE)),
#       Sig = factor(sig_genes, c(FALSE, TRUE))
#     )
#   })
#
#   enrichList <- lapply(tabList, fisher.test, alternative = "greater")
#
#   enrichTab <- data.frame(
#     OR = vapply(enrichList, `[[`, numeric(1), "estimate"),
#     Pval = vapply(enrichList, `[[`, numeric(1), "p.value"),
#     NumSig = vapply(tabList, function(x) x[2, 2], integer(1)),
#     SetSize = vapply(geneList_present, length, integer(1)),
#     test = domain,
#     DEG_regulation = ifelse(reverse, "downregulated", "upregulated"),
#     fdr_cut = fdr_cut,
#     ID = names(geneList_present),
#     stringsAsFactors = FALSE
#   )
#
#   rownames(enrichTab) <- NULL
#   return(enrichTab)
# }
#
# # # to look at just 1 domain of interest:
# # gene_set_enrichment_DE(
# #     gene_list = asd_sfari_geneList,
# #     de_results = de_results_6_k12,
# #     domain = "Sp12D08"
# # )
# asd_sfari_enrichment_DE_up <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#         gene_list = asd_sfari_geneList,
#         de_results = vmf_list,
#         domain = cluster#Sp12D08"
#     )
#     return(result)
# }))
#
# asd_sfari_enrichment_DE_down <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#         gene_list = asd_sfari_geneList,
#         de_results = vmf_list,
#         domain = cluster,#Sp12D08",
#         reverse = TRUE
#     )
#     return(result)
# }))
#
# asd_exome_enrichment_DE_up <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#     gene_list = asd_exome_geneList,
#     de_results = vmf_list,
#     domain = cluster#"Sp12D08"
# )
#     return(result)
# }))
# asd_exome_enrichment_DE_down <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#     gene_list = asd_exome_geneList,
#     de_results = vmf_list,
#     domain = cluster,
#     reverse = TRUE
# )
#     return(result)
# }))
#
# pe_enrichment_DE_up <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#     gene_list = pe_geneList,
#     de_results = vmf_list,
#     domain = cluster
# )
#     return(result)
# }))
# pe_enrichment_DE_down <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#     gene_list = pe_geneList,
#     de_results = vmf_list,
#     domain = cluster,
#     reverse = TRUE
# )
#     return(result)
# }))
#
# ## warning Gene list with n < 25 may have insufficent power for enrichment analysis
# twas_asd_enrichment_DE_up <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#     gene_list = twas_asd_geneList,
#     de_results = vmf_list,
#     domain = cluster #"Sp12D08"
# )
#     return(result)
# }))
#
# twas_asd_enrichment_DE_down <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#     gene_list = twas_asd_geneList,
#     de_results = vmf_list,
#     domain = cluster,
#     reverse = TRUE
# )
#     return(result)
# }))
#
# # df_sham_ecs_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
# #     result <- gene_set_enrichment_DE(
# #     gene_list = df_sham_ecs_geneList,
# #     de_results = de_results_6_k12,
# #     domain = domain
# # )
# #     return(result)
# # }))
# # df_sham_ecs_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
# #     result <- gene_set_enrichment_DE(
# #     gene_list = df_sham_ecs_geneList,
# #     de_results = de_results_6_k12,
# #     domain = domain,
# #     reverse = TRUE
# # )
# #     return(result)
# # }))
# #
# # df_tyssowki_args_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
# #     result <- gene_set_enrichment_DE(
# #     gene_list = df_tyssowki_args_geneList,
# #     de_results = de_results_6_k12,
# #     domain = domain
# # )
# #     return(result)
# # }))
# # df_tyssowki_args_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
# #     result <- gene_set_enrichment_DE(
# #     gene_list = df_tyssowki_args_geneList,
# #     de_results = de_results_6_k12,
# #     domain = domain,
# #     reverse = TRUE
# # )
# #     return(result)
# # }))
#
# spe_original <- HDF5Array::loadHDF5SummarizedExperiment(here(
#     "processed-data",
#     "04_spe_correct_cluster",
#     "final_dataset",
#     "spe_ASD"
# ))
# message("Column names in spe:")
# colnames(colData(spe_original))
#
# ## drop image data for pseudobulked objects
# spatialCoords(spe_original) <- NULL
# imgData(spe_original) <- NULL
#
# #make a cope of original spe.
# spe <- spe_original
# spe <- spe[, spe$BayesSpace_PCA_Harmony_k11 != "Sp11D01"]
# ncol(spe_original)
# ncol(spe)
#  dim(spe)
# df_cluster_marker <- read.csv(here(dir_lit,"DATA_S1_CELLTYPE_DEG_FILTERED.csv"))
# # correct column names
# # use package nme to avoid conflicts
# df_cluster_marker <- df_cluster_marker |> dplyr::rename(gene_name = gene, cell_type = `CELL.TYPE`)
# df_cluster_marker |> count(cell_type)
#
# df_de_genes <- df_cluster_marker |>
#     dplyr::filter(FDR_pVal_ASD_vs_CTL < 0.05 & abs(logFC_ASD_vs_CTL) >= 0.2 & pVal_ASD_vs_CTL < 0.001) |>
#     distinct(gene_name, .keep_all = TRUE) ## additional criteria from github
# df_de_genes |> count(cell_type)
# rowdata_df <- as.data.frame(rowData(spe))
# # remove invalid gene names (dates, numbers)
# df_de_genes <- df_de_genes |>
#     filter(!grepl("^[0-9/]+$", gene_name))
# # remove isoforms
# df_de_genes$gene_name <- gsub("\\..*", "", df_de_genes$gene_name)
# df_de_genes <- df_de_genes |>
#     distinct(gene_name, .keep_all = TRUE)
#
# df_de_genes <- df_de_genes |> mutate(Regulation = ifelse(
#     logFC_ASD_vs_CTL > 0,
#     "Upregulated",
#     ifelse(logFC_ASD_vs_CTL < 0, "Downregulated", NA)
# ))
#
# # Match gene names and get corresponding gene IDs
# df_de_genes_matched <- df_de_genes |>
#     left_join(rowdata_df[, c("gene_name", "gene_id")], by = "gene_name")
#
# length(df_de_genes_matched|>pull(gene_id)|>unique()) #3928
# #df_de_genes_matched |> pull(gene_id)->unique()->count(cell_type)
#
# Mol_Cascades <- list(
#     Mol_Cas_Up = df_de_genes_matched |> filter(Regulation == "Upregulated") |> pull(gene_id)|>unique(),
#     Mol_Cas_Down = df_de_genes_matched |> filter(Regulation == "Downregulated") |> pull(gene_id)|>unique()
# )
# Mol_Cascades_enrichment_DE_up <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#         gene_list = Mol_Cascades,
#         de_results = vmf_list,
#         domain = cluster#Sp12D08"
#     )
#     return(result)
# }))
#
# Mol_Cascades_enrichment_DE_down <- do.call(rbind, lapply(names(vmf_list), function(cluster) {
#     result <- gene_set_enrichment_DE(
#         gene_list = Mol_Cascades,
#         de_results = vmf_list,
#         domain = cluster,#Sp12D08",
#         reverse = TRUE
#     )
#     return(result)
# }))
#
# DE_enrichment_results = bind_rows(
# 	asd_sfari_enrichment_DE_up,
#     asd_sfari_enrichment_DE_down,
# 	asd_exome_enrichment_DE_up,
#     asd_exome_enrichment_DE_down,
#     pe_enrichment_DE_up,
#     pe_enrichment_DE_down,
# 	#twas_asd_enrichment_DE_up, ## check for duplicacy
#     #twas_asd_enrichment_DE_down,
#     # df_sham_ecs_enrichment_DE_up,
#     # df_sham_ecs_enrichment_DE_down,
#     # df_tyssowki_args_enrichment_DE_up,
#     # df_tyssowki_args_enrichment_DE_down,
#     Mol_Cascades_enrichment_DE_up,
#     Mol_Cascades_enrichment_DE_down
# )
# # create a lookup table with just the mapping
# lookup <- hp_k11 |>
#     select(cluster, layer_combo)
#
# # join and replace the 'test' column
# DE_en_re <- DE_enrichment_results |>
#     left_join(lookup, by = c("test" = "cluster")) |>
#     mutate(test = layer_combo) |>
#     select(-layer_combo)
# # DE_en_re <- DE_enrichment_results |>
# #     dplyr::mutate(row_id = paste(ID, test, sep = "_"))
# # DE_en_re <- DE_enrichment_results |>
# #     dplyr::mutate(ID = paste(ID, test, sep = "_"))
# unique(DE_enrichment_results$ID)
# unique(DE_en_re$ID)
# nested_list = list(
# 	asd_sfari_geneList,
# 	asd_exome_geneList,
#     pe_geneList,
# 	#twas_asd_geneList, ## check for duplicacy
#     # df_sham_ecs_geneList,
#     # df_tyssowki_args_geneList #,
#     Mol_Cascades
# )
# flat_list <- unlist(nested_list, recursive = FALSE)
#
# p_up <- gene_set_enrichment_plot(
#     enrichment = filter(DE_en_re, DEG_regulation == "upregulated"),
#     plot_SetSize_bar = TRUE,
#     gene_list_length = lapply(flat_list, length)
# )
#
# p_down <- gene_set_enrichment_plot(
#     enrichment = filter(DE_en_re, DEG_regulation == "downregulated"),
#     plot_SetSize_bar = TRUE,
#     gene_list_length = lapply(flat_list, length)
# )
#
# plot_file <- file.path(plot_dir, "update_DE_asd_enrichment_OR.pdf")
# pdf(file = plot_file, width = 8, height = 8)
# print(p_up)
# print(p_down)
# dev.off()
#
# ###########################################################################
#
# # ## using source code from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/gene_set_enrichment.R to print the 2x2 tables used for calculating odds ratio
# # my_gene_set_enrichment <- function(
# #     gene_list,
# #     fdr_cut = 0.1,
# #     modeling_results = fetch_data(type = "modeling_results"),
# #     model_type = names(modeling_results)[1],
# #     reverse = FALSE,
# #     return_tables = FALSE   ### NEW argument
# # ) {
# #     model_results <- modeling_results[[model_type]]
# #
# #     ## Keep only the genes present
# #     geneList_present <- lapply(gene_list, function(x) {
# #         x <- x[!is.na(x)]
# #         x[x %in% model_results$ensembl]
# #     })
# #
# #     geneList_length <- sapply(geneList_present, length)
# #     min_genes <- 25
# #     if (any(geneList_length < min_genes)) {
# #         warning(
# #             "Gene list with n < ",
# #             min_genes,
# #             " may have insufficent power for enrichment analysis: ",
# #             paste(names(geneList_length)[geneList_length < 200], collapse = " ,")
# #         )
# #     }
# #
# #     tstats <- model_results[, grep("[f|t]_stat_", colnames(model_results))]
# #     colnames(tstats) <- gsub("[f|t]_stat_", "", colnames(tstats))
# #
# #     if (reverse) {
# #         tstats <- tstats * -1
# #         if (model_type == "pairwise") {
# #             colnames(tstats) <- vapply(strsplit(colnames(tstats), "-"), function(x) {
# #                 paste(rev(x), collapse = "-")
# #             }, character(1))
# #         } else if (model_type == "anova") {
# #             stop("reverse = TRUE does not work with model_type = anova",
# #                 call. = FALSE)
# #         }
# #     }
# #
# #     fdrs <- model_results[, grep("fdr_", colnames(model_results))]
# #
# #     # To store all tables
# #     all_tables <- list()
# #
# #     enrichTab <- do.call(rbind, lapply(seq_along(tstats), function(i) {
# #         layer <- tstats[, i] > 0 & fdrs[, i] < fdr_cut
# #         tabList <- lapply(geneList_present, function(g) {
# #             table(
# #                 Set = factor(model_results$ensembl %in% g, c(FALSE, TRUE)),
# #                 Layer = factor(layer, c(FALSE, TRUE))
# #             )
# #         })
# #
# #         ##### Save tables
# #         all_tables[[colnames(tstats)[i]]] <<- tabList ##global save
# #
# #         enrichList <- lapply(tabList, fisher.test, alternative = "greater")
# #         o <- data.frame(
# #             OR = vapply(enrichList, "[[", numeric(1), "estimate"),
# #             Pval = vapply(enrichList, "[[", numeric(1), "p.value"),
# #             test = colnames(tstats)[i],
# #             NumSig = vapply(tabList, function(x)
# #                 x[2, 2], integer(1)),
# #             SetSize = vapply(geneList_present, length, integer(1)),
# #             stringsAsFactors = FALSE
# #         )
# #         o$ID <- gsub(".odds ratio", "", rownames(o))
# #         rownames(o) <- NULL
# #         return(o)
# #     }))
# #
# #     enrichTab$model_type <- model_type
# #     if (model_type == "enrichment" && reverse) {
# #         enrichTab$model_type <- "depletion"
# #     }
# #     enrichTab$fdr_cut <- fdr_cut
# #
# #     # Return raw tables
# #     if (return_tables) {
# #         return(list(results = enrichTab, tables = all_tables))
# #     } else {
# #         return(enrichTab)
# #     }
# # }
# #
# #
# # my_asd_sfari_enrichment <- my_gene_set_enrichment(
# #     gene_list = asd_sfari_geneList,
# #     modeling_results = modeling_results_asd,
# #     model_type = "enrichment",
# #     return_tables = TRUE
# # )
#  ## use case example for spatialLIBD::gene_set_enrichment()
#
# ########################################################
# ### ASD DEGS
# ## #TODO
#
#
