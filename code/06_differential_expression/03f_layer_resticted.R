## Adapted from Jacqui's code:https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/07_dx_DE/01_layer-adjusted.r#L17
# Step 1: pseudobulk: https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/06_pseudobulk/Seurat/01_create_pseudobulk.r#L60
## Goes with default values
#spe_pseudo <- aggregateAcrossCells(spe, ids=colData(spe)[,c("sample_id","seurat_pc20")], statistics="sum", store.number="nspots", use.assay.type="counts")
## using my pseudobulked object for final dataset using aggregateAcrossCells()

#### Load Libraries ######
library("SpatialExperiment")
library("SingleCellExperiment")
library("tidyverse")
library("scuttle")
library("here")
library("sessioninfo")


#### Set up directories ####
input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data", "final_dataset")
data_dir <- here("processed-data", "06_differential_expression", "03f_layer_adjusted", "final_dataset")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)
plot_dir <- here("plots", "06_differential_expression", "03f_layer_adjusted", "final_dataset")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
spe_pseudo <- readRDS(here(file.path(input_dir, "final_dataset_summed_k11.rds"))) #already dropped spatial coords and images
dim(spe_pseudo)##18019   176

colData(spe_pseudo)$BayesSpace <- as.character(colData(spe_pseudo)$BayesSpace)
colData(spe_pseudo)$BayesSpace <- factor(gsub("L5/4~Sp11D07", "L5_4~Sp11D07", colData(spe_pseudo)$BayesSpace))
spe_pseudo$BayesSpace <- gsub("~", "_", spe_pseudo$BayesSpace) #syntactically valid names
table(spe_pseudo$BayesSpace)
# clusters <- levels(spe_pseudo$BayesSpace)
# names(clusters) <- clusters

## were are not using PC as covariate

#revised genes, recalculated on filtered samples
rowData(spe_pseudo)$high_expr_group_sample_id2 <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster2 <- filterByExpr(spe_pseudo, group = spe_pseudo$BayesSpace)
spe_pseudo <- spe_pseudo[rowData(spe_pseudo)$high_expr_group_sample_id2==T & rowData(spe_pseudo)$high_expr_group_cluster2==T,]
dim(spe_pseudo) ##14177   176

#make DGE
dge_pseudo = DGEList(counts(spe_pseudo))
dge_pseudo <- calcNormFactors(dge_pseudo)

dx = spe_pseudo$diagnosis
clus = spe_pseudo$BayesSpace
group = interaction(dx, clus)
table(group) # 22 combinations

#group = interaction(spe_pseudo$condition, spe_pseudo$sex)
# here it would be a linear model in our case; all male samples.
dx_mod <- model.matrix(
  ~ 0 + group + expr_chrM_ratio + nspots + age + RIN,
  colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_processing)
corfit$consensus # 0.45485574;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_processing, correlation = corfit$consensus)
colnames(coef(fit))


##helper function : https://github.com/LieberInstitute/spatialDLPFC_mdd_bpd/blob/a5565ae67eb3060b4b9bc01e751f8941f66cafed/code/07_dx_DE/custom_functions.r#L18-L55
groupContrasts <- function(.fit_results, .comparisons, add_covar=NULL, return_contrasts=FALSE) {
  # Create empty contrast matrix
  cont_mtx <- matrix(
    0,
    nrow = ncol(coef(.fit_results)),
    ncol = length(.comparisons),
    dimnames = list(colnames(coef(.fit_results)), .comparisons)
  )

  for(i in .comparisons) {
    # Split the string by "_"
    seg <- unlist(strsplit(i, "_"))

    if(length(seg) == 1) {
      # simple contrast like "Autism-Control"
      dx_refer <- unlist(strsplit(seg, "\\."))[[1]]
      dx_compare <- unlist(strsplit(seg, "\\."))[[2]]
      cont_mtx[grep(dx_refer, rownames(cont_mtx)), i] <- -1
      cont_mtx[grep(dx_compare, rownames(cont_mtx)), i] <- 1
    } else {
      # contrast with cluster/domain
      dx <- seg[grepl("\\.", seg)]
      dx_refer <- unlist(strsplit(dx, "\\."))[[1]]
      dx_compare <- unlist(strsplit(dx, "\\."))[[2]]
      clus <- paste(seg[!grepl("\\.", seg)], collapse=".")
      clus <- gsub("dot", "\\.", clus)   # swap placeholder
      cont_mtx[grep(paste(dx_refer, clus, sep="."), rownames(cont_mtx)), i] <- -1
      cont_mtx[grep(paste(dx_compare, clus, sep="."), rownames(cont_mtx)), i] <- 1
    }
  }

  # add covariates you care about
  if(!is.null(add_covar)) {
    for(j in add_covar) {
      cont_mtx <- cbind(cont_mtx, "tmp" = 0)
      colnames(cont_mtx)[ncol(cont_mtx)] <- j
      cont_mtx[j, j] <- 1
    }
  }

  if(return_contrasts) return(cont_mtx)
  contrasts.fit(.fit_results, cont_mtx)
}


domains <- unique(spe_pseudo$BayesSpace)
# comparisons <- c("groupControl.groupAutism")
# names(comparisons) <- domains
comparisons_full <- paste0("groupControl.", domains, "_groupAutism.", domains)
names(comparisons_full) <- domains

eb <- eBayes(
  groupContrasts(fit, comparisons_full, add_covar = c("nspots","age","expr_chrM_ratio","RIN")),
  trend = TRUE
)


getTopTable <- function(eBayes_results, .coef, coef_name=NA) {
  t1 <- topTable(eBayes_results, coef=.coef, number=Inf)
  if(!is.na(coef_name)) t1$coef <- coef_name
  t1$gene_id <- rownames(t1)
  t1$gene_name <- rowData(spe_pseudo)[rownames(t1), "gene_name"]
  rownames(t1) <- NULL
  return(t1)
}
#
# out <- getTopTable(eb, .coef = "groupControl.groupAutism", coef_name = "Autism_vs_Control")

######### TODO #######
clusTopTable <- function(.eBayes_results, cluster=NA, add_covar=NULL) {
  cnames <- colnames(coef(.eBayes_results))
  if(!is.null(add_covar)) cnames <- setdiff(cnames, add_covar)

  if(!is.na(cluster)) {
    # fix: match domain after dot at end
    pattern <- paste0("\\.", cluster, "$")
    cnames <- grep(pattern, cnames, value=TRUE)
  }

  resList <- lapply(cnames, function(x) {
    t1 <- getTopTable(.eBayes_results, .coef=x, coef_name=x)
    t1$coef <- x
    t1$cluster <- cluster
    t1$group <- "Autism_vs_Control"
    return(t1)
  })

  tmp <- do.call(rbind, resList)
  return(tmp)
}

names(domains) <- domains
clus.resList <- lapply(names(domains), function(x) {
  clusTopTable(eb, cluster=x, add_covar=c("nspots","age","expr_chrM_ratio","RIN"))
})

out_all <- do.call(rbind, clus.resList)
head(out_all)
