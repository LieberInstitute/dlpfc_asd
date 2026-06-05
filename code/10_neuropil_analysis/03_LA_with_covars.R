library("spatialLIBD")
library("scater")
library("tidyr")
library("tidyverse")
library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")

#### Set up dirs ####
input_dir <- here("processed-data", "10_neuropil_analysis", "01_pseudobulk_neu_postdrop")
data_dir <-  here("processed-data", "10_neuropil_analysis", "03_LA_with_covars")
    
#### load pseudobulk objects ####
summed_k <-readRDS(input_dir, sprintf("summed_k_neuropil.rds"))
keep_layers <- c("L1","L2","L3","L4","L5a","L5b","L6")
spe_pseudo <- summed_k[, summed_k$layer %in% keep_layers]


rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group = spe_pseudo$layer)
spe_pseudo <- spe_pseudo[rowData(spe_pseudo)$high_expr_group_sample_id==T & rowData(spe_pseudo)$high_expr_group_cluster==T,]
message("dimenssions: revised genes, recalculated on filtered samples")
dim(spe_pseudo) ##9207  128

with(rowData(spe_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(spe_pseudo)[rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster]

spe_pseudo <- spe_pseudo[spe_keep.genes, ]
dim(spe_pseudo)  #[1] 8097  106  when dropping the vas and WM first
##9207  128

# > table(spe_pseudo$diagnosis, spe_pseudo$Layer)

  #         Vasc L1 L2 L3 L4 L5a L5b L6 SWM DWM
  # Control    0  8  8  8  8   6   7  7   0   0
  # Autism     0  7  8  8  8   7   8  8   0   0
# > tapply(colSums(counts(spe_pseudo)), spe_pseudo$diagnosis, summary)
spe_pseudo$Layer <- droplevels(spe_pseudo$Layer)
table(spe_pseudo$diagnosis, spe_pseudo$Layer)

# Add gene IDs and names safely
gene_map <- data.frame(
    gene_id = rownames(spe_pseudo),
    gene_name = rowData(spe_pseudo)$gene_name
)

#make DGE
dge_pseudo = DGEList(counts(spe_pseudo))
dge_pseudo <- calcNormFactors(dge_pseudo)


message("only diagnosis model")
dx_mod <- model.matrix(
    ~ 0 + diagnosis + Layer +sample_processing+nspots+age+RIN,
    colData(spe_pseudo)
)
stopifnot(is.fullrank(dx_mod))

cat("\nvoom applied = TRUE\n")
y = voom(dge_pseudo, dx_mod, plot=F)
corfit <- duplicateCorrelation(y, block = colData(spe_pseudo)$sample_id)
corfit$consensus.correlation # 0.2505339;  default is 0.75
fit <- lmFit(y, block = colData(spe_pseudo)$sample_id, correlation = corfit$consensus.correlation)
colnames(coef(fit))

contr <- makeContrasts(diagnosisAutism - diagnosisControl, levels = colnames(coef(fit)))
contr
fit2 <- contrasts.fit(fit, contr)
eb <- eBayes(fit2, trend = TRUE)
tt <- topTable(eb, number = Inf, sort.by = "none")
tt$gene_id <- rownames(tt)
tt <- merge(tt, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)
saveRDS(tt, file = here(data_dir, "tt_diagnosis_only.rds"))

topTable(eb, number = 20)
res <- decideTests(eb)
summary(res)

top_int <- topTable(eb,
    coef = "diagnosisAutism - diagnosisControl",
    number = Inf,
    sort.by = "P")

top_int$gene_id <- rownames(top_int)
top_int <- merge(top_int, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)

# Filter significant genes directly using adj.P.Val
res_sig <- subset(top_int, adj.P.Val < 0.05)

# Add regulation column
res_sig$Regulation <- ifelse(
  res_sig$logFC > 0, "Upregulated",
  ifelse(res_sig$logFC < 0, "Downregulated", "no_change")
)

# Reorder columns
res_sig <- res_sig[, c(
  "gene_id", "gene_name", "Regulation", "logFC", "P.Value", "adj.P.Val",
  "t", "AveExpr", "B"
)]

# Save
write.csv(res_sig, here(data_dir,"Dx_only_FDR0.05.csv"), row.names = FALSE)


##############################
##check overlap with LAM DEGs
##############################
neu_degs <- read.csv(here(data_dir,"Dx_only_FDR0.05.csv"))

neu_degs |> count(Regulation)
#      Regulation   n
# 1 Downregulated 126
# 2   Upregulated  26

data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","post_drop")
LA_DEGs = read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))

length(intersect(neu_degs$gene_id, LA_DEGs$gene_id)) #[1] 19

overlap_df <- neu_degs |>
    inner_join(LA_DEGs,
        by = "gene_id",
        suffix = c(".neu", ".lam"))

overlap_df |>
    distinct(gene_id, gene_name.neu) |>
    arrange(gene_name.neu)

overlap_summary <- overlap_df |>
    select(
        gene_id,
        gene_name = gene_name.neu,
        Regulation_neu = Regulation.neu,
        Regulation_lam = Regulation.lam,
        logFC_neu = logFC.neu,
        logFC_lam = logFC.lam,
        adj.P.Val_neu = adj.P.Val.neu,
        adj.P.Val_lam = adj.P.Val.lam
    ) ##19 

overlap_summary |>
    mutate(match_status = case_when(
        is.na(Regulation_neu) | is.na(Regulation_lam) ~ "NA",
        Regulation_neu == Regulation_lam ~ "Match", 
        FALSE ~ "Mismatch"
  )) |>
  count(match_status)

overlap_df |> count(Regulation.neu)
#   Regulation.neu  n
# 1  Downregulated 18
# 2    Upregulated  1

write.csv(
    overlap_summary,
    file = file.path(data_dir, "overlap_neu_LAM.csv"),
    row.names = FALSE
)


full_df <- neu_degs |>
    select(
        gene_id,
        gene_name.neu = gene_name,
        Regulation_neu = Regulation,
        logFC_neu = logFC,
        adj.P.Val_neu = adj.P.Val
    ) |>
    full_join(
        LA_DEGs |>
            select(
                gene_id,
                gene_name.lam = gene_name,
                Regulation_lam = Regulation,
                logFC_lam = logFC,
                adj.P.Val_lam = adj.P.Val
            ),
        by = "gene_id"
    )

full_df <- full_df |>
    mutate(
        Regulation_neu = trimws(as.character(Regulation_neu)),
        Regulation_lam = trimws(as.character(Regulation_lam)),
        
        match_status = case_when(
            is.na(Regulation_neu) & is.na(Regulation_lam) ~ "NA_both_missing",
            is.na(Regulation_neu) ~ "Only_LAM",
            is.na(Regulation_lam) ~ "Only_NEU",
            Regulation_neu == Regulation_lam ~ "Match",
            TRUE ~ "Mismatch"
        )
    )
full_df |> count(match_status)
#   match_status   n
# 1        Match  19
# 2     Only_LAM 101
# 3     Only_NEU 133

write.csv(
    full_df,
    file = file.path(data_dir, "neu_LAM_degs_comparison_full.csv"),
    row.names = FALSE
)

message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
