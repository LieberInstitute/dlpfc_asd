library("spatialLIBD")
library("scater")
library("tidyr")
library("tidyverse")
library("data.table")
library("edgeR")
library("limma")
library("SingleCellExperiment")

#### Set up dirs ####
input_dir <- here("processed-data", "10_neuropil_analysis", "01_pseudobulk")
data_dir <-  here("processed-data", "10_neuropil_analysis", "03_LA_with_covars")
    
#### load pseudobulk objects ####
summed_k <-readRDS(here(input_dir, "summed_k_neuropil.rds"))
keep_layers <- c("L1","L2","L3","L4","L5","L6")
spe_pseudo <- summed_k[, summed_k$layer %in% keep_layers] #18019 79 


rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group = spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group = spe_pseudo$layer)
spe_pseudo <- spe_pseudo[rowData(spe_pseudo)$high_expr_group_sample_id==T & rowData(spe_pseudo)$high_expr_group_cluster==T,]
message("dimenssions: revised genes, recalculated on filtered samples")
dim(spe_pseudo) ##8256   95

with(rowData(spe_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))
spe_keep.genes = rownames(spe_pseudo)[rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster]

spe_pseudo <- spe_pseudo[spe_keep.genes, ]
dim(spe_pseudo)  #[1] 8097  106  when dropping the vas and WM first
##8256   95

# > table(spe_pseudo$diagnosis, spe_pseudo$Layer)

  #         Vasc L1 L2 L3 L4 L5 L6 SWM DWM
  # Control    0  8  8  8  8  8  7   0   0
  # Autism     0  8  8  8  8  8  8   0   0
# > tapply(colSums(counts(spe_pseudo)), spe_pseudo$diagnosis, summary)
spe_pseudo$Layer <- droplevels(spe_pseudo$Layer)
table(spe_pseudo$diagnosis, spe_pseudo$Layer)
  #         L1 L2 L3 L4 L5 L6
  # Control  8  8  8  8  8  7
  # Autism   8  8  8  8  8  8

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
#        diagnosisAutism - diagnosisControl
# Down                                  119
# NotSig                               8662
# Up                                     18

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
# 1 Downregulated  119
# 2   Upregulated  18

data_dir_LA_DEGs <- here("processed-data", "06_differential_expression", "03i_layer_adjusted_vmf_covars","offset")
LA_DEGs = read.csv(here(data_dir_LA_DEGs, "Dx_only_FDR0.05.csv"))

length(intersect(neu_degs$gene_id, LA_DEGs$gene_id)) #[1] 9

overlap_df <- neu_degs |>
    inner_join(LA_DEGs,
        by = "gene_id",
        suffix = c(".neuropil", ".lam"))

overlap_df |>
    distinct(gene_id, gene_name.neuropil) |>
    arrange(gene_name.neuropil)
#           gene_id gene_name.neuropil
# 1  ENSG00000114790           ARHGEF26
# 2  ENSG00000138696             BMPR1B
# 3  ENSG00000134873             CLDN10
# 4  ENSG00000136160              EDNRB
# 5  ENSG00000157833             GAREM2
# 6  ENSG00000179399               GPC5
# 7  ENSG00000161509             GRIN2C
# 8  ENSG00000147813              NAPRT
# 9  ENSG00000170915              PAQR8
# 10 ENSG00000164188            RANBP3L
# 11 ENSG00000148482           SLC39A12
# 12 ENSG00000123416             TUBA1B
# 13 ENSG00000112715              VEGFA

overlap_summary <- overlap_df |>
    select(
        gene_id,
        gene_name = gene_name.neuropil,
        Regulation_neuropil = Regulation.neuropil,
        Regulation_lam = Regulation.lam,
        logFC_neuropil = logFC.neuropil,
        logFC_lam = logFC.lam,
        adj.P.Val_neuropil = adj.P.Val.neuropil,
        adj.P.Val_lam = adj.P.Val.lam
    ) ##9 

overlap_summary |>
    mutate(match_status = case_when(
        is.na(Regulation_neuropil) | is.na(Regulation_lam) ~ "NA",
        Regulation_neuropil == Regulation_lam ~ "Match", 
        FALSE ~ "Mismatch"
  )) |>
  count(match_status)

overlap_df |> count(Regulation.neuropil)
#   Regulation.neuropil  n
# 1  Downregulated  12
# 2    Upregulated  1

write.csv(
    overlap_summary,
    file = file.path(data_dir, "overlap_neuropil_LAM.csv"),
    row.names = FALSE
)


full_df <- neu_degs |>
    select(
        gene_id,
        gene_name.neuropil = gene_name,
        Regulation_neuropil = Regulation,
        logFC_neuropil = logFC,
        adj.P.Val_neuropil = adj.P.Val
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
        Regulation_neuropil = trimws(as.character(Regulation_neuropil)),
        Regulation_lam = trimws(as.character(Regulation_lam)),
        
        match_status = case_when(
            is.na(Regulation_neuropil) & is.na(Regulation_lam) ~ "NA_both_missing",
            is.na(Regulation_neuropil) ~ "Only_LAM",
            is.na(Regulation_lam) ~ "Only_NEUROPIL",
            Regulation_neuropil == Regulation_lam ~ "Match",
            TRUE ~ "Mismatch"
        )
    )
full_df |> count(match_status)
#   match_status   n
# 1        Match  13
# 2     Only_LAM 87
# 3     Only_NEU 6124

write.csv(
    full_df,
    file = file.path(data_dir, "neuropil_LAM_degs_comparison_full.csv"),
    row.names = FALSE
)

message("=====================================================================")
## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
session_info()
