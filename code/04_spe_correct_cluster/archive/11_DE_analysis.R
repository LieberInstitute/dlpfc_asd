# Load required libraries
library("spatialLIBD")
library("SingleCellExperiment")
library("scran")
library("edgeR")
library("limma")  
library("BayesSpace")
library("ggplot2")
library("ggpubr")
library("ggrepel")
library("EnhancedVolcano")
library("readxl")
library("dplyr")
library("qvalue")
library("here")
library("sessioninfo")

#### Set up dirs ####
data_dir <- here("processed-data", "04_spe_correct_cluster", "11_DE_analysis")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "04_spe_correct_cluster", "11_DE_analysis")
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)

#### Load the data ####
message(Sys.time(), " - Load HDF5 SPE")
spe <- HDF5Array::loadHDF5SummarizedExperiment(here("processed-data", "04_spe_correct_cluster", "spe_ASD"))

## pseudobulk for BayesSpace k=09
summed_k09 <- aggregateAcrossCells(
    spe,
    DataFrame(
        BayesSpace = spe$BayesSpace_PCA_Harmony_k09,
        reg_sample_id = spe$sample_id
    )
)
dim(summed_k09)
colnames(colData(summed_k09))
summary(assay(summed_k09, "counts"))

min_ncells = 10
sum(summed_k09$ncells) #60390
sum(summed_k09$ncells < min_ncells) #0
summary(summed_k09$ncells)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 27.0   274.5   499.0   479.3   683.2   980.0 

## Prepare data for exploring expr_chrM_ratio as covariate
# Identify mitochondrial genes again
is_mito <- which(seqnames(summed_k09) == "chrM")

# Recalculate the total mitochondrial expression after pseudobulking
summed_k09$expr_chrM <- colSums(counts(summed_k09)[is_mito, , drop = FALSE])

# Recalculate the sum of all UMIs after pseudobulking
summed_k09$sum_umi <- colSums(counts(summed_k09))

# Compute the mitochondrial expression ratio
summed_k09$expr_chrM_ratio <- summed_k09$expr_chrM / summed_k09$sum_umi

# Convert diagnosis to factor
summed_k09$diagnosis <- factor(summed_k09$diagnosis,levels = c("Control", "Autism"))

summed_k09$age <- as.numeric(summed_k09$age)

## PMI
pmi_values <- spe$pmi
summed_k09$pmi <- pmi_values[match(summed_k09$reg_sample_id, spe$sample_id)]
summed_k09$pmi <- as.numeric(summed_k09$pmi)

# BayesSpace
summed_k09$BayesSpace <- as.factor(summed_k09$BayesSpace)


##########functions for pseudobulk, saving results and volcano plots##########

## Function to perform pseudoBulkDGE and return results
run_pseudoBulkDGE <- function(data, design, coef, method) {
    de_results <- pseudoBulkDGE(
        data,
        label = data$BayesSpace,
        design = design,
        coef = coef,
        condition = data$diagnosis,
        row.data = rowData(data),
        method = method
    )
}

## Function to filter and save results based on p-value < 0.05
save_filtered_results <- function(results, model_name, output_dir) {
  filtered_list <- list()
  
  for (domain in names(results)) {
    filtered_genes <- as.data.frame(results[[domain]]) %>%
      filter(!is.na(P.Value) & !is.na(logFC) & P.Value < 0.05) %>%
      select(gene_name, P.Value, logFC, gene_id, AveExpr)
    
    filtered_list[[domain]] <- filtered_genes
    write.csv(filtered_genes, file = file.path(output_dir, paste0(domain, "_", model_name, ".csv")), row.names = FALSE)
  }
  
  combined_results <- bind_rows(filtered_list, .id = "BayesSpace_Domain")
  write.csv(combined_results, file = file.path(output_dir, paste0("combined_", model_name, ".csv")), row.names = FALSE)
  
  return(combined_results)
}

## Function to create and save Enhanced Volcano plots
create_volcano_plots <- function(results, model_name, output_dir) {
  for (domain in names(results)) {
    domain_results <- results[[domain]]
    pdf_file_path <- file.path(output_dir, paste0("volcano_", domain, "_", model_name, ".pdf"))
    
    pdf(file = pdf_file_path, width = 8, height = 8)
    plot(EnhancedVolcano(domain_results,
      lab = domain_results$gene_name,
      x = 'logFC',
      y = 'adj.P.Val',
      title = paste("BayesSpace cluster", domain),
      subtitle = paste("Diagnosis Autism -", model_name)
    ))
    dev.off()
  }
}

######### 1: Dx Naive Model #############
de_results_1 <- run_pseudoBulkDGE(summed_k09, ~ diagnosis, "diagnosisAutism", "voom")
combined_results_1 <- save_filtered_results(de_results_1, "model1", here(data_dir, "diagnosis"))
create_volcano_plots(de_results_1, "model1", here(plot_dir, "diagnosis"))

######### 2: Model with age, ncells, PMI, sum_umi #############
de_results_2 <- run_pseudoBulkDGE(summed_k09, ~ diagnosis + age + ncells + pmi + sum_umi, "diagnosisAutism", "voom")
combined_results_2 <- save_filtered_results(de_results_2, "model2", here(data_dir, "model2"))
create_volcano_plots(de_results_2, "model2", here(plot_dir, "model2"))

######### 3: Model with all covars: age, ncells, PMI, sum_umi, expr_chrM_ratio #############
de_results_3 <- run_pseudoBulkDGE(summed_k09, ~ diagnosis + age + ncells + pmi + sum_umi + expr_chrM_ratio, "diagnosisAutism", "edgeR")
combined_results_3 <- save_filtered_results(de_results_3, "model3", here(data_dir, "model3_all"))
create_volcano_plots(de_results_3, "model3", here(plot_dir, "model3_all"))


##############################################################################
# Load Molecular cascades supplementary data table 1
df_cluster_marker <- read_excel(here(data_dir,"science.adh2602_table_s1.xlsx"), sheet =3, skip =1)
df_cluster_marker <- df_cluster_marker %>% rename(gene_name = gene2)
df_cluster_marker <- df_cluster_marker %>% rename(cell_type = "cluster") 

# Load the external raw DEG dataset
# this is raw data from https://datadryad.org/stash/dataset/doi:10.5061/dryad.4b8gthtkr#methods
df <- read_excel(here(data_dir,"Data_S1_CELLTYPE-SPECIFIC_RAW_DEG.xlsx"), skip =1)
# check column names
colnames(df)
# correct column names
df <- df %>% rename(gene_name = gene)
df <- df %>% rename(cell_type = "CELL TYPE")  
df$adj_pVal_ASD_vs_CTL <- p.adjust(df$pVal_ASD_vs_CTL, method = "bonferroni")

########################- only finding common genes per cell type-##################
# Loop through each domain in de_results_2
for (domain in names(de_results_2)) {
    
    # Extract p-values from de_results_2 for this domain
    asd_pvalues <- as.data.frame(de_results_2[[domain]]) %>%
        select(gene_name, P.Value.y = P.Value, adj.P.Val.y = adj.P.Val) %>%
        filter(!is.na(P.Value.y), !is.na(adj.P.Val.y)) 

    # Merge with external dataset based on gene_name
    df_merged <- df_cluster_marker %>%
        left_join(asd_pvalues, by = "gene_name", relationship = "many-to-many")

    # Filter external dataset to include only genes present in both asd dataset and the external data
    common_genes <- intersect(df_cluster_marker$gene_name, asd_pvalues$gene_name)
    df_merged_common <- df_merged %>%
        filter(gene_name %in% common_genes)

    # Now, iterate over each cell type in asd external dataset (df)
    for (cell_type in unique(df_merged_common$cell_type)) {
        
        # Filter the merged data by cell type
        df_cell_type <- df_merged_common %>%
            filter(cell_type == !!cell_type)
        
        # Select relevant columns: adj.P.Val, P.Value for both datasets
        result <- df_cell_type %>%
            select(
                gene_name,
                adj.P.Val = adj.P.Val.y,
                P.Value = P.Value.y,
                external_adj_pVal = p_val_adj,
                external_pVal = p_val
            ) %>%
            arrange(P.Value) %>% ### check arrange by?
            head(20)
        
        # Create the output filename based on domain and cell type
        output_file <- file.path(here(data_dir,"model2", paste0(domain, "_", gsub(" ", "_", cell_type), "_top20.csv")))
        
        # Save the result as a CSV file
        write.csv(result, output_file, row.names = FALSE)
   #print(result) 
        }
}


###################***q-value with SM cluster_marker data***##################
pi2_results <- list()

# Loop through each domain in de_results_2 - voom
# Loop through each domain in de_results_3 - edgeR
for (domain in names(de_results_2)) {
    
    # Extract p-values from de_results_2 for this domain - voom
    asd_pvalues <- as.data.frame(de_results_2[[domain]]) %>%
        select(gene_name, P.Value.y = P.Value, adj.P.Val.y = adj.P.Val) %>%
        filter(!is.na(P.Value.y), !is.na(adj.P.Val.y))
    
    # # Extract p-values from de_results_3 for this domain- edgeR
    # asd_pvalues <- as.data.frame(de_results_3[[domain]]) %>%
    # select(gene_name, P.Value.y = PValue) %>%
    # filter(!is.na(P.Value.y)) %>%
    # mutate(adj.P.Val.y = p.adjust(P.Value.y, method = "bonferroni")) %>%
    # filter(!is.na(adj.P.Val.y))
    
    # Merge with external dataset based on gene_name
    df_merged <- df_cluster_marker %>%
        left_join(asd_pvalues, by = "gene_name", relationship = "many-to-many")

    # Compute π1 for ASD dataset only - global p value
    pi1_y <- 1 - qvalue(df_merged$P.Value.y)$pi0

    # Store results -no adjustment for external p-values
    pi_single <- c(NA, pi1_y)  # External dataset not adjusted, so pi1_x is NA
    names(pi_single) <- c("External_pValues", "asd_pValues")

    # Compute π-discovery values only for ASD dataset
    # reference: p = with(df, P.Value.y[adj.P.Val.x < 0.05])
    p_discovery_y <- with(df_merged, P.Value.y[p_val_adj < 0.05])  
    n.de.y <- length(p_discovery_y)  # Count of DE genes
    
    if (n.de.y > 0) {
        pi_discovery_y <- tryCatch(
            1 - qvalue(p_discovery_y)$pi0,
            error = function(e) { NA }
        )
    } else {
        pi_discovery_y <- 0
    }

    cat("ASD pi_discovery: ", pi_discovery_y, "\n")
    
    # Initialize DEG lists
    deg_genes_y <- character(0)
    overlap_genes <- character(0)
    overlap_count <- 0

    ### check logic - higher proportion desirable
    if (!is.na(pi_discovery_y) && pi_discovery_y > 0.95) {
        df_merged <- df_merged %>%
            mutate(pi_discovery_y = 1 - qvalue(P.Value.y)$pi0)  # Add the pi_discovery_y column

        deg_y <- df_merged %>%
            filter(pi_discovery_y > 0.95) %>%
            select(gene_name, pi_discovery = pi_discovery_y)  # Add the new p-value (pi_discovery_y)

        # Sort by pi_discovery (new p-value) and select the top 20 DEGs
        top_deg_genes <- deg_y %>%
            arrange(pi_discovery) %>%
            head(20)
        
        deg_genes_y <- deg_y$gene_name
        print(top_deg_genes)  # Print top 20 DEGs and their pi_discovery values

    } else {
    # else don't compute or store overlap genes
    top_deg_genes <- character(0)
    overlap_count <- 0
}

    # Store discovery results
    tab_pi <- data.frame(
        Discovery = c("asd Data"),
        pi1 = c(pi1_y),
        pi_discovery = c(pi_discovery_y),
        DEG_Count = c(length(deg_genes_y))  # Count of DEGs
    )

    # Add DEG gene names to results
    tab_pi$DEGs <- list(deg_genes_y)

    # Store results in list
    pi2_results[[domain]] <- list(pi_single = pi_single, tab_pi = tab_pi, Top_Overlap_Genes = top_deg_genes)
}

# Print results (you may want to inspect the top DEGs here)
print(pi2_results)

#####################***q-value with raw ext data***################
# Initialize a list to store results
pi1_results <- list()

# Loop through each domain in de_results_2 - voom
# Loop through each domain in de_results_3 - edgeR
for (domain in names(de_results_2)) {
    
    # Extract p-values from de_results_2 for this domain
    asd_pvalues <- as.data.frame(de_results_2[[domain]]) %>%
        select(gene_name, P.Value.y = P.Value, adj.P.Val.y = adj.P.Val) %>%
        filter(!is.na(P.Value.y), !is.na(adj.P.Val.y)) 

    # # Extract p-values from de_results_3 for this domain
    # asd_pvalues <- as.data.frame(de_results_3[[domain]]) %>%
    # select(gene_name, P.Value.y = PValue) %>%
    # filter(!is.na(P.Value.y)) %>%
    # mutate(adj.P.Val.y = p.adjust(P.Value.y, method = "bonferroni")) %>%
    # filter(!is.na(adj.P.Val.y))
    
    # Merge with external dataset based on gene_name
    df_merged <- df %>%
        left_join(asd_pvalues, by = "gene_name", relationship = "many-to-many")

    # Compute π1 for the external dataset
    pi1_x <- 1 - qvalue(df_merged$pVal_ASD_vs_CTL)$pi0 
    
    # Compute π1 for asd dataset
    pi1_y <- 1 - qvalue(df_merged$P.Value.y)$pi0 

    # Store results
    pi_single <- c(pi1_x, pi1_y)
    names(pi_single) <- c("External_pValues", "asd_pValues")

    # Compute π-discovery values
    p_discovery_x <- df_merged$P.Value.y[df_merged$adj_pVal_ASD_vs_CTL < 0.05]
    if (length(p_discovery_x) > 0) {
        pi_discovery_x <- tryCatch(
            1 - qvalue(p_discovery_x)$pi0,
            error = function(e) { 1 - qvalue(c(1, p_discovery_x))$pi0 }
        )
    } else {
        pi_discovery_x <- 0
    }
    print(pi_discovery_x)

    p_discovery_y <- df_merged$pVal_ASD_vs_CTL[df_merged$adj.P.Val.y < 0.05]
    if (length(p_discovery_y) > 0) {
        pi_discovery_y <- tryCatch(
            1 - qvalue(p_discovery_y)$pi0,
            error = function(e) { NA }
        )
    } else {
        pi_discovery_y <- 0
    }
    cat("ASD pi_discovery: ", pi_discovery_y, "\n")
    
# Initialize DEG lists
    deg_genes_x <- character(0)
    deg_genes_y <- character(0)
    overlap_genes <- character(0)
    overlap_count <- 0

    # Filtering based on pi_discovery values
    if (pi_discovery_x > 0) {
        deg_x <- df_merged %>%
            filter(adj_pVal_ASD_vs_CTL < pi_discovery_x) %>%
            select(gene_name)
        deg_genes_x <- deg_x$gene_name
    }

    if (!is.na(pi_discovery_y) && pi_discovery_y > 0) {
        deg_y <- df_merged %>%
            filter(adj.P.Val.y < pi_discovery_y) %>%
            select(gene_name)
        deg_genes_y <- deg_y$gene_name

        # Find overlap of genes
        overlap_genes <- intersect(deg_genes_x, deg_genes_y)
        overlap_count <- length(overlap_genes)
    }

    # Store discovery results
    tab_pi <- data.frame(
        Discovery = c("External Data", "asd Data"),
        pi1 = c(pi1_x, pi1_y),
        pi_discovery = c(pi_discovery_x, pi_discovery_y),
        DEG_Count = c(length(deg_genes_x), length(deg_genes_y)),  # Count of DEGs
        Overlap_Count = overlap_count  # Count of overlapping DEGs
    )

    # Add DEG gene names to results
    tab_pi$DEGs <- list(deg_genes_x, deg_genes_y)

    # Store results in list
    pi1_results[[domain]] <- list(pi_single = pi_single, tab_pi = tab_pi, Overlap_Genes = overlap_genes)
}

# Print results
print(pi1_results)


