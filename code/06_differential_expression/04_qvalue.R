library("scran")
library("edgeR")
library("limma")  
library("readxl")
library("dplyr")
library("qvalue")
library("ComplexHeatmap")
library("circlize")
library("tibble")
library("tidyr")
library("here")
library("sessioninfo")

input_dir <- here("processed-data", "06_differential_expression", "01_pseudobulk_data")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

data_dir <- here("processed-data", "06_differential_expression", "04_qvalue")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

plot_dir <- here("plots", "06_differential_expression", "04_qvalue")
if (!dir.exists(data_dir)) dir.create(data_dir, recursive = TRUE)

# Load Molecular cascades supplementary data table 1
df_cluster_marker <- read_excel(here(data_dir,"science.adh2602_table_s1.xlsx"), sheet =3, skip =1)
df_cluster_marker <- df_cluster_marker %>% rename(gene_name = gene2)
df_cluster_marker <- df_cluster_marker %>% rename(cell_type = "cluster") 
colnames(df_cluster_marker)

df_cluster_marker <- df_cluster_marker %>%
  mutate(cluster = case_when(
    # BBB (Blood-Brain Barrier)
    grepl("^BBB", cell_type) ~ "BBB",

    # ASTRO (Astrocytes)
    grepl("^ASTRO", cell_type) ~ "ASTRO",
    
    # MG (Microglia)
    grepl("^MG", cell_type) ~ "MG",
    
    # ODC (Oligodendrocytes)
    grepl("^ODC", cell_type) ~ "ODC",
    
    # OPCS (Oligodendrocyte Progenitor Cells)
    grepl("^OPCS", cell_type) ~ "OPCS",
    
    # INT (Inhibitory Neurons)
    grepl("^INT", cell_type) ~ "INT",
    
    # EXT (Excitatory Neurons)
    grepl("^EXT", cell_type) ~ "EXT"
  ))

###################***q-value with SM cluster_marker data***##################

cell_types <- unique(df_cluster_marker$cell_type) #36

###check spatial domains in new samples
domain_layer_info <- c(
  "Sp09D01" = "L5", 
  "Sp09D02" = "L2", 
  "Sp09D03" = "L4", 
  "Sp09D04" = "L3", 
  "Sp09D05" = "L6", 
  "Sp09D06" = "L1", 
  "Sp09D07" = "WM", 
  "Sp09D08" = "WM", 
  "Sp09D09" = "VL1"
)
names(de_results_3) <- paste(names(de_results_3), domain_layer_info[names(de_results_3)], sep="~")
spatial_domains <- names(de_results_3) #9

pi_discovery_matrix <- matrix(1, nrow = length(spatial_domains), ncol = length(cell_types), 
                              dimnames = list(spatial_domains, cell_types))

# Initialize matrix for number of DE genes per domain and cell type
asd_de_genes_matrix <- matrix(0, nrow = length(spatial_domains), ncol = length(cell_types), 
                          dimnames = list(spatial_domains, cell_types))

# Loop through each spatial domain
for (domain in spatial_domains) {
    print(domain)
    
    # # Extract p-values from de_results_2 (voom) for this domain
    # asd_pvalues <- as.data.frame(de_results_3[[domain]]) %>%
    #     select(gene_name, P.Value.y = P.Value, adj.P.Val.y = adj.P.Val) %>%
    #     filter(!is.na(P.Value.y), !is.na(adj.P.Val.y))
    
    # Extract p-values from de_results_3 for this domain- edgeR
    asd_pvalues <- as.data.frame(de_results_3[[domain]]) %>%
        select(gene_name, P.Value.y = PValue) %>%
        filter(!is.na(P.Value.y)  & is.finite(P.Value.y))
    
    # Loop through each cell type
    for (cell_type in cell_types) {
        # Filter the marker genes for the specific cell type
        df_celltype_marker <- df_cluster_marker %>% filter(cell_type == !!cell_type)
        
        # Merge ASD p-values with the external dataset while considering cell type
        df_merged <- df_celltype_marker %>%
            left_join(asd_pvalues, by = "gene_name")
        
        # adapted from https://github.com/CommonMindConsortium/covarr-de/blob/9665ba4cab4b2b23f9411cbb735a41c24f8116f7/common_functions/common_functions.R#L113
        # Compute π-discovery values for ASD dataset
        p <- with(df_merged, P.Value.y[p_val_adj < 0.05])
        n.de.y <- length(p)  # Count of DE genes
        
        if (n.de.y > 0) {
            pi_discovery_y <- tryCatch(
                1 - qvalue(p)$pi0,
                error = function(e) {
                    1 - qvalue(c(1, p))$pi0
                }
            )
        } else {
            pi_discovery_y <- 0
        }
        
        # Store π-discovery in the matrix
        pi_discovery_matrix[domain, cell_type] <- pi_discovery_y
        
        de_genes <- df_merged %>%
            filter(pi_discovery_y > 0) %>%
            distinct(gene_name) %>% 
            nrow()
        # Count DE genes where pi_discovery_y > 0
        asd_de_genes_matrix[domain, cell_type] <- de_genes
    }
}


print("π-discovery matrix (significant discovery proportion):")
print(pi_discovery_matrix)


####################################
summary(pi_discovery_matrix)
apply(pi_discovery_matrix, 1, max)
apply(pi_discovery_matrix, 1, function(x) which.max(x))
colnames(pi_discovery_matrix)[apply(pi_discovery_matrix, 1, which.max)]
apply(pi_discovery_matrix, 2, which.max)
rownames(pi_discovery_matrix)[apply(pi_discovery_matrix, 2, which.max)]

gene_counts <- df_cluster_marker %>%
  group_by(gene_name) %>%
  summarise(n_cell_types = n_distinct(cell_type))

# Find duplicated genes (those that appear in more than one cell type)
duplicated_genes <- gene_counts %>% filter(n_cell_types > 1)

num_duplicated_genes <- nrow(duplicated_genes)

print(num_duplicated_genes)


genes_per_celltype <- df_cluster_marker %>%
  group_by(cell_type) %>%
  summarise(num_genes = n_distinct(gene_name))

print(genes_per_celltype)


sorted_cell_types <- sort(cell_types)

# Reorder the columns of the matrices based on the sorted cell types
pi_discovery_matrix <- pi_discovery_matrix[, sorted_cell_types]
asd_de_genes_matrix <- asd_de_genes_matrix[, sorted_cell_types]

# Compute DE genes per cell type
de_genes_per_celltype <- df_cluster_marker %>%
  group_by(cell_type) %>%
  summarise(num_genes = n_distinct(gene_name)) %>%
  column_to_rownames("cell_type")

# Match the order of DE genes with heatmap columns
num_genes_vector <- de_genes_per_celltype[colnames(pi_discovery_matrix), "num_genes"]

# Define top annotation for pi_discovery_matrix
top_annotation <- HeatmapAnnotation(
  "DE Genes" = anno_barplot(num_genes_vector, 
                            gp = gpar(fill = "gray30"),
                            border = FALSE, 
                            height = unit(2, "cm")),
  annotation_name_side = "left"
)


# Define heatmap colors: use only 1 color scale
heatmap_colors <- colorRamp2(c(0, 0.3, 0.71), c("lightblue", "deepskyblue", "darkblue"))

# Generate the heatmap with the top and right annotations
heatmap_plot <- Heatmap(
  pi_discovery_matrix, 
  name = "pi-discovery",
  col = heatmap_colors,
  top_annotation = top_annotation,
  row_names_side = "left",
  column_names_rot = 45,
  cluster_rows = FALSE,
  cluster_columns = FALSE
)

# Define save path
save_path <- file.path(plot_dir, "heatmap_with_barplot_k09_edgeR.pdf")

# Save the plot
pdf(save_path, width = 10, height = 6)
draw(heatmap_plot)
dev.off()

