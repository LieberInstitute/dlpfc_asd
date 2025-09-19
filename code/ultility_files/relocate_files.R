## This file is to organize files and folder:
## 1) re-structure folder: move loose files to initial_dataset or test_probeset
## 2) relocate by foldernames. 

library("here")
#############################
## move plots to initial_dataset
# Define base directory
# base_dir <- here("plots","02_build_spe", "02_scran_exploratory_QC")
# base_dir <- here("plots","02_build_spe", "03_SpotSweeper")
# base_dir <- here("plots","02_build_spe", "04_QC_spe")
# base_dir <- here("plots","06_differential_expression", "02_covariate_analysis")
# base_dir <- here("plots","06_differential_expression", "04_explore_expr_variability")
# base_dir <- here("plots","06_differential_expression", "07_summarise_DE_results")
# base_dir <- here("plots","06_differential_expression", "05_qvalue")
# base_dir <- here("plots","06_differential_expression", "06_plot_pvalue")
 
# Create target folder if it doesn't exist
first_set_dir <- file.path(base_dir, "initial_dataset")
if (!dir.exists(first_set_dir)) {
    dir.create(first_set_dir)
    message("Created folder: ", first_set_dir)
}

# List only files directly in base_dir (exclude subfolders)
files_to_move <- list.files(base_dir, full.names = TRUE, recursive = FALSE)
files_to_move <- files_to_move[file.info(files_to_move)$isdir == FALSE]
#files_to_move <- files_to_move[file.info(files_to_move)$isdir == TRUE]
#files_to_move <- files_to_move[grepl("^.*/model", files_to_move)]  # Only names starting with "model"

# Move files
if (length(files_to_move) > 0) {
    for (f in files_to_move) {
        # Move the file
        file.rename(f, file.path(first_set_dir, basename(f)))
        message("Moved ", basename(f), " -> initial_dataset/")
    }
} else {
    message("No top-level files found to move.")
}

# ###### test_probeset #######
# #base_dir <- here("plots","06_differential_expression", "03d_voomLmFit")
# #base_dir <- here("plots","06_differential_expression", "03b_muscat")
# #base_dir <- here("plots","06_differential_expression", "12_explore_GO_and_DEGs")
# base_dir <- here("plots","06_differential_expression", "13_lit_ASD_genes")
# 
# # Create target folder if it doesn't exist
# test_probeset <- file.path(base_dir, "test_probeset")
# # if (!dir.exists(test_probeset)) {
# #     dir.create(test_probeset)
# #     message("Created folder: ", test_probeset)
# # }
# 
# # List only files directly in base_dir (exclude subfolders)
# files_to_move <- list.files(base_dir, full.names = TRUE, recursive = FALSE)
# files_to_move <- files_to_move[file.info(files_to_move)$isdir == FALSE]
# 
# # Move files
# if (length(files_to_move) > 0) {
#     for (f in files_to_move) {
#         # Move the file
#         file.rename(f, file.path(test_probeset, basename(f)))
#         message("Moved ", basename(f), " -> test_probeset/")
#     }
# } else {
#     message("No top-level files found to move.")
# }


##### git commands to version control these changes ######
# Stage deletions and new files in initial_dataset
# git add -A initial_dataset
# git add -u
# git status
# git commit -m "06_plot_pvalue plots moved to initial_dataset folder"