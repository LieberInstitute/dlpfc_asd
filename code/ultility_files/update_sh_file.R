## script to update R version from 4.4.x to 4.5

code_dir <- "/dcs05/lieber/lcolladotor/DLPFC_ASD_LIBD4100/dlpfc_asd/code/04_spe_correct_cluster"

sh_files <- list.files(code_dir, pattern = "\\.sh$", recursive = TRUE, full.names = TRUE)
message("Found ", length(sh_files), " shell scripts.")

for (f in sh_files) {
    lines <- readLines(f)
    
    # Find matches
    match_idx <- grep("module load conda_R/4\\.4\\.x", lines)
    
    if (length(match_idx) > 0) {
        message("\n--- Updating file: ", f, " ---")
        
        for (i in match_idx) {
            old_line <- lines[i]
            new_line <- gsub("module load conda_R/4\\.4\\.x", "module load conda_R/4.5", old_line)
            message(" Line ", i, ":")
            message("   BEFORE: ", old_line)
            message("   AFTER : ", new_line)
            lines[i] <- new_line
        }
        
        writeLines(lines, f)
        message("File updated: ", f)
    }
}