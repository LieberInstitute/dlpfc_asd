## Adapted from https://github.com/LieberInstitute/spatialDLPFC/blob/main/code/spaceranger/extract_spaceranger_params.R

# Load required libraries
library("here")
library("stringr")
library("purrr")
library("dplyr")


# Locate all _invocation files inside sample folders
sample_folders <- list.dirs(here(
    "processed-data", "01c_spaceranger_final_dataset"),
    recursive = FALSE)

invocation_files <- file.path(sample_folders, "_invocation")
invocation_files <- invocation_files[file.exists(invocation_files)]

# Name the files by their parent directory
names(invocation_files) <- basename(sample_folders)
# Keep only files that exist
invocation_files <- invocation_files[file.exists(invocation_files)]

# Check assumptions
stopifnot(length(invocation_files) == length(unique(invocation_files)))
stopifnot(length(invocation_files) == 12)  ## 12 till 2025-09-15

# Extract relevant SpaceRanger parameters
df <- do.call(rbind, lapply(invocation_files, function(i) {
    x <- readLines(i)
    
    data.frame(
        slide_serial_capture_area = str_match(
            str_subset(x, "slide_serial_capture_area"),
            '\\"([:graph:]+)\\"'
        )[, 2],
        
        loupe_alignment_file = str_match(
            str_subset(x, "loupe_alignment_file"),
            '\\"([:graph:]+)\\"'
        )[, 2],
        
        tissue_image_paths = str_match(
            str_subset(x, "tissue_image_paths"),
            '\\"([:graph:]+)\\"'
        )[, 2],
        
        read_paths = paste(
            str_match(
                str_subset(x, "read_path"),
                ':[:space:]*\\"([:graph:]+)\\"'
            )[, 2]
        , collapse = ","),
        
        stringsAsFactors = FALSE
    )
}))

# Use directory names as sample IDs
df$sample_id <- rownames(df)
rownames(df) <- NULL

# Verify all paths exist
stopifnot(all(file.exists(df$loupe_alignment_file)))
stopifnot(all(file.exists(df$tissue_image_paths)))
stopifnot(all(file.exists(unlist(str_split(df$read_paths, ",")))))

# Extract capture area and slide serial
df$array <- gsub(".*-", "", df$slide_serial_capture_area)
df$slide <- str_match(df$slide_serial_capture_area, "^[:alnum:]+-[:alnum:]+")[, 1]

# Write results to a file
write.table(
    format(df[, c(
        "sample_id",
        "slide", #slide serial
        "array", #capture area
        "tissue_image_paths",
        "loupe_alignment_file",
        "read_paths"
    )]),
    file = here("code", "01c_spaceranger_final_dataset", "spaceranger_parameters.txt"),
    row.names = FALSE,
    col.names = TRUE,
    sep = "\t",
    quote = FALSE
)

write.csv(
    df[, c(
        "sample_id",
        "slide",
        "array",
        "tissue_image_paths",
        "loupe_alignment_file",
        "read_paths"
    )], 
    file = here("code", "01c_spaceranger_final_dataset", "spaceranger_parameters.csv"),
    row.names = FALSE
)


