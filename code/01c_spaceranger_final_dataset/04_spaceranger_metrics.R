#script to make demographic table with spaceranger metrics
#adapted from https://github.com/LieberInstitute/dlpfc_asd/blob/main/code/archive/01_spaceranger/02a_spaceranger_overview.R

library("dplyr")
library("readxl")
library("here")
library("sessioninfo")

message("Reading demographics file")
#demo_info <- read.csv(file.path(here::here("raw-data", "sample_info", "demo-info.csv")), header = TRUE, stringsAsFactors = FALSE)
## add RIN information
demo_info <- read_xlsx(here("raw-data", "sample_info", "ASD_demos.xlsx"))
colnames(demo_info) <- c("BrNum", "diagnosis", "Age", "Sex", "PMI", "RIN")
demo_info <- demo_info |> mutate(Ancestry = "EUA") 

## age single digit after decimal
#spe$age <- round(spe$age, 1) #"rounds to nearest even"
library(janitor)
demo_info$Age <- round_half_up(demo_info$Age, 1)

demo_info$diagnosis <- dplyr::recode(
    demo_info$diagnosis,
    "neurotypical" = "Neurotypical",
    "Autism" = "Autism"
)

## get sample info from spaceranger params
message("Reading spaceranger params")
spaceranger_params <- read.csv(here("code", "01c_spaceranger_final_dataset", "spaceranger_parameters.csv"))
message("Preparing to merge sample_info and demo_info")
# Add a merge key: last 4 characters of BrNum and sample_id
demo_info$merge_id <- substr(demo_info$BrNum, nchar(demo_info$BrNum)-3, nchar(demo_info$BrNum))
spaceranger_params$merge_id <- substr(
    spaceranger_params$sample_id,
    nchar(spaceranger_params$sample_id) - 3,
    nchar(spaceranger_params$sample_id)
)

# Build sample_info from spaceranger_params
sample_info <- data.frame(
    slide = as.factor(spaceranger_params$slide), 
    array = as.factor(spaceranger_params$array),
    capture_id = spaceranger_params$sample_id,
   # sample_path = spaceranger_params$read_paths,#these are FASTQ path
    merge_id = spaceranger_params$merge_id
)

# Merge with demo_info by merge_id
sample_info <- merge(
    sample_info,
    demo_info[, c("merge_id", "BrNum", "diagnosis", "Sex", "Age", "RIN",  "Ancestry", "PMI")],
    by = "merge_id",
    all.x = TRUE
)

# drop merge_id 
sample_info$merge_id <- NULL
sample_info <- sample_info |>
    relocate(
        BrNum, diagnosis, Sex, Age, RIN, Ancestry, PMI,
        .before = slide
    )
sample_info$sample_path <- file.path(here("processed-data", "01c_spaceranger_final_dataset"), sample_info$capture_id, "outs")

message("read spaceranger metrics for all samples")
mdata = do.call(rbind, lapply(sample_info$capture_id, function(x) read.csv(here("processed-data","01c_spaceranger_final_dataset",x,"outs","metrics_summary.csv"))))


# Rename ID columns to a common name
mdata <- mdata |> rename(capture_id = Sample.ID)

message("join demographic and spaceranger metrics")
metrics_info <- sample_info |> left_join(mdata, by = "capture_id")


message("write demographic and  SpaceRanger file")
library(writexl)
write_xlsx(metrics_info, path = here("processed-data", "01c_spaceranger_final_dataset", "demo_metrics_info.xlsx"))


## Reproducibility information
print("Reproducibility information:")
Sys.time()
proc.time()
options(width = 120)
sessioninfo::session_info()