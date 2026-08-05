## Adapted from https://github.com/LieberInstitute/spatialAmygdala/blob/devel/code/REDCap/REDCap.R

library("here")

REDCap <- read.csv(here::here("raw-data", "sample_info", "Visium_DATA_2025-02-21_1543.csv"), 
                 header = TRUE, 
                 stringsAsFactors = FALSE)

# CytAssist has 2 capture areas A and D
A1 <- subset(REDCap, select = c("slide", "species_a1", "sample_a1", "serial_a1","region_a1", "project_a1"))
D1 <- subset(REDCap, select = c("slide", "species_d1", "sample_d1", "serial_d1","region_d1", "project_d1"))

colnames(A1) <- colnames(D1) <- c("slide", "species", "brain", "serial","region", "project")

A1$array <- "A1"
D1$array <- "D1"

REDCap_table <- rbind(A1, D1)
REDCap_table <- REDCap_table[order(REDCap_table$slide), ]

REDCap_AUT <- REDCap_table[which(REDCap_table$project == "spatialDLPFC_AUT_4100"), ]

# Filter out rows where sample_info$slide is "V43T01-075"
REDCap_AUT <- subset(REDCap_AUT, slide != "V43T01-075")

REDCap_AUT$brain <- gsub("Hs_", "", gsub("Br","",unique(REDCap_AUT$brain))) 
REDCap_AUT <- REDCap_AUT[order(REDCap_AUT$brain), ]

Brain_nums <- gsub("Hs_", "", gsub("Br","",unique(REDCap_AUT$brain))) 
Brain_nums

write.table(Samples, file = (here::here("raw-data", "sample_info", "ALLbrains_Feb25.txt")), row.names = FALSE, col.names = FALSE)
#typeof(Brain_nums)

Samples <- unique(paste0(REDCap_AUT$slide, "_", REDCap_AUT$array))

write.table(Samples, file = (here::here("raw-data", "sample_info", "ALLsamples_Feb25.txt")), row.names = FALSE, col.names = FALSE)
#typeof(Samples)


save(REDCap_AUT, file = (here::here("code", "99_REDCap", "REDCap_AUT.rda")))

