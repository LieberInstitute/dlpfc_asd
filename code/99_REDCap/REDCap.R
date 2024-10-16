## Adapted from https://github.com/LieberInstitute/spatialAmygdala/blob/devel/code/REDCap/REDCap.R

library("here")

REDCap <- read.csv("Visium_DATA_2024-10-01_1217.csv", header = TRUE, stringsAsFactors = FALSE)

# CytAssist has 2 capture areas A and D
A1 <- subset(REDCap, select = c("slide", "species_a1", "sample_a1", "serial_a1","region_a1", "project_a1"))
#B1 <- subset(REDCap, select = c("slide", "species_b1", "sample_b1", "serial_b1","region_b1", "project_b1"))
#C1 <- subset(REDCap, select = c("slide", "species_c1", "sample_c1", "serial_c1","region_c1", "project_c1"))
D1 <- subset(REDCap, select = c("slide", "species_d1", "sample_d1", "serial_d1","region_d1", "project_d1"))

colnames(A1) <- colnames(D1) <- c("slide", "species", "brain", "serial","region", "project")

A1$array <- "A1"
#B1$array <- "B1"
#C1$array <- "C1"
D1$array <- "D1"

REDCap_table <- rbind(A1, D1)
REDCap_table <- REDCap_table[order(REDCap_table$slide), ]

REDCap_AUT <- REDCap_table[which(REDCap_table$project == "spatialDLPFC_AUT_4100"), ]

REDCap_AUT$brain <- gsub("Hs_", "", gsub("Br","",unique(REDCap_AUT$brain))) 
REDCap_AUT <- REDCap_AUT[order(REDCap_AUT$brain), ]

Brain_nums <- gsub("Hs_", "", gsub("Br","",unique(REDCap_AUT$brain))) 
Brain_nums
write.table(Brain_nums, file = ("ALLbrains.txt"), row.names = FALSE, col.names = FALSE)
#write.table(Samples, file = (here::here("raw-data", "sample_info", "ALLbrains.txt")), row.names = FALSE, col.names = FALSE)
#typeof(Brain_nums)

Samples <- unique(paste0(REDCap_AUT$slide, "_", REDCap_AUT$array))
write.table(Samples, file = ("ALLsamples.txt"), row.names = FALSE, col.names = FALSE)
#write.table(Samples, file = (here::here("raw-data", "sample_info", "ALLsamples.txt")), row.names = FALSE, col.names = FALSE)
#typeof(Samples)

save(REDCap_AUT, file = "REDCap_AUT.rda")
#save(REDCap_AUT, file = ("code", "REDCap", "REDCap_AUT.rda")



# a <- data.frame(Brain_nums=Brain_nums,   Samples=Samples)
# a
# library("pander")
# pander(a)

