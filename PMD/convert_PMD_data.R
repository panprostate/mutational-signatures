rm(list = ls())
library(tidyverse)

# load data
pmd_french <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/PMD/french_wgbs_pmd.f.bed")


unique(pmd_french$V4) # check if we can remove the "star" col, i.e. are they present in all rows or do they stratify the data somehow

# write PMD for all rows
pmd_french$V4 <- "PMD"

# sort data
pmd_french <- pmd_french %>% arrange(V1,V2)

write.table(pmd_french, "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/PMD/PMD_wgbs_based_on_3_french_samples.sorted.bed", sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)


