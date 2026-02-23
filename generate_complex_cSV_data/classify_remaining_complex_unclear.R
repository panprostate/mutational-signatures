# This script labels cluster size categories on the SV classes including the remaining complex unclassified clusters
rm(list = ls())
library(tidyverse)
library(ggplot2)
library(cowplot)
library(stringr)
library(pROC)
library(googlesheets4)
library(corrplot)

# choose data type
data_type <- "PPCG"
#data_type <- "combimet"


if(data_type == "PPCG"){
  cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_complex_sv_w_CT.bedpe", sep = "\t", header = TRUE, as.is = TRUE) # PPCG
}
if(data_type == "combimet"){
  cSVc <- read.table("/Users/gdn417/Documents/combimet/data/cSVc_data/cSV_w_chromothripsis/combimet_complex_sv_w_CT.bedpe", sep = "\t", header = TRUE, as.is = TRUE) # combimet
}


small_sized_clust <- cSVc %>% group_by(V13) %>% count(V13) %>% filter(n <= 5)
intermediate_sized_clust <- cSVc %>% group_by(V13) %>% count(V13) %>% filter(n > 5 & n <= 20)
large_sized_clust <- cSVc %>% group_by(V13) %>% count(V13) %>% filter(n > 20)
cSVc[cSVc$V13 %in% small_sized_clust$V13,"cluster_size"] <- "Small cluster [0-5 SVs]"
cSVc[cSVc$V13 %in% intermediate_sized_clust$V13,"cluster_size"] <- "Intermediate cluster [6-20 SVs]"
cSVc[cSVc$V13 %in% large_sized_clust$V13,"cluster_size"] <- "Large cluster [21+ SVs]"

# save 
if(data_type == "PPCG"){
  write.table(cSVc, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_complex_sv_w_CT_n_clust_size_test.bedpe", row.names = FALSE, quote = FALSE, sep = "\t") # PPCG
}
if(data_type == "combimet"){
  write.table(cSVc, "/Users/gdn417/Documents/combimet/data/cSVc_data/cSV_w_chromothripsis/combimet_complex_sv_w_CT_n_clust_size_test.bedpe", row.names = FALSE, quote = FALSE, sep = "\t") # combimet
}



