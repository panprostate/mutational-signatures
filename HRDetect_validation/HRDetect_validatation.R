rm(list = ls())
library(tidyverse)
library(googlesheets4)


# load data
HRDetect_res <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/HRDetect_validation/HRDetect_res.tsv", sep = "\t", )
PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1RhcVXRlqTlXDzyADeoFdOb1A-VOY8HLn5pv3geTsREI/edit?gid=939874940#gid=939874940", sheet = "Current", na = c("NA", "nan"))

## preprocess data

# make HRDetect col with sample name
HRDetect_res$WGS_AssayID <- paste0(rownames(HRDetect_res),"_DNA")

# arange with top lowest prob
HRDetect_res <- HRDetect_res[order(HRDetect_res$Probability, decreasing = TRUE),]

# get all unique ppcg donor samples with different HRD status
ppcg_samples <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE) %>% dplyr::select(WGS_AssayID)
ppcg_samples_w_HRD <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE & HRD == "DEFICIENT") %>% dplyr::select(WGS_AssayID)
ppcg_samples_maybe_HRD <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE & HRD == "MAYBE.DEF") %>% dplyr::select(WGS_AssayID)
ppcg_samples_wo_HRD <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE & HRD == "PROFICIENT") %>% dplyr::select(WGS_AssayID)


# check overall prob stats
HRDetect_res[HRDetect_res$WGS_AssayID %in% ppcg_samples$WGS_AssayID,] %>% filter(Probability > 0.7) %>% nrow()
HRDetect_res %>% nrow()


# HRDetect TRUE (Probability > 0.7) for ppcg samples with HRD DEFICIENT status
HRDetect_res[HRDetect_res$WGS_AssayID %in% ppcg_samples_w_HRD$WGS_AssayID,] %>% filter(Probability > 0.7) %>% nrow()


# relative number of HRDetect TRUE among HRD DEFICIENT status
HRDetect_res[HRDetect_res$WGS_AssayID %in% ppcg_samples_w_HRD$WGS_AssayID,] %>% filter(Probability > 0.7) %>% nrow() / length(ppcg_samples_w_HRD$WGS_AssayID)*100

# relative number of HRDetect TRUE among HRD MAYBE.DEF status
HRDetect_res[(HRDetect_res$WGS_AssayID %in% ppcg_samples_maybe_HRD$WGS_AssayID),] %>% filter(Probability > 0.7) %>% nrow() / length(ppcg_samples_maybe_HRD$WGS_AssayID)*100

# relative number of HRDetect TRUE among HRD PROFICIENT status
HRDetect_res[HRDetect_res$WGS_AssayID %in% ppcg_samples_wo_HRD$WGS_AssayID,] %>% filter(Probability > 0.7) %>% nrow() / length(ppcg_samples_wo_HRD$WGS_AssayID)*100


# how many ppcg samples with HRD=DEFICIENT
ppcg_samples_w_HRD %>% nrow()


# plotting
HRDetect_res <- HRDetect_res %>% left_join(PPCG_feature_chart %>% dplyr::select(WGS_AssayID,HRD)) 

plot <- HRDetect_res %>% dplyr::select(WGS_AssayID,Probability,HRD)


p <- ggplot(HRDetect_res, aes(x=HRD, y=Probability)) + 
  geom_boxplot(outlier.shape = NA) + geom_jitter(shape=16, position=position_jitter(0.2)) + theme_classic()
p







