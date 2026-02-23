# this script calculates stats for the manuscript (15/04/2024)
rm(list = ls())
library(googlesheets4)
library(tidyverse)

# load data
PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current", na = c("NA", "nan"))
TDP_samples <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPsamples.txt", sep = "\t", as.is = TRUE, header = TRUE)
cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)



## preprocess
PPCG_feature_chart <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE & cSV == TRUE)
cSV_complete_samples <- PPCG_feature_chart %>% dplyr::select(WGS_AssayID) %>% pull()



## cSV stats
simple_SV_classes <- c("Balanced inversion", "Unbalanced translocation", "Deletion", "Tandem duplication",
                        "Unbalanced inversion", "Balanced translocation")
complex_SV_classes <- c("Complex unclassified", "Local 2-jumps", "Chromothripsis", "Trans plus", "Chromoplexy","Templated insertion","Foldback")

# deletion proportions of simple SVs
(cSVc %>% filter(cSV_labels_big_cat == "Deletion") %>% nrow) / (cSVc %>% filter(cSV_labels_big_cat %in% simple_SV_classes) %>%  nrow())*100



# calculate TDP proportions
nrow(TDP_samples) / length(cSV_complete_samples) * 100

# TD proportion range in TDP samples
min(TDP_samples$TD_prop)
max(TDP_samples$TD_prop)


## check cSV4 and cSV5 presence in TDP samples
PPCG_feature_chart %>% filter(WGS_AssayID %in% TDP_samples$sample) %>% dplyr::select(cSV_sig_1:cSV_sig_6)


## chromothripsis stats
# avg number of SVs in events
chromothripsis_size <- cSVc %>% filter(cSV_labels_big_cat == "Chromothripsis") %>% group_by(tumour) %>% count(name = "SV_size")
mean(chromothripsis_size$SV_size)
median(chromothripsis_size$SV_size)
max(chromothripsis_size$SV_size)




## number of samples with complex SV
(cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Chromothripsis") %>% distinct(tumour) %>% nrow()) / length(cSV_complete_samples)*100
(cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Foldback") %>% distinct(tumour) %>% nrow()) / length(cSV_complete_samples)*100
(cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Templated insertion") %>% distinct(tumour) %>% nrow()) / length(cSV_complete_samples)*100
(cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Local 2-jumps") %>% distinct(tumour) %>% nrow()) / length(cSV_complete_samples)*100
(cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Chromoplexy") %>% distinct(tumour) %>% nrow()) / length(cSV_complete_samples)*100
(cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Trans plus") %>% distinct(tumour) %>% nrow()) / length(cSV_complete_samples)*100



# events of complex SV
chromoplexy_events <- cSVc %>% group_by(tumour) %>% filter(cSV_labels_big_cat == "Chromoplexy") %>% distinct(V13) %>% count(name = "events")
mean(chromoplexy_events$events)
max(chromoplexy_events$events)




## noCIN: Stats on noCIN sample counts with hi ARBS and +/- chromoplexy +/- ETS
# find high ARBS value
hi_ARBS_SV_threshold <- unname(quantile(PPCG_feature_chart[,"ARBS_SV", drop=TRUE])[4])
noCIN_samples_high_ARBS <- PPCG_feature_chart %>% filter(NoCIN_prop == 1 &  ARBS_SV > hi_ARBS_SV_threshold) %>% distinct(WGS_AssayID) %>% pull()
noCIN_samples_w_ETS_high_ARBS <- PPCG_feature_chart %>% filter(NoCIN_prop == 1 &  ARBS_SV > hi_ARBS_SV_threshold & ETS == TRUE) %>% distinct(WGS_AssayID) %>% pull()

# noCIN + high ARBS-SV + chromoplexy
(cSVc %>% filter((tumour %in% noCIN_samples_high_ARBS) & cSV_labels_big_cat == "Chromoplexy") %>% distinct(tumour) %>% nrow()) / length(noCIN_samples_high_ARBS) * 100

# noCIN + high ARBS-SV + ETS
length(noCIN_samples_w_ETS_high_ARBS) / length(noCIN_samples_high_ARBS) * 100

# noCIN + high ARBS-SV + ETS + chromoplexy
(cSVc %>% filter((tumour %in% noCIN_samples_w_ETS_high_ARBS) & cSV_labels_big_cat == "Chromoplexy") %>% distinct(tumour) %>% nrow()) / length(noCIN_samples_high_ARBS) * 100


