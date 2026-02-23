rm(list = ls())
library(tidyverse)
library(stringr)



# load data
cSVc <- read.table("../../data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
clinical_data <- read.table("/Users/gdn417/Library/CloudStorage/Dropbox-WeischenfeldtLab/projects/prostate/PPCG/PPCG_donors_clinical.20230226.shared.combimets.joachim.csv", as.is = TRUE, sep = ",", header = TRUE)

# convert sample ID into donor ID level
cSVc$donor_ID <- str_split(cSVc$tumour, pattern = "[:alpha:]\\_", simplify = TRUE)[,1]

# remove "not applicable" and "missing"
unique(clinical_data$age_at_tumour_collection) # check
clinical_data %>% filter((age_at_tumour_collection %in% c("not applicable", "missing"))) %>% nrow() # 14 "not applicable"/"missing" in total
clinical_data <- clinical_data %>% filter(!(age_at_tumour_collection %in% c("not applicable", "missing")))
unique(clinical_data$age_at_tumour_collection) # check
clinical_data$age_at_tumour_collection <- as.numeric(clinical_data$age_at_tumour_collection)

# make EOPC/LOPC sample list
EOPC_samples <- clinical_data %>% filter(age_at_tumour_collection < 55) %>% dplyr::select(ppcg_donor_id) %>% pull()
LOPC_samples <- clinical_data %>% filter(age_at_tumour_collection > 55) %>% dplyr::select(ppcg_donor_id) %>% pull()

# split cSV data into EOPC/LOPC
cSVc_EOPC <- cSVc[cSVc$donor_ID %in% EOPC_samples,]
cSVc_LOPC <- cSVc[cSVc$donor_ID %in% LOPC_samples,]
length(unique(cSVc$tumour)) - (length(unique(cSVc_LOPC$tumour)) + length(unique(cSVc_EOPC$tumour))) - 14 # seems like the clinical data is missing some samples other than the "not applicable" and "missing" (14 in total)


# write data
write.table(cSVc_EOPC, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_EOPC_unique_primaries_complex_sv_w_CT_n_clust_size.bedpe", row.names = FALSE, quote = FALSE, sep = "\t")
write.table(cSVc_LOPC, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_LOPC_unique_primaries_complex_sv_w_CT_n_clust_size.bedpe", row.names = FALSE, quote = FALSE, sep = "\t")
