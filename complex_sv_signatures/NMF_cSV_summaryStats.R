rm(list=ls())
library(tidyverse)
library(cowplot)
library(googlesheets4)
library(stringr)


## load data
exposure <- PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current_20240410", na = c("NA", "nan")) %>% dplyr::select(WGS_AssayID,selected_one_primary_per_donor,no_cSV_sig_prop:cSV_sig_6_prop,cSV_sig_1:cSV_sig_6)
clinical_data <- read.table("/Users/gdn417/Library/CloudStorage/Dropbox-WeischenfeldtLab/projects/prostate/PPCG/PPCG_donors_clinical.20230226.shared.combimets.joachim.csv", as.is = TRUE, sep = ",", header = TRUE)



############################################
# sample contribution (exposure per sample)
############################################
# get primary samples
exposure <- exposure %>% filter(selected_one_primary_per_donor == TRUE)
exposure <- exposure %>% dplyr::select(-selected_one_primary_per_donor)

# remove rows with NAs
exposure <- exposure[complete.cases(exposure),]

# order sig by most dominance
colSums(exposure[,c(9:14)])

# add age to exposure
exposure$ppcg_donor_id <- substr(exposure$WGS_AssayID, start = 1, stop = 8)
exposure <- exposure %>% left_join(clinical_data %>% dplyr::select(ppcg_donor_id,age_at_tumour_collection), by = "ppcg_donor_id")


# order by age
#exposure <- exposure %>% arrange(desc(age_at_tumour_collection))
#exposure$order <- 1:nrow(exposure)


# reorder by sig1 first, then sig2, etc.
exposure <- exposure %>% arrange(-cSV_sig_1_prop,-cSV_sig_2_prop,-cSV_sig_3_prop,-cSV_sig_4_prop,
                                      -cSV_sig_5_prop,-cSV_sig_6_prop,-no_cSV_sig_prop)
exposure$order <- 1:nrow(exposure)


# reformat for plotting
exposure <- subset(exposure, select = -c(cSV_sig_1:cSV_sig_6,ppcg_donor_id,age_at_tumour_collection))
colnames(exposure) <- c("WGS_AssayID","no_cSV_sig", paste0("sig_",1:(ncol(exposure)-3)),"order")
exposure <- exposure %>% gather(key = signature, value = exposure, -WGS_AssayID,-order)



ggplot(exposure, aes(fill=signature, y=exposure, x=reorder(WGS_AssayID, order))) + 
  geom_bar(position="fill", stat="identity") + xlab("Sample") + ylab("Contribution") + labs(fill = "Signature") + theme_classic() +
  theme(axis.line=element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
  scale_fill_manual(values=c("black", "darkred", "#56B4E9", "#E69F00", "purple", "darkgreen", "yellow"))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/nmf/prostateSpecific_replTiming/ppcg_primaries_optimal_sigs/n100_s13_final/seed_1234/SV_contribution_per_sample_w_legend_test.pdf", width = 90, height = 8, limitsize = FALSE)

# w/o legend
ggplot(exposure, aes(fill=signature, y=exposure, x=reorder(WGS_AssayID, order))) + 
  geom_bar(position="fill", stat="identity") + xlab("Sample") + ylab("Contribution") + labs(fill = "Signature") + theme_classic() +
  theme(axis.line=element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(), legend.position = "none", axis.text.y = element_text(size = 150), axis.title = element_text(size = 180)) +
scale_fill_manual(values=c("black", "darkred", "#56B4E9", "#E69F00", "purple", "darkgreen", "yellow"))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/nmf/prostateSpecific_replTiming/ppcg_primaries_optimal_sigs/n100_s13_final/seed_1234/SV_contribution_per_sample_wo_legend_test.pdf", width = 90, height = 45, limitsize = FALSE)




# Notes:
# No signature with exposure in all samples
# 26 samples with no age info

