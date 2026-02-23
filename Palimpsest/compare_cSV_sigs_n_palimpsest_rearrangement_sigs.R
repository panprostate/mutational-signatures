rm(list = ls())
library(tidyverse)
library(corrplot)
library(googlesheets4)
library(gridExtra)
library(openxlsx)

## load data
PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1RhcVXRlqTlXDzyADeoFdOb1A-VOY8HLn5pv3geTsREI/edit?gid=939874940#gid=939874940", sheet = "Current", na = c("NA", "nan"))
rearrangement_sigs <- read.csv2("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/palimpsest/PPCG/palimpsest_v200/contributions_per_sample.csv", header = TRUE)
sv_mut_sig_prob <- read.csv2("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/palimpsest/PPCG/palimpsest_v200/sv_mut_sig_prob.csv", header = TRUE)



cSV_sigs <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE & cSV == TRUE) %>% dplyr::select(WGS_AssayID,cSV_sig_1:cSV_sig_6,no_cSV_sig_prop:cSV_sig_6_prop)


rearrangement_cat_bins_prop <- sv_mut_sig_prob %>% group_by(Category1) %>% summarise(rearrangement_1 = sum(SV_denovo_1.prob),
                                                      rearrangement_2 = sum(SV_denovo_2.prob),
                                                      rearrangement_3 = sum(SV_denovo_3.prob),
                                                      rearrangement_4 = sum(SV_denovo_4.prob),
                                                      rearrangement_5 = sum(SV_denovo_5.prob),
                                                      rearrangement_6 = sum(SV_denovo_6.prob),
                                                      rearrangement_7 = sum(SV_denovo_7.prob),
                                                      rearrangement_8 = sum(SV_denovo_8.prob),
                                                      rearrangement_9 = sum(SV_denovo_9.prob),
                                                      rearrangement_10 = sum(SV_denovo_10.prob),)

write.xlsx(rearrangement_cat_bins_prop, "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/palimpsest/PPCG/palimpsest_v200/rearrangement_cat_bins_prop.xlsx")



type <- "raw_exposure"
#type <- "prop_exposure"
if(type == "raw_exposure"){
  cSV_sigs <- cSV_sigs %>% dplyr::select(-c(no_cSV_sig_prop:cSV_sig_6_prop))
  rearrangement_sigs <- rearrangement_sigs %>% dplyr::select(X,sig_nums.SV_denovo_1:sig_nums.SV_denovo_10)
  
  cSV_sigs <- cSV_sigs[cSV_sigs$cSV_sig_1 != "",]
  cSV_sigs$cSV_sig_1 <- as.numeric(cSV_sigs$cSV_sig_1)
  cSV_sigs$cSV_sig_2 <- as.numeric(cSV_sigs$cSV_sig_2)
  cSV_sigs$cSV_sig_3 <- as.numeric(cSV_sigs$cSV_sig_3)
  cSV_sigs$cSV_sig_4 <- as.numeric(cSV_sigs$cSV_sig_4)
  cSV_sigs$cSV_sig_5 <- as.numeric(cSV_sigs$cSV_sig_5)
  cSV_sigs$cSV_sig_6 <- as.numeric(cSV_sigs$cSV_sig_6)
}
if(type == "prop_exposure"){
  cSV_sigs <- cSV_sigs %>% dplyr::select(WGS_AssayID,no_cSV_sig_prop:cSV_sig_6_prop)
  rearrangement_sigs <- rearrangement_sigs %>% dplyr::select(X, sig_props.SV_denovo_1:sig_props.SV_denovo_10)
  
  cSV_sigs <- cSV_sigs[cSV_sigs$cSV_sig_1_prop != "",]
  cSV_sigs$no_cSV_sig_prop <- as.numeric(cSV_sigs$no_cSV_sig_prop)
  cSV_sigs$cSV_sig_1_prop <- as.numeric(cSV_sigs$cSV_sig_1_prop)
  cSV_sigs$cSV_sig_2_prop <- as.numeric(cSV_sigs$cSV_sig_2_prop)
  cSV_sigs$cSV_sig_3_prop <- as.numeric(cSV_sigs$cSV_sig_3_prop)
  cSV_sigs$cSV_sig_4_prop <- as.numeric(cSV_sigs$cSV_sig_4_prop)
  cSV_sigs$cSV_sig_5_prop <- as.numeric(cSV_sigs$cSV_sig_5_prop)
  cSV_sigs$cSV_sig_6_prop <- as.numeric(cSV_sigs$cSV_sig_6_prop)
}

colnames(rearrangement_sigs)[2:11] <- paste0("rearrangement_",1:10)
colnames(rearrangement_sigs)

#### spearman correlation
# combine data
mut_data <- cSV_sigs %>% left_join(rearrangement_sigs, by = c("WGS_AssayID" = "X")) %>% dplyr::select(-WGS_AssayID)


# make Spearman correlation matrix
corr_mat=cor(mut_data,method="s")

# save correlation matrix as a table
corr_mat_table <- as.data.frame(corr_mat)
corr_mat_table$signature <- rownames(corr_mat_table)
corr_mat_table <- corr_mat_table %>% relocate(signature, .before = cSV_sig_1)
corr_mat_table <- corr_mat_table %>% `rownames<-`( NULL )

write.xlsx(corr_mat_table, "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/palimpsest/PPCG/palimpsest_v200/corr_cSV_rearrangement_table.xlsx")


