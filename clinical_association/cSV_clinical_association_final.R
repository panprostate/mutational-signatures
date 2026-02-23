rm(list = ls())
library(tidyverse)
library(stringr)
library(ggplot2)
library(cowplot)
library(boot)
library(biomaRt)
library(googlesheets4)
library(ggpubr)
source("../label_cSVs.R")

zero_threshold <- 5e-8
scaling <- FALSE
LOPC_subset <- TRUE

plot_probabilities <- function(fitted_values, response, label_1, label_0, col1, col2, title, outDir){
  #
  # This function plot predicted probabilities
  #
  
  if(FALSE){ # for testing purposes
    fitted_values <- glm.fit$fitted.values
    response <- logRegData_new_PPCG_risk_score$response
    label_1 <- "high-inter"
    label_0 <- "low"
    col1 <- "red"
    col2 <- "black"
    title <- "New PPCG Risk Category"
  }
  
  predicted_data <- data.frame(prob=fitted_values, response=response)
  predicted_data$response_label <- ifelse(predicted_data$response == 1, label_1,label_0)
  predicted_data$response <- as.numeric(levels(predicted_data$response))[predicted_data$response]
  predicted_data <- predicted_data[order(predicted_data$prob, decreasing = FALSE),]
  predicted_data$rank <- 1:nrow(predicted_data)
  
  # choose 100 random points (not implemented)
  
  
  ggplot(data = predicted_data, aes(x=rank, y=prob)) +
    geom_line(size=2,color="steelblue") +
    geom_jitter(aes(x=rank, y=as.numeric(response), color=response_label), alpha=0.5, height = 0.02) +
    #geom_point(aes(x=rank, y=as.numeric(response), color=response_label, alpha=0.0001, stroke = 0)) +
    #geom_point(aes(color=response), alpha=1, shape=1, stroke=2) +
    xlab("Index") + ylab("Predicted prob") + ggtitle(title) +
    scale_color_manual(values = c(col1,col2)) +
    theme_classic()
  ggsave(outDir, width = 7, height = 5)
}


plot_circlePlot <- function(feature_data, xlabel, height, width, outFileName, adjust_dots_y_pos = .4){
  # plot (taken from correlations.R. Probably also implement clustering either inside or outside of function)
  ggplot(feature_data, aes(x=predictor, y=label)) +
    #geom_point(aes(size=-log10(`Pr(>|z|)`), fill = "black"), shape=21) + # use this for getting thin edge on cirlces (useful with ES~=0)
    geom_point(aes(size=-log10(`Pr(>|z|)`), colour = `z value`)) +
    scale_color_gradient2(low="blue",high="red") +
    geom_text(aes(label = ifelse(fdr < 0.05,".","")), size = 7, nudge_y = adjust_dots_y_pos) +
    theme(panel.background = element_blank()) +
    #scale_fill_manual(values = sv_colors) +
    theme(axis.line = element_blank(),
          panel.grid.major.y = element_line(colour = "black", size = 0.05),
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) + # NB: color order has to be manually set
    xlab(xlabel) + ylab("Clinical feature") # for clinical association plot
  #xlab(xlabel) + ylab("Biallelic inactivated gene") # for biallelic plot
  ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/circleplot/", outFileName), height = height, width = width)
  
}


#### load data
cSVc <- read.table("../../data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", as.is = TRUE, sep = "\t", header = TRUE)
clinical_data <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/PPCG_donors_clinical.latest.csv", as.is = TRUE, sep = ",", header = TRUE)
pepci_score <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/PEPCI_score/Anno.PPCG.all.with.mets.info.txt", as.is = TRUE, sep = "\t", header = TRUE)
sig_contribution <- read_sheet("https://docs.google.com/spreadsheets/d/1RhcVXRlqTlXDzyADeoFdOb1A-VOY8HLn5pv3geTsREI/edit?pli=1&gid=939874940#gid=939874940", sheet = "Current", na = c("NA", "nan"))
cSV_EOPC <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_EOPC_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", as.is = TRUE, header = TRUE, sep = "\t")
cSV_LOPC <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_LOPC_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", as.is = TRUE, header = TRUE, sep = "\t")


## preprocess data
# filter: get unique primary samples
sig_contribution <- sig_contribution %>% filter(selected_one_primary_per_donor == TRUE)


# get signature columns
#sig_contribution <- sig_contribution %>% dplyr::select(WGS_AssayID,cSV_sig_1:cSV_sig_6,cSV_sig_1_scaled:cSV_sig_6_scaled,CX1_scaled:CX11_scaled) # analysis with CX signatures included
sig_contribution <- sig_contribution %>% dplyr::select(WGS_AssayID,cSV_sig_1:cSV_sig_6) # analysis without CX signatures included

# convert sigs to numeric
sig_contribution$cSV_sig_1 <- as.numeric(sig_contribution$cSV_sig_1)
sig_contribution$cSV_sig_2 <- as.numeric(sig_contribution$cSV_sig_2)
sig_contribution$cSV_sig_3 <- as.numeric(sig_contribution$cSV_sig_3)
sig_contribution$cSV_sig_4 <- as.numeric(sig_contribution$cSV_sig_4)
sig_contribution$cSV_sig_5 <- as.numeric(sig_contribution$cSV_sig_5)
sig_contribution$cSV_sig_6 <- as.numeric(sig_contribution$cSV_sig_6)


# remove rows with NAs
sig_contribution <- na.omit(sig_contribution)

# z scale signature exposure
if(scaling){
  sig_contribution[,2:ncol(sig_contribution)] <- scale(sig_contribution[,2:ncol(sig_contribution)])
}


# transpose signature matrix
sig_contribution_samples <- sig_contribution$WGS_AssayID
sig_contribution <- sig_contribution %>% dplyr::select(-WGS_AssayID)
sig_contribution <- as.data.frame(t(sig_contribution))
colnames(sig_contribution) <- sig_contribution_samples


# count nr of samples with each signature
samples_w_signature_count <- c(sum(sig_contribution[1,] > 0),
                               sum(sig_contribution[2,] > 0),
                               sum(sig_contribution[3,] > 0),
                               sum(sig_contribution[4,] > 0),
                               sum(sig_contribution[5,] > 0),
                               sum(sig_contribution[6,] > 0),
                               sum(sig_contribution[7,] > 0))
samples_w_signatures <- data.frame(signature = c("noSig","sig_1","sig_2","sig_3","sig_4","sig_5","sig_6"),exposure = samples_w_signature_count)




# rename col due to name error (pccg -> ppcg)
colnames(clinical_data)
clinical_data <- clinical_data %>% dplyr::rename(new_ppcg_risk_category = new_pccg_risk_category)

# check out PPCG risk score
clinical_data %>% filter(new_metastatic_biology_indicator == "mets_biol") %>% distinct(new_ppcg_risk_category)
clinical_data %>% filter(new_metastatic_biology_indicator != "mets_biol" & psa_at_tumour_collection > 20) %>% distinct(new_ppcg_risk_category)
clinical_data %>% filter(gleason_high_risk_damico == 1) %>% distinct(new_ppcg_risk_category)
clinical_data %>% filter(t_stage_high_risk_damico == 1) %>% distinct(new_ppcg_risk_category)

clinical_data %>% filter(psa_at_tumour_collection > 20) %>% distinct(new_ppcg_risk_category)
clinical_data %>% filter(clin_t_stage == "T2c") %>% distinct(new_ppcg_risk_category)
clinical_data %>% filter(path_t_stage == "N1") %>% distinct(new_ppcg_risk_category)
clinical_data %>% distinct(clin_t_stage)


###################### assessment: correlation between exposure and nr of SVs ######################
samples <- cSVc %>% distinct(tumour) %>% pull()
cSV_counts <- cSVc %>% group_by(tumour) %>% count() %>% dplyr::rename(SV_count = n) %>% ungroup()
sig_contribution_long_format <- sig_contribution %>% gather(key = PPCG_Sample_ID, value = exposure)
exposure_sum_per_sample <- sig_contribution_long_format %>% group_by(PPCG_Sample_ID) %>% summarise(exp_sum = sum(exposure))%>% ungroup()

scatter_plot_data <- cSV_counts %>% left_join(exposure_sum_per_sample, by = c("tumour" = "PPCG_Sample_ID"))
ggplot(scatter_plot_data, aes(x=SV_count, y=exp_sum)) +
  geom_point() +
  geom_smooth(method=lm, se=FALSE, linetype="dashed",
              color="darkred") +
  theme_classic()

cor.test(scatter_plot_data$SV_count,scatter_plot_data$exp_sum, method = "pearson")
cor.test(scatter_plot_data$SV_count,scatter_plot_data$exp_sum, method = "spearman")

for(i in 1:length(samples)){
  
  print((sig_contribution_long_format %>% filter(PPCG_Sample_ID == samples[i]) %>% pull())*(cSV_counts %>% filter(tumour == samples[i]) %>% pull(n)))
}



# confounders
purity <- read.csv("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/Cellularity_Ploidy_Estimates_01_June_2020.csv.gz", as.is = TRUE, header = TRUE)
SNV_mutational_load <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/SNV_mutational_load.txt", as.is = TRUE, header = TRUE)
SV_mutational_load <- cSVc %>% group_by(tumour) %>% count() %>% ungroup() 
seq_depth <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/seq_depth.txt", as.is = TRUE, header = TRUE)

#### preprocess confounders: get ppcg_donor_id from sample id

## only use samples in cSVc (PPCG unique primaries)
ppcg_unique_primaries <- cSVc %>% distinct(tumour) %>% pull()

purity <- purity[purity$PPCG_Sample_ID %in% ppcg_unique_primaries,]
SNV_mutational_load <- SNV_mutational_load[SNV_mutational_load$PPCG_Sample_ID %in% ppcg_unique_primaries,]
seq_depth <- seq_depth[seq_depth$PPCG_Sample_ID %in% ppcg_unique_primaries,]

## get donor id & select relevant cols
purity$ppcg_donor_id <- str_split(purity$PPCG_Sample_ID, pattern = "[:alpha:]_", simplify = TRUE)[,1]
purity <- purity %>% dplyr::select(ppcg_donor_id, purity = Cellularity)

SNV_mutational_load$ppcg_donor_id <- str_split(SNV_mutational_load$PPCG_Sample_ID, pattern = "[:alpha:]_", simplify = TRUE)[,1]
SNV_mutational_load <- SNV_mutational_load %>% dplyr::select(ppcg_donor_id, SNV_mut_load = n)

SV_mutational_load$ppcg_donor_id <- str_split(SV_mutational_load$tumour, pattern = "[:alpha:]_", simplify = TRUE)[,1]
SV_mutational_load <- SV_mutational_load %>% dplyr::select(ppcg_donor_id, SV_mut_load = n)

seq_depth$ppcg_donor_id <- str_split(seq_depth$PPCG_Sample_ID, pattern = "[:alpha:]_", simplify = TRUE)[,1]
seq_depth <- seq_depth %>% dplyr::select(ppcg_donor_id, tum_total_depth = Tumour.total.depth)



# reformat snv_mutational load & seq depth and these as new files
if(FALSE){ # saving preprocessed file since original file is big (only used first time)
  library(data.table)
  
  # SNV mutational load
  SNV_mutational_load <- fread("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/Single_SNV_Annotation_File_01_June_2020.sorted.txt.gz", stringsAsFactors = FALSE, sep = "\t", header = TRUE)
  SNV_mutational_load_final <- SNV_mutational_load %>% group_by(PPCG_Sample_ID) %>% count() %>% ungroup()
  write.table(SNV_mutational_load_final, "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/SNV_mutational_load.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)
  
  # seq depth
  seq_depth <- fread("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/Sanger_QC_Metrics_01_June_2020.txt.gz", stringsAsFactors = FALSE, header = TRUE, sep = "\t")
  seq_depth_final <- seq_depth %>% dplyr::select(PPCG_Sample_ID,Tumour.total.depth)
  write.table(seq_depth_final, "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/seq_depth.txt", quote = FALSE, row.names = FALSE, col.names = TRUE)
}




#####################################################################################################################################################################
#                                                   CLINICAL ASSOCIATIONS (clinical features vs cSV signatures
#####################################################################################################################################################################



summary(as.matrix(sig_contribution)[6,, drop = TRUE])

cor.test(as.matrix(sig_contribution)[1,,drop=TRUE],as.matrix(sig_contribution)[6,,drop=TRUE], method = "pearson")


## preprocess data
predictors <- as.data.frame(t(as.matrix(sig_contribution)))
predictors$ppcg_donor_id <- str_split(rownames(predictors), pattern = "[:alpha:]_", simplify = TRUE)[,1]
#logRegData <- clinical_data %>% dplyr::select(ppcg_donor_id,new_ppcg_risk_category,
#                                              path_gleason_sum,gleason_predominantly,
#                                              gleason_less_predominantly,age_at_tumour_collection) %>% 
#  left_join(predictors, by = "ppcg_donor_id")
logRegData <- clinical_data %>% dplyr::select(ppcg_donor_id = record_id,
                                              path_gleason_sum,gleason_predominantly,
                                              gleason_less_predominantly,age_at_tumour_collection) %>% 
  left_join(predictors, by =  "ppcg_donor_id")



# get relevant PEPCI_scores (only primary samples)
pepci_score_primaries <- pepci_score %>% filter(Meth_Sample_Type == "TUM" & (Meth_Distance_To_WGS_Sample == "MATCHED" | Meth_Distance_To_WGS_Sample == "YES") & !is.na(Matching_WGS_Sample))
pepci_score_primaries <- pepci_score_primaries[pepci_score_primaries$Matching_WGS_Sample %in% ppcg_unique_primaries,] %>% distinct(Matching_WGS_Sample, .keep_all=TRUE)


# check that we have not any duplicated PPCG_Donor_Id
any(duplicated(pepci_score_primaries$PPCG_Donor_Id)) # FALSE == no duplicated samples

# merge PEPCI score with logRegData
logRegData <- logRegData %>% left_join(pepci_score_primaries %>% dplyr::select(PPCG_Donor_Id, PEPCI, PEPCI_l.h), by = c("ppcg_donor_id" = "PPCG_Donor_Id")) %>% relocate(PEPCI:PEPCI_l.h, .after = age_at_tumour_collection)





# rename sig columns to work with glm() function (REMEMBER: to adapt this line to the number of sigs in the data)
logRegData <- logRegData %>% dplyr::rename("sig_1" = "cSV_sig_1","sig_2" = "cSV_sig_2","sig_3" = "cSV_sig_3","sig_4" = "cSV_sig_4","sig_5" = "cSV_sig_5","sig_6" = "cSV_sig_6") # validation


## add confounders
logRegData <- logRegData %>% left_join(purity, by = "ppcg_donor_id")
logRegData <- logRegData %>% left_join(SNV_mutational_load, by = "ppcg_donor_id")
logRegData <- logRegData %>% left_join(SV_mutational_load, by = "ppcg_donor_id")
logRegData <- logRegData %>% left_join(seq_depth, by = "ppcg_donor_id")


#######################################################
# investigate confounders
#######################################################

# confounders vs signatures
pdf("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/confounder_plots/confounders_vs_sigs_spearman_cor.pdf", height = 15, width = 15)
par(mfrow=c(4,6))
for(i in 1:6){
  cor_test <- cor.test(logRegData[,"purity"], logRegData[,paste0("sig_",i)], method="spearman")
  plot(logRegData[,c("purity",paste0("sig_",i))], main = paste0("p=",format(cor_test$p.value, nsmall = 2),"\n", "cor=",format(cor_test$estimate, nsmall = 2)))
}
for(i in 1:6){
  cor_test <- cor.test(logRegData[,"SNV_mut_load"], logRegData[,paste0("sig_",i)], method="spearman")
  plot(logRegData[,c("SNV_mut_load",paste0("sig_",i))], main = paste0("p=",format(cor_test$p.value, nsmall = 2),"\n", "cor=",format(cor_test$estimate, nsmall = 2)))
}
for(i in 1:6){
  cor_test <- cor.test(logRegData[,"SV_mut_load"], logRegData[,paste0("sig_",i)], method="spearman")
  plot(logRegData[,c("SV_mut_load",paste0("sig_",i))], main = paste0("p=",format(cor_test$p.value, nsmall = 2),"\n", "cor=",format(cor_test$estimate, nsmall = 2)))
}
for(i in 1:6){
  cor_test <- cor.test(logRegData[,"tum_total_depth"], logRegData[,paste0("sig_",i)], method="spearman")
  plot(logRegData[,c("tum_total_depth",paste0("sig_",i))], main = paste0("p=",format(cor_test$p.value, nsmall = 2),"\n", "cor=",format(cor_test$estimate, nsmall = 2)))
}
dev.off()



##########################################
# 2024: make logit plot cSV (1/0) and age
##########################################

# 20250915 check normality for age
pdf("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/normality_check/hist_age_at_tumour_collection.pdf", height = 5, width = 5)
hist(logRegData$age_at_tumour_collection, xlab = "Age", main = "")
dev.off()
ggqqplot(logRegData$age_at_tumour_collection)
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/normality_check/qqplot_age_at_tumour_collection.pdf", height = 5, width = 5)

#### plots and p-values for signatures and age
logRegData_cSV_n_age <- logRegData %>% dplyr::select(ppcg_donor_id,age_at_tumour_collection,sig_1:tum_total_depth)

# remove rows containing NAs
logRegData_cSV_n_age <- na.omit(logRegData_cSV_n_age)
logRegData_cSV_n_age <- logRegData_cSV_n_age[logRegData_cSV_n_age$sig_1 != "",]

# remove "missing" category
unique(logRegData_cSV_n_age$age_at_tumour_collection)
logRegData_cSV_n_age <- logRegData_cSV_n_age[logRegData_cSV_n_age$age_at_tumour_collection != "missing",]
unique(logRegData_cSV_n_age$age_at_tumour_collection)


logRegData_cSV_n_age$age_at_tumour_collection <- as.numeric(logRegData_cSV_n_age$age_at_tumour_collection)

sig_nr <- "sig_6"
logRegData_cSV_n_age[logRegData_cSV_n_age[,sig_nr] > unname(quantile(as.numeric(logRegData_cSV_n_age[,sig_nr]))[4]),"response"] <- 1
logRegData_cSV_n_age[logRegData_cSV_n_age[,sig_nr] <= unname(quantile(as.numeric(logRegData_cSV_n_age[,sig_nr]))[4]),"response"] <- 0
logRegData_cSV_n_age$response <- factor(logRegData_cSV_n_age$response)


#### multiple linear regression: age vs cSV sigs

# multiple linear regression
lm.fit <- lm(formula = as.formula(paste0(sig_nr," ~ age_at_tumour_collection + purity +
                                           SNV_mut_load + SV_mut_load + tum_total_depth"))
                         , data = logRegData_cSV_n_age)
plot_data_cSV_n_age <- summary(lm.fit)


p.adjust(c(4.91e-07,0.548,0.413524,0.833153,0.0261,0.0737), method = "fdr")




ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=sig_1)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("cSV signature 1") + coord_cartesian(ylim=c(0,0.003))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_sigs_n_age/sig_1.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=sig_2)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("cSV signature 2") + coord_cartesian(ylim=c(0,0.003))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_sigs_n_age/sig_2.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=sig_3)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("cSV signature 3") + coord_cartesian(ylim=c(0,0.003))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_sigs_n_age/sig_3.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=sig_4)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("cSV signature 4") + coord_cartesian(ylim=c(0,0.003))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_sigs_n_age/sig_4.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=sig_5)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("cSV signature 5") + coord_cartesian(ylim=c(0,0.003))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_sigs_n_age/sig_5.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=sig_6)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("cSV signature 6") + ylim(c(0,0.003)) + coord_cartesian(ylim=c(0,0.003))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_sigs_n_age/sig_6.pdf", height = 3, width = 3)




###########################################################################
# signature cluster 1-8 and age as continuos variable
###########################################################################
sig_clusters <- read_sheet("https://docs.google.com/spreadsheets/d/1RhcVXRlqTlXDzyADeoFdOb1A-VOY8HLn5pv3geTsREI/edit?pli=1&gid=939874940#gid=939874940", sheet = "Current", na = c("NA", "nan"))
sig_clusters <- sig_clusters %>% filter(selected_one_primary_per_donor == TRUE)


logRegData_cSV_n_age <- logRegData %>% dplyr::select(ppcg_donor_id,age_at_tumour_collection,sig_1:tum_total_depth)

# add cluster
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% left_join(sig_clusters %>% dplyr::select(PPCG_Donor_ID,"CIN.IMF1_activity":"CIN.IMF8_activity","IMF1_assign":"IMF8_assign"), by = c("ppcg_donor_id" = "PPCG_Donor_ID"))

# convert CIN.IMFN_activity to numeric
logRegData_cSV_n_age$`IMF1_assign` <- as.numeric(logRegData_cSV_n_age$`IMF1_assign`)
logRegData_cSV_n_age$`IMF2_assign` <- as.numeric(logRegData_cSV_n_age$`IMF2_assign`)
logRegData_cSV_n_age$`IMF3_assign` <- as.numeric(logRegData_cSV_n_age$`IMF3_assign`)
logRegData_cSV_n_age$`IMF4_assign` <- as.numeric(logRegData_cSV_n_age$`IMF4_assign`)
logRegData_cSV_n_age$`IMF5_assign` <- as.numeric(logRegData_cSV_n_age$`IMF5_assign`)
logRegData_cSV_n_age$`IMF6_assign` <- as.numeric(logRegData_cSV_n_age$`IMF6_assign`)
logRegData_cSV_n_age$`IMF7_assign` <- as.numeric(logRegData_cSV_n_age$`IMF7_assign`)
logRegData_cSV_n_age$`IMF8_assign` <- as.numeric(logRegData_cSV_n_age$`IMF8_assign`)

# rename CIN.IMFN_activity
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_1_activity = `CIN.IMF1_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_2_activity = `CIN.IMF2_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_3_activity = `CIN.IMF3_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_4_activity = `CIN.IMF4_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_5_activity = `CIN.IMF5_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_6_activity = `CIN.IMF6_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_7_activity = `CIN.IMF7_activity`)
logRegData_cSV_n_age <- logRegData_cSV_n_age %>% rename(CIN_Cluster_8_activity = `CIN.IMF8_activity`)


# remove rows containing NAs
logRegData_cSV_n_age <- na.omit(logRegData_cSV_n_age)
logRegData_cSV_n_age <- logRegData_cSV_n_age[logRegData_cSV_n_age$`IMF1_assign` != "",]


# remove "missing" category
unique(logRegData_cSV_n_age$age_at_tumour_collection)
logRegData_cSV_n_age <- logRegData_cSV_n_age[logRegData_cSV_n_age$age_at_tumour_collection != "missing",]
unique(logRegData_cSV_n_age$age_at_tumour_collection)


logRegData_cSV_n_age$age_at_tumour_collection <- as.numeric(logRegData_cSV_n_age$age_at_tumour_collection)




cluster_nr <- "IMF1_assign"
logRegData_cSV_n_age$response <- factor(logRegData_cSV_n_age[,cluster_nr])




#### multiple linear regression: age vs clusters
CIN_cluster_nr <- "CIN_Cluster_8_activity"
# multiple linear regression
lm.fit <- lm(formula = as.formula(paste0(CIN_cluster_nr," ~ age_at_tumour_collection + purity +
                                           SNV_mut_load + SV_mut_load + tum_total_depth"))
             , data = logRegData_cSV_n_age)
plot_data_cluster_n_age <- summary(lm.fit)


p.adjust(c(0.030508,0.91318,0.0502,0.9473,0.216,0.000181,0.78679,0.011525), method = "fdr")



ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_1_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 1") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_1_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_2_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 2") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_2_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_3_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 3") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_3_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_4_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 4") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_4_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_5_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 5") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_5_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_6_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 6") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_6_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_7_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 7") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_7_activity.pdf", height = 3, width = 3)

ggplot(logRegData_cSV_n_age, aes(x=age_at_tumour_collection, y=CIN_Cluster_8_activity)) +
  geom_smooth(method=lm , color="black", fill="grey", se=TRUE) + theme_classic() +
  xlab("Age") + ylab("CIN cluster 8") + coord_cartesian(ylim=c(0,0.5))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/clinical_association/lm_cluster_n_age/CIN_Cluster_8_activity.pdf", height = 3, width = 3)

