rm(list=ls())
source("../aux_functions/label_cSVs.R")
library(ggplot2)
library(stringr)
library(tidyverse)
library(googlesheets4)

useCombimet <- FALSE

if(!useCombimet){
    cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", as.is = TRUE, header = TRUE)
}


if(useCombimet){ # not fully implemented: e.g. change variable name: cSVc_combimet --> cSVc
    #
    # NB: REMEMBER TO USE THE CORRECT DATA: PRIMARIES, NOT ALL SAMPLE DATA!!
    #
    
    
    # check that all combimet samples exists in all PPCG metadata... Yes they do
    all(combimet_metadata[,"PPCG.sample.ID"] %in% metadata[,"PPCG_Sample_ID"])
}

metadata <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current", na = c("NA", "nan"))


if(useCombimet){ # not fully implemented
    # filter: remove combimet metastasis samples from PPCG in cSVc results
    length(unique(cSVc$tumour))
    cSVc <- cSVc[!(cSVc$tumour %in% combimet_metadata[combimet_metadata$primary.or.metastasis == "metastasis", "PPCG.sample.ID"]),]
    length(unique(cSVc$tumour))
    
    #any(cSVc$tumour %in% combimet_metadata[combimet_metadata$primary.or.metastasis == "metastasis","PPCG.sample.ID"]) # check that no metastasis samples exists in the updated data
}


# label each sample in cSVc results with the nationality
cSVc <- cSVc %>% left_join(metadata %>% dplyr::select(WGS_AssayID,country = Country), by = c("tumour" = "WGS_AssayID"))

# number of SVs for each country
table(cSVc$country)

# number of patients for each country
cSVc$donor <- str_split(cSVc$tumour, pattern = "[[:alpha:]]_", simplify = TRUE)[,1]
as_tibble(cSVc) %>% group_by(country) %>% distinct(donor) %>% count()



get_cohort_prop <- function(cSVc){
    cSV_germany <- as.data.frame(table(cSVc[cSVc$country == "Germany","cSV_labels"]))
    cSV_germany$country <- "Germany"
    cSV_germany$Percentage <- cSV_germany$Freq / sum(cSV_germany$Freq)*100
    
    cSV_australia <- as.data.frame(table(cSVc[cSVc$country == "Australia","cSV_labels"]))
    cSV_australia$country <- "Australia"
    cSV_australia$Percentage <- cSV_australia$Freq / sum(cSV_australia$Freq)*100
    
    cSV_UK <- as.data.frame(table(cSVc[cSVc$country == "UK","cSV_labels"]))
    cSV_UK$country <- "UK"
    cSV_UK$Percentage <- cSV_UK$Freq / sum(cSV_UK$Freq)*100
    
    cSV_canada <- as.data.frame(table(cSVc[cSVc$country == "Canada","cSV_labels"]))
    cSV_canada$country <- "Canada"
    cSV_canada$Percentage <- cSV_canada$Freq / sum(cSV_canada$Freq)*100
    
    
    
    cSV_denmark <- as.data.frame(table(cSVc[cSVc$country == "Denmark","cSV_labels"]))
    cSV_denmark$country <- "Denmark"
    cSV_denmark$Percentage <- cSV_denmark$Freq / sum(cSV_denmark$Freq)*100
    
    cSV_finland <- as.data.frame(table(cSVc[cSVc$country == "Finland","cSV_labels"]))
    cSV_finland$country <- "Finland"
    cSV_finland$Percentage <- cSV_finland$Freq / sum(cSV_finland$Freq)*100
    
    cSV_france <- as.data.frame(table(cSVc[cSVc$country == "France","cSV_labels"]))
    cSV_france$country <- "France"
    cSV_france$Percentage <- cSV_france$Freq / sum(cSV_france$Freq)*100
    
    cSV_for_stacked_barplot <- rbind(cSV_germany, cSV_australia, cSV_UK, cSV_canada, cSV_denmark, cSV_finland, cSV_france)
    
    return(cSV_for_stacked_barplot)
}

cSV_for_stacked_barplot <- get_cohort_prop(cSVc)

cSVc %>% filter(country == "France" & cSV_labels_big_cat == "Tandem duplication") %>% distinct(tumour)
cSVc %>% filter(country == "France" & cSV_labels_big_cat == "Tandem duplication") %>% nrow()

cSVc %>% group_by(tumour) %>%  filter(country == "France" & cSV_labels_big_cat == "Tandem duplication") %>% count()

cSVc %>% filter(country == "Germany" & cSV_labels_big_cat == "Tandem duplication") %>% distinct(tumour)
cSVc %>% filter(country == "Germany" & cSV_labels_big_cat == "Tandem duplication") %>% nrow()

# Stacked + percent 
ggplot(cSV_for_stacked_barplot, aes(fill=country, y=Percentage, x=reorder(Var1, Percentage))) + 
    geom_bar(position="fill", stat="identity") + 
    geom_text(aes(label = paste0(Freq," (",round(Percentage, digits = 2),"%)")), position = position_fill(vjust = 0.5), size = 4) +
    coord_flip() + ggtitle("cSV count") + xlab("Single SV contribution") + theme_classic()
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/QC/SV_contribution_PPCG.pdf", height = 7, width = 13)



table(cSVc[cSVc$country == "Germany","cSV_labels"])
table(cSVc[cSVc$country == "Australia","cSV_labels"])



########################################################################
# CT chr10 hotspot validation
########################################################################
samples_w_CT_hotspot_chr10 <- read.table("../data/chromothripsis/samples_w_CT_hotspot_chr10", as.is = TRUE, header = TRUE)


#### all SVs for samples with CT in chr10:87,500,000-92,000,000
CT_hotspot_chr10_validation_data <- cSVc[cSVc$tumour %in% samples_w_CT_hotspot_chr10$tumour,]
CT_vali_for_stacked_barplot <- get_cohort_prop(CT_hotspot_chr10_validation_data)

ggplot(CT_vali_for_stacked_barplot, aes(fill=country, y=Percentage, x=reorder(Var1, Percentage))) + 
    geom_bar(position="fill", stat="identity") + 
    geom_text(aes(label = paste0(Freq," (",round(Percentage, digits = 2),"%)")), position = position_fill(vjust = 0.5), size = 4) +
    coord_flip() + ggtitle("All SVs for samples with CT in chr10 hotspot [cSV count]") + xlab("Single SV contribution")
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/QC/PPCG/validation_all_SV_for_samples_w_CT_in_chr10_hotspot.pdf", height = 7, width = 13)


#### SVs (all samples) in CT hotspot region (chr10:87,500,000-92,000,000)
CT_hotspot_chr10_validation_data <- cSVc %>% filter(((V1 == 10 & V11 >= 87500000 & V11 <= 92000000) | (V4 == 10 & V12 >= 87500000 & V12 <= 92000000)))
CT_vali_for_stacked_barplot <- get_cohort_prop(CT_hotspot_chr10_validation_data)

ggplot(CT_vali_for_stacked_barplot, aes(fill=country, y=Percentage, x=reorder(Var1, Percentage))) + 
    geom_bar(position="fill", stat="identity") + 
    geom_text(aes(label = paste0(Freq," (",round(Percentage, digits = 2),"%)")), position = position_fill(vjust = 0.5), size = 4) +
    coord_flip() + ggtitle("(All samples) SVs in CT hotspot region [cSV count]") + xlab("Single SV contribution")
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/QC/PPCG/validation_SV_in_CT_chr10_hotspot_all_samples.pdf", height = 7, width = 13)








###################################################################
# check distribution of exposure (SBS and CX) between the cohorts
###################################################################
sbs_test <- rbind(metadata %>% filter(Country == "France" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "France"),
                  metadata %>% filter(Country == "Germany" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "Germany"),
                  metadata %>% filter(Country == "Denmark" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "Denmark"),
                  metadata %>% filter(Country == "Canada" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "Canada"),
                  metadata %>% filter(Country == "UK" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "UK"),
                  metadata %>% filter(Country == "Australia" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "Australia"),
                  metadata%>% filter(Country == "Finland" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(SBS1_scaled:SBSD_scaled) %>% mutate(country = "Finland"))

sbs_test <- sbs_test[complete.cases(sbs_test),]
sbs_test <- sbs_test %>% gather(key = SBS_class, value = exposure, -country)
sbs_test$exposure <- as.numeric(sbs_test$exposure)

ggplot(sbs_test, aes(x=SBS_class, y=exposure, fill=country)) + 
  geom_boxplot(position=position_dodge(1)) + theme_classic()
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/QC/sbs_exposure_per_cohort.pdf", height = 5, width = 20)


cx_test <- rbind(metadata %>% filter(Country == "France" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "France"),
                 metadata %>% filter(Country == "Germany" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "Germany"),
                 metadata %>% filter(Country == "Denmark" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "Denmark"),
                 metadata %>% filter(Country == "Canada" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "Canada"),
                 metadata %>% filter(Country == "UK" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "UK"),
                 metadata %>% filter(Country == "Australia" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "Australia"),
                 metadata%>% filter(Country == "Finland" & selected_one_primary_per_donor == TRUE) %>% dplyr::select(CX1_scaled:CX11_scaled) %>% mutate(country = "Finland"))

cx_test <- cx_test[complete.cases(cx_test),]
cx_test <- cx_test %>% gather(key = cx_class, value = exposure, -country)
cx_test$exposure <- as.numeric(cx_test$exposure)

ggplot(cx_test, aes(x=cx_class, y=exposure, fill=country)) + 
  geom_boxplot(position=position_dodge(1)) + theme_classic()
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/QC/cx_exposure_per_cohort.pdf", height = 5, width = 20)





