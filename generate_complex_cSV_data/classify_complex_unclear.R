# This script integrate shatterseek CT calls into cSVc calls (complex unclassified calls)
rm(list=ls())
options(tibble.width = 1000)
library(data.table)
library(tidyverse)
library(stringr)
source("../label_cSVs.R")
source("shatterseek_cSVc_overlap_functions.R")

data_type <- "PPCG"
#data_type <- "combimet"
onlyCanonical <- FALSE

########################################################
# load data 
########################################################


if(data_type == "PPCG"){
  chromothripsis_calls <- data.frame(read_tsv(file = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/shatterseek/PPCG_CT_HIGH_conf_calls.tsv"))
  cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/raw_merged_cSV_data/PPCG_merged_complex_sv_classification.bedpe", sep = "\t", as.is = TRUE)
}
if(data_type == "combimet"){
  chromothripsis_calls <- data.frame(read_tsv(file = "/Users/gdn417/Documents/combimet/results/shatterseek/combimet_CT_HIGH_conf_calls.tsv"))
  cSVc <- read.table("/Users/gdn417/Documents/combimet/data/cSVc_data/raw_merged_cSV_data/combimet_merged_complex_sv_classification.bedpe", sep = "\t", as.is = TRUE)
}



cSVc$tumour <- str_split(cSVc$V7, pattern = ":", simplify = TRUE)[,1]



# assign shatterseek_chromothripsis and chromothripsis_clustID collumns to cSVc (whole region clusgers [WRC] from Shatterseek chromothripsis calls)
cSVc$shatterseek_chromothripsis <- NA
cSVc$chromothripsis_clustID <- NA
chromothripsis_calls$CT_ID <- 1:nrow(chromothripsis_calls)

chromothripsis_classifier <- function(chromothripsis_call, cSV_calls, CT_clust_ID, threshold_overlap, threshold_clusterSize_including_TRA){
    
    # for testing/debugging
    if(FALSE){
        CT_clust_ID <- 1
        #CT_clust_ID <- 625
        #CT_clust_ID <- 212
        chromothripsis_call <- chromothripsis_calls[chromothripsis_calls$CT_ID == 7,]
        cSV_calls <- cSVc
        threshold_overlap = 0.90
        threshold_clusterSize_including_TRA = 0
    }
    
    for(j in 1:nrow(chromothripsis_call)){ # classify for each row in the CT_clust_ID
        # get number of cSV labels == complex_unclear in the chromothripsis genomic region
        cSVs_labels <- cSV_calls %>%
            filter(tumour == chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE] &
                       ( (V1 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) |
                             (V4 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) )) %>%
            mutate(complex_unclear = V18 == "complex_unclear") %>% 
            count(complex_unclear)
        
        # print unique cSVc clusters for the chromothripsis call
        cSVc_unique_clusters <- cSV_calls %>%
            filter(tumour == chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE] &
                       ( (V1 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) |
                             (V4 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) )) %>% 
            distinct(V13) %>% 
            pull()
        
        
        # assign chromothripsis & CT cluster ID for Shatterseek chromothripsis whole region regardless of cSV label (clustID: whole region cluster [WRC])
        cSV_calls <- cSV_calls %>%
            mutate(shatterseek_chromothripsis = ifelse(tumour == chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE] &
                                                           ( (V1 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) |
                                                                 (V4 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) ), "chromothripsis",shatterseek_chromothripsis),
                   chromothripsis_clustID = ifelse(tumour == chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE] &
                                                       ( (V1 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) |
                                                             (V4 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) ), paste0(chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE],":","CT_WRC",CT_clust_ID),chromothripsis_clustID))
        
        
        
        nr_of_complex_unclear <- cSVs_labels[cSVs_labels$complex_unclear == TRUE, "n"]
        if(length(nr_of_complex_unclear) == 0){nr_of_complex_unclear <- 0}
        
        if(nrow(cSVs_labels) > 0 & chromothripsis_call[j,"clusterSize_including_TRA",drop=TRUE] > threshold_clusterSize_including_TRA){
            # check complex_unclear proportion threshold (> 90% complex_unclear)
            if(nr_of_complex_unclear / colSums(cSVs_labels[,"n", drop = FALSE]) > threshold_overlap){
                print("positive")
                
                # insert chromothripsis labels to all complex_unclear rows that spans the chromothripsis genomic region
                cSV_calls <- cSV_calls %>%
                    mutate(V18 = ifelse(tumour == chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE] & V18 == "complex_unclear" &
                                            ( (V1 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) |
                                                  (V4 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) ), "chromothripsis",V18),
                           V13 = ifelse(tumour == chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE] & V18 == "chromothripsis" &
                                            ( (V1 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) |
                                                  (V4 == chromothripsis_call[j,"chrom",drop=TRUE] & V11 >= chromothripsis_call[j,"start",drop=TRUE] & V12 <= chromothripsis_call[j,"end",drop=TRUE]) ), paste0(chromothripsis_call[j,"PPCG_Sample_ID",drop=TRUE],":","CT_",CT_clust_ID),V13))
                
                
                
            }else{print("negative")}
            
        }else{
            print("negative")
        }
    }

    return(cSV_calls)
}





if(onlyCanonical){
    # get chromothripsis calls w/ canonical == TRUE in descending order
    chromothripsis_calls <- chromothripsis_calls %>%
        filter(canonical == TRUE) %>%
        arrange(desc(clusterSize_including_TRA))
}


# label complex_unclear that fits criteras as chromothripsis
for(i in unique(chromothripsis_calls$CT_ID)){
    cSVc <- chromothripsis_classifier(chromothripsis_calls %>% filter(CT_ID == i),cSVc,i,threshold_overlap = 0.90, threshold_clusterSize_including_TRA = 0)
}

# label broad cSV categories
cSVc <- label_cSVs(cSVc)
cSVc <- label_big_cSV_categories(cSVc)

(cSVc %>% filter(cSV_labels == "Chromothripsis") %>% distinct(tumour) %>% nrow()) / (cSVc %>% distinct(tumour) %>% nrow())



# save chromothripsis labelled cSVc
if(data_type == "PPCG"){
    write.table(cSVc, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_complex_sv_w_CT.bedpe", quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
}
if(data_type == "combimet"){
    write.table(cSVc, "/Users/gdn417/Documents/combimet/data/cSVc_data/cSV_w_chromothripsis/combimet_complex_sv_w_CT.bedpe", quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
}






#### missing samples in PPCG
chromothripsis_samples <- unique(chromothripsis_calls$PPCG_Sample_ID)
cSVc_samples <- unique(cSVc$tumour)
fwrite(list(chromothripsis_samples[!(chromothripsis_samples %in% cSVc_samples)]), file = "../../data/chromothripsis/samples_in_shatterseek_res_not_in_cSVc_res.txt")
fwrite(list(cSVc_samples[!(cSVc_samples %in% chromothripsis_samples)]), file = "../../data/chromothripsis/samples_in_cSVc_res_not_in_shatterseek_res.txt")






