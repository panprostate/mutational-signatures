# this script finds TDP samples
rm(list = ls())
library(tidyverse)
library(stringr)

#project <- "PPCG"
project <- "TCGA"
#project <- "hmf"
## load data
if(project == "PPCG"){
  cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", header = TRUE, as.is = TRUE, sep = "\t") # update to new PPCG
}
if(project == "combimet"){
  cSVc <- read.table("/Users/gdn417/Documents/combimet/data/cSVc_data/cSV_w_chromothripsis/combimet_complex_sv_w_CT.bedpe", header = TRUE, as.is = TRUE, sep = "\t") # update to new PPCG
}
if(project == "TCGA"){
  cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/tcga_files/shatterseek_output_4/TCGA_PRAD_complex_sv_w_CT_n_clust_size_SOMATICOSCORE_GE_50_on_single_SVs.bedpe", header = TRUE, as.is = TRUE, sep = "\t") # update to new PPCG
}
if(project == "hmf"){
  cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/hmf_files/shatterseek_output/hmf_complex_sv_w_CT_n_clust_size.bedpe", header = TRUE, as.is = TRUE, sep = "\t") # update to new PPCG
  
}



## incorporate CN information (probably not)

## get expected number of TD for each chromosome (for TD V1 & V4 is interchangeable; we use V1 in this case)
sample_count_total <- length(unique(cSVc$tumour))
td_counts_per_chr <- cSVc %>% group_by(V1) %>% filter(cSV_labels == "Tandem duplication") %>% count() %>% mutate(avg_count = n/sample_count_total) %>% ungroup()


## get samples with TDP
samples <- unique(cSVc$tumour)
chr <- unique(cSVc$V1)
TDPscore_per_sample <- setNames(data.frame(matrix(ncol = 4, nrow = length(samples))), c("sample", "TD_total", "TD_prop", "TDPscore"))
for(i in 1:length(samples)){
    print(i)
    TDPscore <- 0
    
    TD <- cSVc %>% filter(tumour == samples[i] & cSV_labels == "Tandem duplication") %>% nrow()
    TD_prop <- TD/(cSVc %>% filter(tumour == samples[i]) %>% nrow())*100
    for(j in 1:length(chr)){

        obs_j <- cSVc %>% filter(tumour == samples[i] & V1 == chr[j] & cSV_labels == "Tandem duplication") %>% nrow()
        exp_j <- td_counts_per_chr %>% filter(V1 == chr[j]) %>% dplyr::select(avg_count) %>% pull()
        
        TDPscore <- TDPscore - (abs(obs_j-exp_j)/TD)
    }
    TDPscore_per_sample[i,] <- data.frame(sample = samples[i], TD_total = TD, TD_prop = TD_prop, TDPscore = TDPscore, stringsAsFactors = FALSE)
}


if(project == "PPCG"){
  #write.table(TDPscore_per_sample, "/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPscores.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
  TDPscore_per_sample <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPscores.txt", as.is = TRUE, header = TRUE)
}
if(project == "combimet"){
  #write.table(TDPscore_per_sample, "/Users/gdn417/Documents/combimet/results/TDP/TDPscores.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
  TDPscore_per_sample <- read.table("/Users/gdn417/Documents/combimet/results/TDP/TDPscores.txt", as.is = TRUE, header = TRUE)
}

# filter: use total TD, TD_prop and TDPscore to get final TDP samples
TDP_samples <- TDPscore_per_sample %>% filter(TDPscore > -1 & TD_prop > 20 & TD_total > 50)

if(project == "PPCG"){
  #write.table(TDP_samples, "/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPsamples.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}
if(project == "combimet"){
  #write.table(TDP_samples, "/Users/gdn417/Documents/combimet/results/TDP/TDPsamples.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}
if(project == "TCGA"){
  write.table(TDP_samples, "/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPsamples_tcga.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}
if(project == "hmf"){
  write.table(TDP_samples, "/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPsamples_hmf.txt", row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)
}

if(project == "PPCG"){ # TDP proportion in cohort in PPCG
  nrow(TDP_samples)/sample_count_total*100
}
if(project == "combimet"){ # TDP proportion in combimet (unique donors)
  unique_donors <- unique(str_split(cSVc$tumour, pattern = "[[:LETTER:]]_", simplify = TRUE)[,1])
  length(unique(str_split(TDP_samples$sample, pattern = "[[:LETTER:]]_", simplify = TRUE)[,1]))/length(unique_donors)*100
  
}







#### Probably deprecated
# visualize TDPscore distribution for finding correct threshold
p <- ggplot(TDPscore_per_sample, aes(x=as.numeric(TDPscore))) + 
    geom_density()


