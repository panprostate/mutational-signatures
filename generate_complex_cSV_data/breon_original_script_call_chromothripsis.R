# Script to run ShatterSeek and call chromothripsis on all samples
#
# Usage: Specify an input directory of SV bedpe files, and an input directory of
#        CNV RGS output from the ComplexSV pipeline below.
#
#        Produces a tidy dataframe of raw ShatterSeek results and high confidence calls       
#
# Notes: ShatterSeek doesn't support chromY so it's filtered from the input
#        See ShatterSeek docs for more details
#
# Running Time: 2 minutes for ~1200 samples @ 4 cores
#
# Breon Feran
# Jan 2021
# Adapted by André Olsen
# March 2023

#require(devtools)
#install_github('parklab/ShatterSeek')
rm(list = ls())
library(ShatterSeek)
library(tidyverse)
library(parallel)
library(GenomicRanges)



data_type <- "PPCG_primaries"
#data_type <- "combimet"

# load data
if(data_type == "PPCG_primaries"){
    cn_data <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/battenberg_SCNA_sv_corrected/Subclonal_SCNA/merged_ppcg_samples_CN_calc.bed", as.is = TRUE, header = TRUE)
    sv_data <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/PPCG_annotated/merged_consensus_somatic_sv.bedpe", as.is = TRUE, header = TRUE)
    
    
    OUTPUT_SHATTERSEEK <- "/Users/gdn417/Documents/PhD/PPCG/cSV/results/shatterseek/PPCG_CT_all_calls.tsv"
    OUTPUT_CALLS <- "/Users/gdn417/Documents/PhD/PPCG/cSV/results/shatterseek/PPCG_CT_HIGH_conf_calls.tsv"
    
}
if(data_type == "combimet"){
    cn_data <- read.table("/Users/gdn417/Documents/combimet/data/Subclonal_SCNA/merged_combimet_samples_CN_calc.bed", as.is = TRUE, header = TRUE)
    sv_data <- read.table("/Users/gdn417/Documents/combimet/data/sv_data/merged_combimet_samples_sv.bedpe", as.is = TRUE, header = TRUE)
    
    
    OUTPUT_SHATTERSEEK <- "/Users/gdn417/Documents/combimet/results/shatterseek/combimet_CT_all_calls.tsv"
    OUTPUT_CALLS <- "/Users/gdn417/Documents/combimet/results/shatterseek/combimet_CT_HIGH_conf_calls.tsv"
    
}


Q_VALUE_CUTOFF <- 0.2 # q-value cutoff for all ShatterSeek statistical tests


## Andrés version
# sv filter:
sv_data <- sv_data %>% filter(chrom1 != 'Y', chrom2 != 'Y')


# cna filter:
cn_data <- cn_data %>% filter(is.finite(total_cn), total_cn >= 0, chr != 'Y') %>% dplyr::rename(samples = pid) %>% 
    arrange(chr, startpos)


# reformat sample ID column in cn data to fit sv data sample ID
cn_data$samples <- str_split(cn_data$samples, pattern = "_vs_", simplify = TRUE)[,1]


# filter: remove rows with total_cn == NA
cn_data <- cn_data[!is.na(cn_data$total_cn),]

# only use samples with both sv and cn data
cn_data <- cn_data[cn_data$samples %in% sv_data$samples,]
sv_data <- sv_data[sv_data$samples %in% cn_data$samples,]

all(cn_data$samples %in% sv_data$samples)
all(sv_data$samples %in% cn_data$samples)



samples <-  unique(sv_data$samples)
for(i in 1:length(samples)){
    print(samples[i])
    sv_sample <- sv_data[sv_data$samples == samples[i],]
    cn_sample <- cn_data[cn_data$samples == samples[i],]
    
    # prepare SV data
    SV_data <- SVs(chrom1=as.character(sv_sample$chrom1), 
                   pos1=as.numeric(sv_sample$start1),
                   chrom2=as.character(sv_sample$chrom2), 
                   pos2=as.numeric(sv_sample$end2),
                   SVtype=as.character(sv_sample$svclass), 
                   strand1=as.character(sv_sample$strand1),
                   strand2=as.character(sv_sample$strand2))
    
    
    # prepare CN data
    CN_data <- CNVsegs(chrom=as.character(cn_sample$chr),
                       start=cn_sample$startpos,
                       end=cn_sample$endpos,
                       total_cn=cn_sample$total_cn)
    
    
    chromothripsis <- shatterseek(
        SV.sample=SV_data,
        seg.sample=CN_data)
    
    shatterseek_df_tmp <- chromothripsis@chromSummary %>% mutate(PPCG_Sample_ID = samples[i])
    
    
    if(i == 1){
        shatterseek_df <- setNames(data.frame(matrix(ncol = length(colnames(shatterseek_df_tmp)), nrow = 0)), colnames(shatterseek_df_tmp))
    }
    
    shatterseek_df <- rbind(shatterseek_df, shatterseek_df_tmp)
}


# Adjust p-values and apply cut-offs
shatterseek_df <- shatterseek_df %>%
  
  mutate(
    qval_fragment_joins = p.adjust(pval_fragment_joins,  method = 'fdr'),
    qchr_breakpoint_enrichment = p.adjust(chr_breakpoint_enrichment,  method = 'fdr'),
    qval_exp_cluster = p.adjust(pval_exp_cluster,  method = 'fdr')
  ) %>%
  
  # According to "3. Recommended cut-off values to interpret the output of ShatterSeek"
  # https://github.com/parklab/ShatterSeek/blob/master/tutorial.pdf
  mutate(
    confidence_raw = case_when(
      
      (clusterSize_including_TRA - number_TRA) >= 6 &
        max_number_oscillating_CN_segments_2_states >= 7 &
        qval_fragment_joins >= Q_VALUE_CUTOFF &
        (qchr_breakpoint_enrichment <= Q_VALUE_CUTOFF | qval_exp_cluster <= Q_VALUE_CUTOFF)
      ~ 'HIGH-INTRA',
      
      (clusterSize_including_TRA - number_TRA) >= 3 &
        number_TRA >= 4 &
        max_number_oscillating_CN_segments_2_states >= 7 &
        qval_fragment_joins >= Q_VALUE_CUTOFF
      ~ 'HIGH-INTER',
      
      (clusterSize_including_TRA - number_TRA) >= 6 &
        max_number_oscillating_CN_segments_2_states >= 4 &
        qval_fragment_joins >= Q_VALUE_CUTOFF &
        (qchr_breakpoint_enrichment <= Q_VALUE_CUTOFF | qval_exp_cluster <= Q_VALUE_CUTOFF)
      ~ 'LOW-NA',
      
      T ~ 'NONE-NA'
    ),
    
    confidence        = str_split_fixed(confidence_raw, '-', 2)[,1],
    confidence_reason = str_split_fixed(confidence_raw, '-', 2)[,2]
  ) %>%
  
  dplyr::select(-confidence_raw) %>%
  
  mutate(
    # Canonical chromothripsis if at least 60% of the CN segments in the event are oscillating 
    canonical = (pmax(max_number_oscillating_CN_segments_2_states,
                      max_number_oscillating_CN_segments_3_states)
                 /number_CNV_segments) >= 0.6
  ) %>%
  
  dplyr::select(PPCG_Sample_ID, chrom, start, end, confidence, confidence_reason, canonical, everything()) %>%
  arrange(PPCG_Sample_ID, factor(chrom, levels = c(1:22, 'X')), start)



# remove "\n" at the end of the content for this column 
shatterseek_df$inter_other_chroms_coords_all <- gsub("\n",";",shatterseek_df$inter_other_chroms_coords_all)


# Export calls
write.table(shatterseek_df, OUTPUT_SHATTERSEEK, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
write.table(shatterseek_df %>% filter(confidence == 'HIGH'), OUTPUT_CALLS, quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")




