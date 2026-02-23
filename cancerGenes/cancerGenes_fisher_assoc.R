rm(list = ls())
source("../label_cSVs.R")
library(stringr)
library(tidyverse)
library(qvalue)
library(data.table)
library(cowplot)
library(ggrepel)
library(ggplot2)
library(ggbreak)
library(data.table)
library(googlesheets4)

SV_type <- "complex"
#SV_type <- "all_big_types"


## load data
cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", as.is = TRUE, header = TRUE)
cancerGenes <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/cancerGenes/cancerGenes.txt", as.is = TRUE)
cSV_cancerGene_overlap <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/cancerGenes/cSV_cancerGenes_overlap.txt", as.is = TRUE)
SBS_n_sigs <- read.table("/Users/gdn417/Library/CloudStorage/Dropbox-WeischenfeldtLab/projects/prostate/PPCG/mutational_processes/SNVs_signature_20230710.tsv.gz", sep = "\t", header = TRUE, as.is = TRUE)
PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current_20240410", na = c("NA", "nan"))



## preprocess data

# only use primary samples in mut data
primary_samples <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE) %>% dplyr::select(WGS_AssayID) %>% pull()
SBS_n_sigs <- SBS_n_sigs %>% filter(Sample_ID %in% primary_samples)




# filter: only include cancer genes in the SBS_n_sigs data
SBS_n_sigs_cancerGenes <- setNames(data.frame(matrix(ncol = 12, nrow = 0)), c("chr",
                                                                             "start",
                                                                             "end",
                                                                             "ref",
                                                                             "alt",
                                                                             "callers",
                                                                             "Sample_ID",
                                                                             "Mutation_Type",
                                                                             "Top_Signature",
                                                                             "Top_Signature_Probability",
                                                                             "Second_Signature",
                                                                             "Second_Signature_Probability"
                                                                             ))

for(i in 1:nrow(cancerGenes)){
  SBS_n_sigs_cancerGenes_tmp <- SBS_n_sigs %>% filter(chr == cancerGenes[i,"V1"] &
                          start >= cancerGenes[i,"V2"] &
                          end <= cancerGenes[i,"V3"])
  SBS_n_sigs_cancerGenes_tmp$gene <- cancerGenes[i,"V4"] 
  
  SBS_n_sigs_cancerGenes <- rbind(SBS_n_sigs_cancerGenes,
                                  SBS_n_sigs_cancerGenes_tmp) 
  
}



# get big cat labels to cSVc
cSVc <- label_big_cSV_categories(cSVc)

# get tumour sample ID to overlap data
cSV_cancerGene_overlap$tumour <- str_split(cSV_cancerGene_overlap$V7, pattern = ":", simplify = TRUE)[,1]


# get SV classes to overlap data
cSV_cancerGene_overlap <- cSV_cancerGene_overlap %>% left_join(cSVc %>% dplyr::select(V7,cSV_labels,cSV_labels_big_cat), by = "V7")



if(SV_type == "all_big_types"){ # simple and complex SVs
  sv_classes <- c("Chromoplexy", "Chromothripsis",
                  "Templated insertion",
                  "Local 2-jumps", "Trans plus",
                  "Deletion", "Tandem duplication",
                  "Balanced inversion", "Unbalanced inversion",
                  "Unbalanced translocation", "Balanced translocation","Foldback")
  
  
  
}

if(SV_type == "complex"){ # complex SVs only
    sv_classes <- c("Chromoplexy", "Chromothripsis",
                    "Templated insertion",
                    "Local 2-jumps", "Trans plus", "Foldback")
  
}

cSV_cancerGene_overlap <- cSV_cancerGene_overlap %>% filter(cSV_labels_big_cat %in% sv_classes)





get_prop_test <- function(cSV_cancerGene_overlap, cancerGenes, avg_type = "median"){
  cSV_cancer_gene_enrichment <- setNames(data.frame(matrix(ncol = 8, nrow = 0)), c("gene_name",
                                                                                   "cSV_labels",
                                                                                   "overlap_cSV_cancerGene_sample_count",
                                                                                   "no_overlap_cSV_cancerGene_sample_count",
                                                                                   "overlap_ref_cancerGene_sample_count",
                                                                                   "no_overlap_ref_cancerGene_sample_count",
                                                                                   "fisher_p_val",
                                                                                   "log_odds_ratio"))
  # get observed breakpoint counts for gene
  for(i in 1:length(sv_classes)){
    
    
    for(j in 1:nrow(cancerGenes)){
      
      # get observed breakpoint counts for SV i and gene j
      overlap_cSV_cancerGene_sample_count <- cSV_cancerGene_overlap %>% filter(cSV_labels_big_cat == sv_classes[i] & V18 == cancerGenes[j,"V4"]) %>% distinct(tumour) %>% pull() %>% length()
      no_overlap_cSV_cancerGene_sample_count <- cSVc %>% distinct(tumour) %>% nrow() - overlap_cSV_cancerGene_sample_count
      
      # get background breakpoint model count for SV i and gene j
      overlap_ref_cancerGene_sample_count_mean <- round(cSV_cancerGene_overlap %>% filter(cSV_labels != sv_classes[i] & V18 != cancerGenes[j,"V4"]) %>% distinct(tumour) %>% pull() %>% length() / ((length(sv_classes)-1)*(nrow(cancerGenes)-1)))
      no_overlap_ref_cancerGene_sample_count_mean <- cSVc %>% distinct(tumour) %>% nrow() - overlap_ref_cancerGene_sample_count_mean
      
      fishers_test <- fisher.test(matrix(c(overlap_cSV_cancerGene_sample_count,no_overlap_cSV_cancerGene_sample_count,
                           overlap_ref_cancerGene_sample_count_mean,no_overlap_ref_cancerGene_sample_count_mean), ncol=2))
      
      
      # merge results into data frame
      data.frame(gene_name = cancerGenes[j,"V4"],
        cSV_labels = sv_classes[i],
        overlap_cSV_cancerGene_sample_count = overlap_cSV_cancerGene_sample_count,
        no_overlap_cSV_cancerGene_sample_count = no_overlap_cSV_cancerGene_sample_count,
        overlap_ref_cancerGene_sample_count_mean = overlap_ref_cancerGene_sample_count_mean,
        no_overlap_ref_cancerGene_sample_count_mean = no_overlap_ref_cancerGene_sample_count_mean,
        fisher_p_val = fishers_test$p.value,
        log_odds_ratio = log2(unname(fishers_test$estimate)), stringsAsFactors = FALSE)
      
      cSV_cancer_gene_enrichment <- rbind(cSV_cancer_gene_enrichment,
                                          data.frame(gene_name = cancerGenes[j,"V4"],
                                                     cSV_labels = sv_classes[i],
                                                     overlap_cSV_cancerGene_sample_count = overlap_cSV_cancerGene_sample_count,
                                                     no_overlap_cSV_cancerGene_sample_count = no_overlap_cSV_cancerGene_sample_count,
                                                     overlap_ref_cancerGene_sample_count_mean = overlap_ref_cancerGene_sample_count_mean,
                                                     no_overlap_ref_cancerGene_sample_count_mean = no_overlap_ref_cancerGene_sample_count_mean,
                                                     fisher_p_val = fishers_test$p.value,
                                                     log_odds_ratio = log2(unname(fishers_test$estimate)), stringsAsFactors = FALSE))
    }
  } 
  
  return(cSV_cancer_gene_enrichment)
  
  
   
  
}



cSV_cancer_gene_enrichment <- get_prop_test(cSV_cancerGene_overlap, cancerGenes, avg_type = "median")



# get sv class colors
sv_colors <- get_cSV_colors()

# multiple correction
cSV_cancer_gene_enrichment$fdr <- p.adjust(cSV_cancer_gene_enrichment$fisher_p_val, method = "fdr")



# set gene order for plotting
cSV_cancer_gene_enrichment$gene_name <- factor(cSV_cancer_gene_enrichment$gene_name, levels = c("ELK4","FOXP1","CHD1",
                                                                                                "NKX3-1","MYC","PTEN","CDKN1B",
                                                                                                "FOXA1","TP53","BRCA1","ETV4",
                                                                                                "ERG","TMPRSS2","AR"))




alphaLevel <- 0.05
cSV_cancer_gene_enrichment <- label_big_cSV_categories(cSV_cancer_gene_enrichment)
#cSV_cancer_gene_enrichment$cSV_labels_big_cat <- ifelse(cSV_cancer_gene_enrichment$fdr < alphaLevel, cSV_cancer_gene_enrichment$cSV_labels_big_cat, "Not signicant") # get grey color when not significant
# 1-D plot (stripchart) of breakpoint enrichment at cancer genes
ggplot(cSV_cancer_gene_enrichment, aes(x = gene_name, y = -log10(fdr))) +
  geom_jitter(aes(color = cSV_labels_big_cat),
                position = position_jitter(.2), size = 2) +
  geom_hline(yintercept = -log10(alphaLevel), colour="red", linetype="dashed") +
  theme_classic() +
  theme(legend.position = "none") +
  #scale_color_manual(values = c(sv_colors, "Not significant" = "grey")) +
  scale_color_manual(values = c(sv_colors)) +
  coord_flip() + xlab("Cancer gene disruption by SV")
  #scale_y_break(c(10, 50), scale = 0.5, space = 0.5)
ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/proportion_test_fisher/stripchart_SV_at_cancer_genes_",SV_type,".pdf"),
         height = 5, width = 4.5)

cSV_cancer_gene_enrichment %>% filter(cSV_labels_big_cat == "Chromothripsis") # get q-values for draft 2024
cSV_cancer_gene_enrichment %>% filter(cSV_labels_big_cat == "Chromoplexy") # get q-values for draft 2024
cSV_cancer_gene_enrichment %>% filter(cSV_labels_big_cat == "Templated insertion") # get q-value for draft 2024






###########################################################
# assess co-occurrence of mutations/SV and cSVs
###########################################################
assess_co_occurrence <- function(sv_classes, cancerGenes, cSV_cancerGene_overlap, SBS_n_sigs_cancerGenes, cSVc){
  
  # initialize co-occurrence matrix
  cSV_cancer_gene_co_occurrence <- setNames(data.frame(matrix(ncol = 8, nrow = 0)), c("gene_name",
                                                                                      "cSV_labels",
                                                                                      "samples_with_cSV_and_gene_alt",
                                                                                      "samples_with_no_cSV_and_gene_alt",
                                                                                      "samples_with_cSV_and_no_gene_alt",
                                                                                      "samples_with_no_cSV_and_no_gene_alt",
                                                                                      "fisher_p_val",
                                                                                      "log_odds_ratio"))
  
  for(i in 1:length(sv_classes)){
    for(j in 1:nrow(cancerGenes)){
      
      
      # get samples with cSV of interest (cSV in the sample and no cSV at the gene of interest)
      samples_with_gene_alt <- unique(c(SBS_n_sigs_cancerGenes %>% filter(gene == cancerGenes[j,"V4"]) %>% distinct(Sample_ID) %>% pull(),
                                        cSV_cancerGene_overlap %>% filter(V18 == cancerGenes[j,"V4"]) %>% distinct(tumour) %>% pull()))
      samples_with_cSV <- cSVc %>% filter(cSV_labels_big_cat == sv_classes[i]) %>% distinct(tumour) %>% pull()
      samples_with_cSV_and_no_cSV_at_gene <- samples_with_cSV[!(samples_with_cSV %in% (cSV_cancerGene_overlap %>% filter(V18 == cancerGenes[j,"V4"] & cSV_labels_big_cat == sv_classes[i])))]
      
      
      ## get contingency table input counts of SVs
      samples_with_cSV_and_gene_alt <- unique(c(cSV_cancerGene_overlap %>% filter(tumour %in% samples_with_cSV_and_no_cSV_at_gene & V18 == cancerGenes[j,"V4"]) %>% distinct(tumour) %>% pull(),
                                                SBS_n_sigs_cancerGenes %>% filter(Sample_ID %in% samples_with_cSV_and_no_cSV_at_gene & gene == cancerGenes[j,"V4"]) %>% distinct(Sample_ID) %>% pull())) %>% length()
      
      samples_with_cSV_and_no_gene_alt <- sum(!(unique(c(samples_with_cSV)) %in% samples_with_gene_alt))
      
      samples_with_no_cSV_and_gene_alt <- sum(!(samples_with_gene_alt) %in% samples_with_cSV)
      
      samples_with_no_cSV_and_no_gene_alt <- cSVc %>% filter(!(tumour %in% unique(c(samples_with_cSV,samples_with_gene_alt)))) %>% distinct(tumour) %>% nrow()
      
      cont_table <- matrix(c(samples_with_cSV_and_gene_alt,
                             samples_with_no_cSV_and_gene_alt,
                             samples_with_cSV_and_no_gene_alt,
                             samples_with_no_cSV_and_no_gene_alt),ncol=2)
      
      
      fisher_test <- fisher.test(cont_table)
      
      # merge results into data frame
      cSV_cancer_gene_co_occurrence <- rbind(cSV_cancer_gene_co_occurrence,
                                             data.frame(gene_name = cancerGenes[j,"V4"],
                                                        cSV_labels = sv_classes[i],
                                                        samples_with_cSV_and_gene_alt = samples_with_cSV_and_gene_alt,
                                                        samples_with_no_cSV_and_gene_alt = samples_with_no_cSV_and_gene_alt,
                                                        samples_with_cSV_and_no_gene_alt = samples_with_cSV_and_no_gene_alt,
                                                        samples_with_no_cSV_and_no_gene_alt = samples_with_no_cSV_and_no_gene_alt,
                                                        fisher_p_val = fisher_test$p.value,
                                                        log_odds_ratio = log2(unname(fisher_test$estimate)), stringsAsFactors = FALSE))
    }
  }
  return(cSV_cancer_gene_co_occurrence)
}

# cSV classes
sv_classes <- c("Chromoplexy", "Chromothripsis", "Templated insertion", "Local 2-jumps", "Trans plus", "Foldback")


cSV_cancer_gene_co_occurrence_enrichment <- assess_co_occurrence(sv_classes, cancerGenes, cSV_cancerGene_overlap, SBS_n_sigs_cancerGenes, cSVc)


# multiple correction
cSV_cancer_gene_co_occurrence_enrichment$fdr <- p.adjust(cSV_cancer_gene_co_occurrence_enrichment$fisher_p_val, method = "fdr")



cSV_cancer_gene_co_occurrence_enrichment %>% filter(gene_name == "TP53")

cSV_cancer_gene_co_occurrence_enrichment[cSV_cancer_gene_co_occurrence_enrichment$log_odds_ratio > 0 & cSV_cancer_gene_co_occurrence_enrichment$fisher_p_val < 0.05,] %>% dplyr::select(-log_odds_ratio) %>% arrange(fdr) %>% head(n=15)

