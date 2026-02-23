# this script finds the most expressed genes in PRAD and saves it as a list for overlap analysis.
rm(list = ls())
library(biomaRt)
library(tidyverse)
library(data.table)
library(stringr)




get_gene_list <- function(genes, metadata, feature){
    
    
    # reformat data to fit with bedtools
    if(feature == "gene_region"){
        genes <- getBM(attributes = c("entrezgene_id","hgnc_symbol", "ensembl_gene_id", "external_gene_name", "chromosome_name", "start_position", "end_position"),
                       filters = "hgnc_symbol", values = genes, mart = metadata)
        
        genes <- genes[,c("chromosome_name", "start_position", "end_position", "hgnc_symbol", "ensembl_gene_id")]
        
        # sort
        genes <- genes[order(genes$chromosome_name,genes$start_position),]
        
        # remove redundant rows
        #genes <- genes %>% distinct(chromosome_name,start_position,end_position,hgnc_symbol,ensembl_gene_id)
        genes <- genes %>% distinct(chromosome_name,start_position,end_position,hgnc_symbol)
    }
    if(feature == "TSS_region"){
        genes <- getBM(attributes = c("entrezgene_id","hgnc_symbol","external_gene_name", "chromosome_name", "transcript_start", "transcript_end"),
                       filters = "hgnc_symbol", values = genes, mart = metadata)
        
        genes <- genes[,c("chromosome_name", "transcript_start", "transcript_end", "hgnc_symbol", "ensembl_gene_id")]
        
        # sort
        genes <- genes[order(genes$chromosome_name,genes$transcript_start),]
        
        # remove redundant rows
        #genes <- genes %>% distinct(chromosome_name,transcript_start,transcript_end,hgnc_symbol,ensembl_gene_id)
        genes <- genes %>% distinct(chromosome_name,transcript_start,transcript_end,hgnc_symbol)
    }
    genes$chromosome_name <- paste0("chr",genes$chromosome_name)
    genes <- genes[genes$chromosome_name %in% c(paste0("chr",1:22),"chrX", "chrY"),] # filter: remove non-essential chr
    

    
                    
    return(genes)
}


data_type <- "PPCG_RNA"
#data_type <- "TCGA"

# load data
grch37 <- useMart(biomart="ENSEMBL_MART_ENSEMBL", host="grch37.ensembl.org", path="/biomart/martservice", dataset="hsapiens_gene_ensembl")
#attributes <- listAttributes(grch37)
#attributes[1:50,]



if(data_type == "PPCG_RNA"){
  PPCG_RNA_seq <- qread("/Users/gdn417/Documents/PhD/PPCG/cSV/data/transcription/PPCG_RNAseqData_Tier2.qs") # taking from CR (/home/projects/cu_10027/data/projects/ppcg/data/data_processed/ftp_files/ftp-private.ebi.ac.uk/data_releases/RNA_Release/Counts_Release_1.2/PPCG_RNAseqData_Tier2.qs.gpg)
  PPCG_RNA_norm <- PPCG_RNA_seq@assays@data$normalized

  # get median value for expression per gene
  gene_exp_sums <- data.frame(id = NA, gene = NA, expr = rowSums(PPCG_RNA_norm))
  
  
  # add gene cols to gene_expr_medians
  gene_exp_sums[c("id","gene")] <- str_split(rownames(PPCG_RNA_norm), pattern = "\\|\\|", simplify = TRUE)
  
}


if(data_type == "TCGA"){
  rna_seq <- fread("../../data/transcription/PRAD.uncv2.mRNAseq_RSEM_normalized_log2_PARADIGM.txt", header = TRUE, stringsAsFactors = FALSE)
  
  ## sum gene expression across samples
  gene_exp_sums <- rowSums(rna_seq[,2:ncol(rna_seq)], na.rm = TRUE)
  gene_exp_sums <- data.frame(gene_n_id = rna_seq$gene, expr = gene_exp_sums, stringsAsFactors = FALSE)
}



#################################################
# upper quartile range of gene transcription
#################################################

## get genes that has expression in the upper quartile range
gene_exp_upper_quartile <- gene_exp_sums[gene_exp_sums$expr >= quantile(gene_exp_sums$expr)[4],]

#### get regions
if(data_type == "TCGA"){
  gene_exp_upper_quartile[,c("gene","id")] <- str_split(gene_exp_upper_quartile$gene_n_id, pattern = "\\|", simplify = TRUE)
}


transcription_up_genes <- get_gene_list(gene_exp_upper_quartile$gene,grch37, "gene_region")
write.table(transcription_up_genes, "../../../genomicFeatures/transcription/transcription_up_genes_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

transcription_up_TSS <- get_gene_list(gene_exp_upper_quartile$gene,grch37, "TSS_region")
write.table(transcription_up_TSS, "../../../genomicFeatures/transcription/transcription_up_tss_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)



#################################################
# lower quartile range of gene transcription
#################################################


## get genes that has expression in the lower quartile range
gene_exp_lower_quartile <- gene_exp_sums[gene_exp_sums$expr <= quantile(gene_exp_sums$expr)[2],]

#### get regions
if(data_type == "TCGA"){
  gene_exp_lower_quartile[,c("gene","id")] <- str_split(gene_exp_lower_quartile$gene_n_id, pattern = "\\|", simplify = TRUE)
}

transcription_low_genes <- get_gene_list(gene_exp_lower_quartile$gene,grch37, "gene_region")
write.table(transcription_low_genes, "../../../genomicFeatures/transcription/transcription_low_genes_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

transcription_low_TSS <- get_gene_list(gene_exp_lower_quartile$gene,grch37, "TSS_region")
write.table(transcription_low_TSS, "../../../genomicFeatures/transcription/transcription_low_tss_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)


#################################################
# normal quartiles range of gene transcription
#################################################

## get genes that has expression in the lower quartile range
gene_exp_normal_quartiles <- gene_exp_sums[gene_exp_sums$expr > quantile(gene_exp_sums$expr)[2] & gene_exp_sums$expr < quantile(gene_exp_sums$expr)[4],]

#### get regions
gene_exp_normal_quartiles[,c("gene","id")] <- str_split(gene_exp_normal_quartiles$gene_n_id, pattern = "\\|", simplify = TRUE)

transcription_normal_genes <- get_gene_list(gene_exp_normal_quartiles$gene,grch37, "gene_region")
write.table(transcription_normal_genes, "../../../genomicFeatures/transcription/transcription_normal_genes_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

transcription_normal_TSS <- get_gene_list(gene_exp_normal_quartiles$gene,grch37, "TSS_region")
write.table(transcription_normal_TSS, "../../../genomicFeatures/transcription/transcription_normal_tss_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)


#################################################
# not upper quartile range of gene transcription
#################################################

## get genes that has expression in the upper quartile range
gene_exp_notUpper_quartile <- gene_exp_sums[gene_exp_sums$expr < quantile(gene_exp_sums$expr)[4],]

#### get regions
gene_exp_notUpper_quartile[,c("gene","id")] <- str_split(gene_exp_notUpper_quartile$gene_n_id, pattern = "\\|", simplify = TRUE)

transcription_notUp_genes <- get_gene_list(gene_exp_notUpper_quartile$gene,grch37, "gene_region")
write.table(transcription_notUp_genes, "../../../genomicFeatures/transcription/transcription_notUp_genes_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

transcription_notUp_TSS <- get_gene_list(gene_exp_notUpper_quartile$gene,grch37, "TSS_region")
write.table(transcription_notUp_TSS, "../../../genomicFeatures/transcription/transcription_notUp_tss_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)


###################################################################
# AR+/- separated upper/lower quartile range of gene transcription
###################################################################

## high trans genes
transcription_up_genes <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/transcription/transcription_up_genes_hg19.bed")

TARBS_highTranscribedGenes_overlap <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/transcription/AR_sep/TARBS_highTSS_overlap.txt", sep = "\t", header = FALSE)
NARBS_highTranscribedGenes_overlap <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/transcription/AR_sep/NARBS_highTSS_overlap.txt", sep = "\t", header = FALSE)

# merge NARBS & TARBS highTrans genes overlap data
ARBS_highTranscribedGenes_overlap <- rbind(TARBS_highTranscribedGenes_overlap, NARBS_highTranscribedGenes_overlap)

# get genes that overlap AR
gene_ARBS_overlap_list <- ARBS_highTranscribedGenes_overlap %>% distinct(V8) %>% pull()

transcription_up_genes_ARBS_pos <- transcription_up_genes[transcription_up_genes$V4 %in% gene_ARBS_overlap_list,]
transcription_up_genes_ARBS_neg <- transcription_up_genes[!(transcription_up_genes$V4 %in% gene_ARBS_overlap_list),]

write.table(transcription_up_genes_ARBS_pos, "../../../genomicFeatures/transcription/transcription_up_genes_ARBS_pos_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
write.table(transcription_up_genes_ARBS_neg, "../../../genomicFeatures/transcription/transcription_up_genes_ARBS_neg_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)


## low trans genes
transcription_low_genes <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/transcription/transcription_low_genes_hg19.bed")

TARBS_lowTranscribedGenes_overlap <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/transcription/AR_sep/TARBS_lowTSS_overlap.txt", sep = "\t", header = FALSE)
NARBS_lowTranscribedGenes_overlap <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/transcription/AR_sep/NARBS_lowTSS_overlap.txt", sep = "\t", header = FALSE)

# merge NARBS & TARBS highTrans genes overlap data
ARBS_lowTranscribedGenes_overlap <- rbind(TARBS_lowTranscribedGenes_overlap, NARBS_lowTranscribedGenes_overlap)

# get genes that overlap AR
gene_ARBS_overlap_list <- ARBS_lowTranscribedGenes_overlap %>% distinct(V8) %>% pull()

transcription_low_genes_ARBS_pos <- transcription_low_genes[transcription_low_genes$V4 %in% gene_ARBS_overlap_list,]
transcription_low_genes_ARBS_neg <- transcription_low_genes[!(transcription_low_genes$V4 %in% gene_ARBS_overlap_list),]

write.table(transcription_low_genes_ARBS_pos, "../../../genomicFeatures/transcription/transcription_low_genes_ARBS_pos_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)
write.table(transcription_low_genes_ARBS_neg, "../../../genomicFeatures/transcription/transcription_low_genes_ARBS_neg_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)

test <- read.table("/Users/gdn417/Downloads/GSM5007962_CPCG0268.TADs.tsv.gz", as.is = TRUE, sep = "\t", header = TRUE)
head(test)
test2 <- read.table("/Users/gdn417/Downloads/GSM5007979_CPCG0268.interactions.bedpe.gz", as.is = TRUE, sep = "\t", header = FALSE)
head(test2)

##############################################################
# Get all gene positions for validation
# 1. used for investigating how many breakpoints that occurs
#    inside & outside of genes
#
# 2. maybe used for other validation
##############################################################
gene_exp_sums[,c("gene","id")] <- str_split(gene_exp_sums$gene_n_id, pattern = "\\|", simplify = TRUE)

all_genes <- get_gene_list(gene_exp_sums$gene,grch37, "gene_region")
write.table(all_genes, "../../../genomicFeatures/transcription/all_gene_pos_hg19.bed", quote = FALSE, sep = "\t", col.names = FALSE, row.names = FALSE)


####################################################
# Validation of gene list with active marks
####################################################
chromHMM <- read.table("../../genomicFeatures/chromHMM/chromHMM_Pomerantz2020/combined_10_states_colour_final_mod.bed", stringsAsFactors = FALSE, header = FALSE)




# filter: only use active marks
chromHMM %>% filter(V4 %in% c("Active_prostate_lineage-specific_promoter", "Active_prostate_lineage-specific_enhancer",
                              "Bivalent_poised_enhancer", "Bivalent_poised_promoter",
                              "Active_non-prostate_lineage_promoter","Active_non-prostate_lineage_enhancer",
                              "Primed_prostate_lineage_enhancer",))

# reformat data for bedtools

