#rm(list=ls())
#set directory to this file location
#
#import the package
#set.seed(5)
library(signature.tools.lib)
library(stringr)

sv_directory <- "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/HRDetect/input_files_HRDetect/sv_reformated/"
cna_directory <- "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/HRDetect/input_files_HRDetect/SCNA/"
snv_directory <- "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/HRDetect/input_files_HRDetect/snv/"
indel_directory <- "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/HRDetect/input_files_HRDetect/indels/"

cna_files <- list.files(path = cna_directory, pattern = "_Subclonal_SCNA.txt$")
sv_files <- list.files(path = sv_directory, pattern = "_consensus.somatic.sv.bedpe$")
snv_files <- list.files(path = snv_directory, pattern = ".filtered.extended.pon.annotated.vcf.bgz$")
indel_files <- list.files(path = indel_directory, pattern = "_indels_Tier_1.vcf.gz$")

#cna_files <- "PPCG0276a_DNA_vs_PPCG0276b_DNA_Subclonal_SCNA.txt"
#sv_files <- "PPCG0276a_DNA.ppcg_consensus.somatic.sv.bedpe"
#snv_files <- "PPCG0276a_DNA_vs_PPCG0276b_DNA.filtered.extended.pon.annotated.vcf.bgz"
#indel_files <- "PPCG0276a_DNA_indels_Tier_1.vcf.gz"


# only use samples that have all four input files
#print(cna_files)
#print(sv_files)
#print(snv_files)
#print(indel_files)
test_cna_sampleNames <- str_split(cna_files, pattern="\\_", simplify=TRUE)[,1]
test_sv_sampleNames <- str_split(sv_files, pattern="\\_", simplify=TRUE)[,1]
test_snv_sampleNames <- str_split(snv_files, pattern="\\_", simplify=TRUE)[,1]
test_indel_sampleNames <- str_split(indel_files, pattern="\\_", simplify=TRUE)[,1]
#test_indel_sampleNames <- sub(".*_", "", test_indel_sampleNames)

samples_to_use <- Reduce(intersect, list(test_cna_sampleNames,test_sv_sampleNames,test_snv_sampleNames,test_indel_sampleNames))
print(length(samples_to_use))
#samples_to_use <- samples_to_use[round(length(samples_to_use)/2):length(samples_to_use)]

cna_files <- cna_files[grep(paste(samples_to_use, collapse = "|"), cna_files)]
test_cna_sampleNames <- test_cna_sampleNames[grep(paste(samples_to_use, collapse = "|"), test_cna_sampleNames)]

sv_files <- sv_files[grep(paste(samples_to_use, collapse = "|"), sv_files)]
test_sv_sampleNames <- test_sv_sampleNames[grep(paste(samples_to_use, collapse = "|"), test_sv_sampleNames)]

snv_files <- snv_files[grep(paste(samples_to_use, collapse = "|"), snv_files)]
test_snv_sampleNames <- test_snv_sampleNames[grep(paste(samples_to_use, collapse = "|"), test_snv_sampleNames)]

indel_files <- indel_files[grep(paste(samples_to_use, collapse = "|"), indel_files)]
test_indel_sampleNames <- test_indel_sampleNames[grep(paste(samples_to_use, collapse = "|"), test_indel_sampleNames)]


#head(samples_to_use)
#head(test_cna_sampleNames)
#head(test_sv_sampleNames)
#head(test_snv_sampleNames)
#head(test_indel_sampleNames)


# test that all input file types has the same sample order to avoid mixed samples in a given HRDetect run 
print("All input types is ordered in regard to sample names:")
print(all((test_cna_sampleNames == test_sv_sampleNames) & (test_cna_sampleNames == test_snv_sampleNames) & (test_cna_sampleNames == test_indel_sampleNames))) 
#print(test_cna_sampleNames)
#print(test_sv_sampleNames)
#print(test_snv_sampleNames)
#print(test_indel_sampleNames)

#set sample names
sample_names <- test_cna_sampleNames

#set the file names. 
SNV_vcf_files <- paste0(snv_directory, snv_files) 

SV_bedpe_files <- paste0(sv_directory, sv_files)

Indels_vcf_files <- paste0(indel_directory, indel_files)

CNV_tab_files <- paste0(cna_directory, cna_files)
#print(SV_bedpe_files)
#print(CNV_tab_files)
#print(SNV_vcf_files)
#print(Indels_vcf_files)
#name the vectors entries with the sample names
names(SNV_vcf_files) <- sample_names
names(SV_bedpe_files) <- sample_names
names(Indels_vcf_files) <- sample_names
names(CNV_tab_files) <- sample_names

#sigsToUse <- c(1,2,3,5,6,8,13,17,18,20,26,30)




#The HRDetect pipeline will compute the HRDetect probability score for
#the samples to be Homologous Recombination Deficient. HRDetect is a
#logistic regression classifier that requires 6 features to compute the
#probability score. These features can be supplied directly in an input
#matrix, or pipeline can compute these features for you if you supply
#the file names. It is possible to supply a mix of features and file
#names.

#Initialise feature matrix
col_hrdetect <- c("del.mh.prop", "SNV3", "SV3", "SV5", "hrd", "SNV8")
input_matrix <- matrix(NA,nrow = length(sample_names),
                       ncol = length(col_hrdetect),
                       dimnames = list(sample_names,col_hrdetect))

#We have already quantified the amount of SNV signatures in the samples,
#so we can supply these via the input matrix
#input_matrix[colnames(snv_exp),"SNV3"] <- snv_exp["Signature.3",]
#input_matrix[colnames(snv_exp),"SNV8"] <- snv_exp["Signature.8",]

#run the HRDetect pipeline, for more information see ?HRDetect_pipeline
res <- HRDetect_pipeline(input_matrix,
			 #organ = "Prostate",
                         genome.v = "hg19",
                         SNV_vcf_files = SNV_vcf_files,
                         SV_bedpe_files = SV_bedpe_files,
                         Indels_vcf_files = Indels_vcf_files,
                         CNV_tab_files = CNV_tab_files,
			 signature_type = "Prostate",
			 #cosmic_siglist=sigsToUse,
                         nparallel = 10)

#save HRDetect scores
writeTable(res$hrdetect_output,file = "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/HRDetect/results/HRDetect_res.tsv")





