rm(list = ls())
library("tidyverse")
library(stringr)
library(ggplot2)
library(googlesheets4)

cSVc_data <- "EOPC"
#cSVc_data <- "LOPC"
#cSVc_data <- "all"

# load data
overlap_data <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/PMD/original/cSV_PMD_overlap.txt", sep = "\t", as.is = TRUE, header = FALSE)
cSVc <- read.table("../../data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
signature_exposure <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current_20240410", na = c("NA", "nan")) %>% dplyr::select(WGS_AssayID,cSV_sig_1_scaled:cSV_sig_6_scaled)
PMD_regions <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/PMD/PMD_wgbs_based_on_3_french_samples.sorted.bed", as.is = TRUE, header = FALSE)
hg_19_size <- read.table("/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/human.hg19.excl_single_rows_rm.txt", as.is = TRUE, header = FALSE)


cSVc_EOPC <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_EOPC_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
cSVc_LOPC <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_LOPC_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)


if(cSVc_data == "EOPC"){
  cSVc <- cSVc_EOPC
}
if(cSVc_data == "LOPC"){
  cSVc <- cSVc_LOPC
}

# get sample_ID
overlap_data$sample_ID <- str_split(overlap_data$V7, pattern = "\\:", simplify = TRUE)[,1]

# re-format exposure data
signature_exposure <- signature_exposure[complete.cases(signature_exposure),]
signature_exposure_sample_ID <- signature_exposure$WGS_AssayID
signature_exposure <- as.data.frame(t(as.matrix(signature_exposure %>% dplyr::select(-WGS_AssayID))))
colnames(signature_exposure) <- signature_exposure_sample_ID

## signature stats

# sum exposure
rowSums(signature_exposure)/sum(signature_exposure)

# get highest sig per sample
highest_signature_exposure <- apply(signature_exposure,2,which.max)

# count highest sigs in EOPC/LOPC
table(highest_signature_exposure)


# set up signature exposure data for analysis
highest_signature_exposure <- data.frame(sample_ID = names(highest_signature_exposure), highest_exposure = unname(highest_signature_exposure))


overlap_data <- overlap_data %>% left_join(highest_signature_exposure, by = "sample_ID")

# add highest signature exposure to cSVc data
cSVc <- cSVc %>% left_join(highest_signature_exposure, by = c("tumour" = "sample_ID"))


# add info about PMD overlap to cSVc data
cSVc <- cSVc %>% left_join(overlap_data %>% distinct(V7, .keep_all=TRUE) %>% dplyr::select(V7,PMD = V18), by = "V7")
cSVc[is.na(cSVc$PMD),"PMD"] <- "no_PMD"


# count number of overlap for each signature (highest exposure)
sigs_w_PMD_at_SV <- cSVc %>% group_by(highest_exposure) %>% filter(PMD == "PMD") %>% count()
sigs_wo_PMD_at_SV <- cSVc %>% group_by(highest_exposure) %>% filter(PMD == "no_PMD") %>% count()


## plot
# remove NA rows (until I find out why two samples are not present in the exposure data, not the newest?)
sigs_w_PMD_at_SV <- sigs_w_PMD_at_SV[1:6,]
sigs_w_PMD_at_SV$PMD_status <- "yes"
sigs_wo_PMD_at_SV <- sigs_wo_PMD_at_SV[1:6,]
sigs_wo_PMD_at_SV$PMD_status <- "no"

sigs_PMD_at_SV <- rbind(sigs_w_PMD_at_SV, sigs_wo_PMD_at_SV)
sigs_PMD_at_SV$highest_exposure <- factor(sigs_PMD_at_SV$highest_exposure)

ggplot(sigs_PMD_at_SV, aes(fill=PMD_status, y=n, x=highest_exposure)) + 
  geom_bar(position="dodge", stat="identity") + 
  xlab("Highest signature exposure in samples") + ylab("SV count") +
  scale_fill_manual(values=c("black", "#56B4E9")) +
  theme_classic() 
ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/PMD/cSVc_",cSVc_data,"_signature_SV_PMD_status.pdf"), height = 5, width = 5)




## fisher's exact test

# sig1 against all other
cont_table <- matrix(c(sigs_w_PMD_at_SV[1,"n", drop=TRUE],sigs_wo_PMD_at_SV[1,"n", drop=TRUE],
                              sum(sigs_w_PMD_at_SV[2:6,"n"]),sum(sigs_wo_PMD_at_SV[2:6,"n"])), ncol=2)

fisher.test(cont_table)

# sig 1 against signature 3
cont_table <- matrix(c(sigs_w_PMD_at_SV[1,"n", drop=TRUE],sigs_wo_PMD_at_SV[1,"n", drop=TRUE],
                       sigs_w_PMD_at_SV[3,"n", drop=TRUE],sigs_wo_PMD_at_SV[3,"n", drop=TRUE]), ncol=2)

fisher.test(cont_table)




## sig 1 against PMD proportion of the genome
# get size of genome excl. telomeres and centromeres
genome_size <- hg_19_size %>% group_by(V1) %>% summarise(chr_sum = (V2[3] - (V3[2] - V2[2]) - (V3[1] - V2[1]))) %>% summarise(sum(chr_sum, na.rm = TRUE)) %>% pull()
PMD_region_size <- sum(PMD_regions$V3-PMD_regions$V2)

cont_table <- matrix(c(sigs_w_PMD_at_SV[1,"n", drop=TRUE],sigs_wo_PMD_at_SV[1,"n", drop=TRUE],
                       PMD_region_size,genome_size-PMD_region_size), ncol=2)

fisher.test(cont_table)



