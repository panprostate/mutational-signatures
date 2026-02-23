rm(list = ls())
library(tidyverse)
library(stringr)
library(ggbreak)
library(ggpubr)

tel_dist_threshold <- 0.2

# load data
closest_SV_by_APOBEC_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_APOBEC_by_SV_for_each_sv_class.bed.gz", as.is = TRUE, sep = "\t", header = FALSE)
cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
kataegis_n_CT_SVs <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_CT_SV_by_kataegis.bed", sep = "\t", header = FALSE, as.is = TRUE)
shatterseek <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/shatterseek/PPCG_CT_HIGH_conf_calls.tsv", header = TRUE, sep = "\t", as.is = TRUE)
CIN_exposure <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current_20240410", na = c("NA", "nan")) %>% dplyr::select(WGS_AssayID,CX1_scaled:CX11_scaled)
feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current_20240410", na = c("NA", "nan"))


## preprocess: add shatterseek data to cSVc

# add CT clust ID to shatterseek
shatterseek$CT_ID <- NA
for(i in 1:nrow(shatterseek)){
  shatterseek[i,"CT_ID"] <- paste0(shatterseek[i,"PPCG_Sample_ID"],":CT_",i)
}

# merge shatterseek data to cSVc data
cSVc <- cSVc %>% left_join(shatterseek, by = c("V13" = "CT_ID"))



## preprocess: add chr relative size to cSVc data
# insert chr size (ref: https://github.com/igvteam/igv/blob/master/genomes/sizes/hg19.chrom.sizes)
chr_sizes <- data.frame(chr = c(1,2,3,4,5,6,7,8,
                                9,10,11,12,13,14,15,
                                16,17,18,19,20,21,22
                                ),
                        chr_size = c(249250621,243199373,198022430,191154276,
                                     180915260,171115067,159138663,146364022,
                                     141213431,135534747,135006516,133851895,
                                     115169878,107349540,102531392,90354753,
                                     81195210,78077248,59128983,63025520,
                                     48129895,51304566))

cSVc <- cSVc %>% left_join(chr_sizes, by = c("chrom" = "chr"))

# get relative CT size in bp (compared with chr size)
cSVc <- cSVc %>% mutate(CT_relative_size = (end-start)/chr_size)


# get center-point distance to closest telomere (first or last 10000 bp defined as telomeres)
cSVc <- cSVc %>% mutate(centerpoint_dist_to_tel0 = (end-start)/2 + start - 10000, centerpoint_dist_to_tel1 = chr_size - ((end-start)/2 + start))
cSVc <- transform(cSVc, centerpoint_dist_to_closest_tel = pmin(centerpoint_dist_to_tel0, centerpoint_dist_to_tel1))
cSVc <- cSVc %>% mutate(relative_centerpoint_dist_to_closest_tel = centerpoint_dist_to_closest_tel / chr_size)

## preprocess: add CIN exposure to cSVc
cSVc <- cSVc %>% left_join(CIN_exposure, by = c("tumour" = "WGS_AssayID"))



###################################
# APOBEC
###################################

# relocate columns to fit original format (prob not important after all)
closest_SV_by_APOBEC_SBS <- closest_SV_by_APOBEC_SBS %>% relocate(V1:V5, .after = V17)

# add colnames to data
colnames(closest_SV_by_APOBEC_SBS) <- c("SBS_chrom", "SBS_start", "SBS_end", "SBS_ref", "SBS_alt", "SBS_callers",
                                 "SBS_Sample_ID", "SBS_Mutation_Type", "SBS_Top_Signature",
                                 "SBS_Top_Signature_Probability", "SBS_Second_Signature", "SBS_Second_Signature_Probability",
                                 "SV_chrom", "SV_start", "SV_end", "SV_SVMERGE_ID","cSV_labels_big_cat",
                                "distance")

# filter: only CT
closest_SV_by_APOBEC_SBS <- closest_SV_by_APOBEC_SBS %>% filter(cSV_labels_big_cat == "Chromothripsis")

# add cluster ID and cluster size to closest SV data
closest_SV_by_APOBEC_SBS <- closest_SV_by_APOBEC_SBS %>% left_join(cSVc %>% dplyr::select(V7,V13,cluster_size,CT_relative_size,CX1_scaled:CX11_scaled, tumour), by = c("SV_SVMERGE_ID" = "V7"))
closest_SV_by_APOBEC_SBS <- closest_SV_by_APOBEC_SBS[complete.cases(closest_SV_by_APOBEC_SBS),]





# distance summary
summary(closest_SV_by_APOBEC_SBS$distance)

hist(closest_SV_by_APOBEC_SBS$distance)


closest_SV_by_APOBEC_SBS %>% filter(V13 == "PPCG0021a_DNA:CT_23")

# get APOBEC per CT event summary
APOBEC_CT_per_event_summary <- closest_SV_by_APOBEC_SBS %>% group_by(V13) %>% summarise(SBS_Sample_ID[1],
                               APOBEC_mean_dist = mean(distance), APOBEC_min_dist = min(distance),
                               APOBEC_counts = n(), APOBEC_counts_below_20kb = sum(distance <= 20000),
                               APOBEC_counts_below_10kb = sum(distance <= 10000)) %>% ungroup()

# add CT events to the data that does not have APOBEC distance
all_CTs <- cSVc %>% filter(cSV_labels_big_cat == "Chromothripsis") %>% group_by(V13) %>% summarise(SV_count = n(),
                                  cluster_size = cluster_size[1], CT_relative_size = CT_relative_size[1],
                                  relative_centerpoint_dist_to_closest_tel = relative_centerpoint_dist_to_closest_tel[1],
                                  CX1_scaled = CX1_scaled[1], CX2_scaled = CX2_scaled[1], CX3_scaled = CX3_scaled[1],
                                  CX4_scaled = CX4_scaled[1], CX5_scaled = CX5_scaled[1], CX7_scaled = CX7_scaled[1],
                                  CX8_scaled = CX8_scaled[1], CX11_scaled = CX11_scaled[1]) %>% ungroup()

APOBEC_CT_per_event_summary <- all_CTs %>% left_join(APOBEC_CT_per_event_summary, by = "V13") %>% relocate(CX1_scaled:CX11_scaled, .after = APOBEC_counts_below_20kb)


# count distinct CTs without APOBEC
APOBEC_CT_per_event_summary %>% distinct(V13, .keep_all = TRUE) %>% filter(is.na(APOBEC_counts)) %>% nrow()

# count distinct CTs with APOBEC
APOBEC_CT_per_event_summary %>% distinct(V13, .keep_all = TRUE) %>% filter(!is.na(APOBEC_counts)) %>% nrow()


# how many samples with CT and APOBEC
closest_SV_by_APOBEC_SBS %>% filter(distance < 20000) %>% group_by(SBS_Sample_ID) %>% count() %>% filter(n > 1)
samples_w_CT_n_APOBEC <- closest_SV_by_APOBEC_SBS %>% filter(distance < 20000) %>% group_by(SBS_Sample_ID) %>% count() %>% filter(n > 1) %>% pull(SBS_Sample_ID)
closest_SV_by_APOBEC_SBS %>% group_by(SBS_Sample_ID) %>% count()

# get cluster ID for samples w/ CT and APOBEC
feature_chart %>% filter(WGS_AssayID %in% samples_w_CT_n_APOBEC) %>% dplyr::select(WGS_AssayID,cluster_nr)


tel_dist_threshold <- 0.2

# find CTs near telomeres
APOBEC_CT_per_event_summary %>% filter(relative_centerpoint_dist_to_closest_tel < tel_dist_threshold & is.na(APOBEC_mean_dist))
APOBEC_CT_per_event_summary %>% filter(relative_centerpoint_dist_to_closest_tel < tel_dist_threshold & !is.na(APOBEC_mean_dist))


# proportion test
fisher.test(matrix(c(95,645,2,11), ncol = 2)) # tel_dist_threshold: 0.2
fisher.test(matrix(c(200,645,6,11), ncol = 2)) # tel_dist_threshold: 0.3


# by CT mechanism

# plot min dist, mean dist and total CT range size
ggplot(APOBEC_CT_per_event_summary %>% filter(!is.na(APOBEC_mean_dist)), aes(x=APOBEC_min_dist, y=APOBEC_mean_dist, size = SV_count)) +
  geom_point(shape=1) + xlab("APOBEC minimum distance to SV") + ylab("APOBEC mean distance to SV") +
  scale_x_break(c(200000, 1.81e6), scale = 0.9, space = 0.2) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/APOBEC_min_mean_dist_n_CT_SV_size.pdf", width = 5, height = 5)

# plot min dist, mean dist and CT relative range size
ggplot(APOBEC_CT_per_event_summary %>% filter(!is.na(APOBEC_mean_dist)), aes(x=APOBEC_min_dist, y=APOBEC_mean_dist, size = CT_relative_size)) +
  geom_point(shape=1) + xlab("APOBEC minimum distance to SV") + ylab("APOBEC mean distance to SV") +
  #scale_x_break(c(200000, 1.81e6), scale = 0.9, space = 0.2) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/APOBEC_min_mean_dist_n_CT_relative_size.pdf", width = 5, height = 5)

# plot min dist, mean dist and CT relative range size
ggplot(APOBEC_CT_per_event_summary %>% filter(!is.na(APOBEC_mean_dist)), aes(x=CT_relative_size, y=relative_centerpoint_dist_to_closest_tel, size = SV_count)) +
  geom_point(shape=1) + xlab("CT relative size to chromosome") + ylab("Relative centerpoint distance to closest telomere") +
  theme_classic()
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/CT_relative_size_relative_centerpoint_dist_to_telo.pdf", width = 5, height = 5)



# plot boxplot
APOBEC_CT_per_event_summary$APOBEC_found <- FALSE
APOBEC_CT_per_event_summary[!is.na(APOBEC_CT_per_event_summary$APOBEC_counts_below_20kb) & APOBEC_CT_per_event_summary$APOBEC_counts_below_20kb > 0,"APOBEC_found"] <- TRUE




# SV counts and APOBEC pos vs APOBEC neg
ggplot(APOBEC_CT_per_event_summary, aes(x=APOBEC_found, y=SV_count)) +
  geom_boxplot(outlier.shape = NA) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2)) + xlab("APOBEC presence") + ylab("SV count") +
  stat_compare_means(method = "wilcox.test", label.x = 1.2, label.y = 500)
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/boxplot_SV_counts_at_CT_w_wo_APOBEC.pdf", height = 5, width = 5)

# SV counts and APOBEC pos vs APOBEC neg, zoomed in
ggplot(APOBEC_CT_per_event_summary, aes(x=APOBEC_found, y=SV_count)) +
  geom_boxplot(outlier.shape = NA) + theme_classic() + ylim(c(0,50)) +
  geom_jitter(shape=16, position=position_jitter(0.2)) + xlab("APOBEC presence") + ylab("SV count")
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/boxplot_SV_counts_at_CT_w_wo_APOBEC_zoomed_in.pdf", height = 5, width = 5)

wilcox.test(APOBEC_CT_per_event_summary[APOBEC_CT_per_event_summary$APOBEC_found == TRUE,"SV_count"] %>% pull(),
            APOBEC_CT_per_event_summary[APOBEC_CT_per_event_summary$APOBEC_found == FALSE,"SV_count"] %>% pull())


# CT relative size to chromosome and APOBEC pos vs APOBEC neg
ggplot(APOBEC_CT_per_event_summary, aes(x=APOBEC_found, y=CT_relative_size)) +
  geom_boxplot(outlier.shape = NA) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2)) + xlab("APOBEC presence") + ylab("CT relative size to chromosome") +
  stat_compare_means(method = "wilcox.test", label.x = 1.2, label.y = 1.1)
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/boxplot_CT_relative_size_to_chromosome_at_CT_w_wo_APOBEC.pdf", height = 5, width = 5)

# relative center point distance to telomeres and APOBEC pos vs APOBEC negative
ggplot(APOBEC_CT_per_event_summary, aes(x=APOBEC_found, y=relative_centerpoint_dist_to_closest_tel)) +
  geom_boxplot(outlier.shape = NA) + theme_classic() +
  geom_jitter(shape=16, position=position_jitter(0.2)) + xlab("APOBEC presence") + ylab("Relative CT centerpoint distance to telomeres") +
  stat_compare_means(method = "wilcox.test", label.x = 1.2, label.y = .6)
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/CT_APOBEC_kataegis/boxplot_CT_relative_CT_centerpoint_dist_to_tel_at_CT_w_wo_APOBEC.pdf", height = 5, width = 5)



