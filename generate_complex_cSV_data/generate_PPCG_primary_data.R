# This script generates PPCG unique primary data from the CT integrated PPCG data
rm(list = ls())
library(tidyverse)
library(googlesheets4)
library(readxl)

data_type <- "all"

## load data
cSVc_w_CT <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_complex_sv_w_CT_n_clust_size.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
primary_sample_list <- read_sheet("https://docs.google.com/spreadsheets/d/1yXaydFIzDlXDQmZbRRaUAAlSyf3doY29ocEi0QRslMA/edit#gid=0", sheet = "WGS v2.2")
black_grey_list <- read_sheet("https://docs.google.com/spreadsheets/d/1yXaydFIzDlXDQmZbRRaUAAlSyf3doY29ocEi0QRslMA/edit#gid=0", sheet = "blacklist v1.0")

black_grey_list %>% filter(Listed_category == "black") %>% dplyr::select(WGS_AssayID) %>% arrange(WGS_AssayID) %>%  print(n = 30)


## preprocess data
primary_sample_list <- primary_sample_list %>% filter(selected_one_sample_per_donor == TRUE & SampleType == "TUM" & SV == TRUE) %>% dplyr::select(WGS_AssayID) %>% pull()
black_grey_list <- black_grey_list %>% filter(Listed_category == "black") %>% dplyr::select(WGS_AssayID) %>% pull()


if(data_type == "unique"){ # for unique sample data set
  ## generate PPCG primary data
  cSVc_w_CT <- cSVc_w_CT %>% filter(tumour %in% primary_sample_list)
}



# remove black listed samples
any(primary_sample_list %in% black_grey_list) # are there any black list within the selected primaries?
cSVc_w_CT <- cSVc_w_CT[!(cSVc_w_CT$tumour %in% black_grey_list),]
cSVc_w_CT %>% distinct(tumour) %>% nrow() # number of primary tumors after black list removal

# save data
if(data_type == "unique"){
  write.table(cSVc_w_CT, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size.bedpe", row.names = FALSE, quote = FALSE, sep = "\t")
}
if(data_type == "all"){
  write.table(cSVc_w_CT, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_all_primaries_complex_sv_w_CT_n_clust_size.bedpe", row.names = FALSE, quote = FALSE, sep = "\t")
}





## save data for sharing on FTP-box
# remove irrelevant cols
cSVc_w_CT <- cSVc_w_CT %>% dplyr::select(chrom1 = V1,start1 = V2,end1 = V3,
                            chrom2 = V4,start2 = V5,end2 = V6,
                            id = V7,pairs = V8,strand1 = V9,strand2 = V10,
                            abs_brkpnt_start = V11,abs_brkpnt_end = V12,cluster_id = V13,
                            cSV_labels,cSV_labels_big_cat,cluster_size,PPCG_Sample_ID = tumour)

# save data
if(data_type == "unique"){
  write.table(cSVc_w_CT, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/for_FTP_sharing/PPCG_unique_primaries_complex_sv_w_CT.bedpe", row.names = FALSE, sep = "\t", quote = FALSE)
}
if(data_type == "all"){
  write.table(cSVc_w_CT, "/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/for_FTP_sharing/PPCG_all_primaries_complex_sv_w_CT.bedpe", row.names = FALSE, sep = "\t", quote = FALSE)
}


