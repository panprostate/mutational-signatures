Tumor and Normal AR binding sites:
sites/NARBS.bed
sites/TARBS.bed

TARBS downsampled to match NARBS site number and ATAC-seq signal:
sites/TARBS_match_NARBS_ATAC.bed

ATAC-seq peaks
sites/TCGA_ATAC_PRAD_full_info.txt

ATAC-seq peaks with TARBS/NARBS overlap and matched ATAC-seq peaks with no TARBS/NARBS overlap:
sites/ATAC_TARBS.bed
sites/neg_ATAC_TARBS_matched_score.bed
sites/ATAC_NARBS.bed
sites/neg_ATAC_NARBS_matched_score.bed

Enhancer with/without TARBS overlap:
sites/enh_TARBS.bed
sites/neg_enh_TARBS_random.bed

TARBS grouped by tumor AR ChIP-seq signal:
sites/TARBS_mean_tumor_score_4_grps1.bed
sites/TARBS_mean_tumor_score_4_grps2.bed
sites/TARBS_mean_tumor_score_4_grps3.bed
sites/TARBS_mean_tumor_score_4_grps4.bed

FOXA1, HOXB13 ChIP-seq peaks from GSE56288:
sites/GSM1716762_Tumor_FOXA1_peaks.bed
sites/GSM1716763_Tumor_HOXB13_peaks.bed

TARBS with/without FOXA1 cobinding: 
sites/TARBS_FOXA1.bed
sites/neg_TARBS_FOXA1.bed

TARBS with/without HOXB13 cobinding: 
sites/TARBS_HOXB13.bed
sites/neg_TARBS_HOXB13.bed

TARBS with/without FOXA1 and HOXB13 cobinding: 
sites/TARBS_FOXA1_HOXB13.bed
sites/neg_TARBS_FOXA1_HOXB13.bed   

ChromHMM regions: 
ChromHMM.bed

LNCaP Replication timing WA score from GSE98730, lifted to hg19:
replication_timing/GSE98730_LNCaP_WA_hg19.bed