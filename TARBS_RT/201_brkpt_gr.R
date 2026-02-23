#' Make SV breakpoint GRanges object
source('TARBS_RT/000_TARBS_RT_utils.R')
library(BSgenome.Hsapiens.UCSC.hg19)


dist_threshold = 200


# --- Generate breakpoints Grange objects ---
# Load complex SVs 
csv_df = read.table(paste0(input_dir, '/SV/PPCG_unique_primaries_complex_sv_w_CT_20231001.TARBS_hg19.txt'), 
                    header = TRUE, sep = '\t', stringsAsFactors = FALSE)
csv_df = csv_df[c('chrom1', 'start1', 'end1', 'chrom2', 
                  'start2', 'end2', 'id', 'pairs', 
                  'strand1', 'strand2', 'svtype', 'svmethod', 
                  'scna', 'samples')]
csv_df = csv_df[!duplicated(csv_df), ]
#  
brkpt1_df = csv_df[c('chrom1', 'start1', 'end1', 'id')]
names(brkpt1_df)[1:3] = c('chr', 'start', 'end')
# 
brkpt1_df$uid = paste0(brkpt1_df$id, '_brkpt1')
brkpt2_df = csv_df[c('chrom2', 'start2', 'end2', 'id')]
names(brkpt2_df)[1:3] = c('chr', 'start', 'end')
# 
brkpt2_df$uid = paste0(brkpt2_df$id, '_brkpt2')
brkpt_df = rbind(brkpt1_df, brkpt2_df)
brkpt_gr = mut_df2gr(brkpt_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
#
saveRDS(brkpt_gr, paste0(input_dir, '/SV/fimo/cSV_brkpt_gr.rds'))


# --- Get breakpoint flanks ---
upstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = TRUE), 1)
downstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = FALSE), -1)
upstream_gr$uid = paste0(upstream_gr$uid, '_upstream')
downstream_gr$uid = paste0(downstream_gr$uid, '_downstream')
brkpt_flank_gr = c(upstream_gr, downstream_gr)
saveRDS(brkpt_flank_gr, paste0(input_dir, '/SV/fimo/brkpt_flank_gr.rds'))


# --- TF GRanges for breakpoint annotation ---
# FOXA1 
foxa1_df = read.table(paste0(input_dir, '/sites/GSM1716762_Tumor_FOXA1_peaks.bed'), 
                        sep = '\t', header = FALSE, stringsAsFactors = FALSE)
names(foxa1_df)[1:3] = c('chr', 'start', 'end')
foxa1_gr = mut_df2gr(foxa1_df, no_seq = TRUE, use_ref = TRUE)
# HOXB13 
hoxb13_df = read.table(paste0(input_dir, '/sites/GSM1716763_Tumor_HOXB13_peaks.bed'), 
                        sep = '\t', header = FALSE, stringsAsFactors = FALSE)
names(hoxb13_df)[1:3] = c('chr', 'start', 'end')
hoxb13_gr = mut_df2gr(hoxb13_df, no_seq = TRUE, use_ref = TRUE)
# Open chromatin (Prostate)
open_chrom_df = read.table(paste0(input_dir, '/sites/TCGA_ATAC_PRAD_full_info.txt'), 
                            sep = '\t', header = FALSE, stringsAsFactors = FALSE)
names(open_chrom_df)[1:3] = c('chr', 'start', 'end')
open_chrom_gr = mut_df2gr(open_chrom_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
# Chipseq data from GSE56288, for all normal/tumor AR binding sites
file_list = list.files(paste0(input_dir, '/GSE56288_chipseq'), pattern = 'DF', 
                        full.names = TRUE)
chip_df = data.frame()
for (file_path in file_list) {
    this_df = read.table(file_path, stringsAsFactors = FALSE)
    names(this_df)[1:5] = c('chr', 'start', 'end', 'site', 'score')
    this_df$sample = basename(file_path)
    chip_df = rbind(chip_df, this_df)
}
chip_df$sample = gsub('_peaks.bed.txt', '', chip_df$sample)
chip_df$sample_type = ifelse(grepl('tumor', chip_df$sample), 'tumor', 'normal')
chip_gr = mut_df2gr(chip_df, no_seq = TRUE, use_ref = TRUE, add_col = TRUE)
normal_arbs_gr = chip_gr[chip_gr$sample_type == 'normal']
normal_arbs_gr = GenomicRanges::reduce(normal_arbs_gr) 
tumor_arbs_gr = chip_gr[chip_gr$sample_type == 'tumor']
tumor_arbs_gr = GenomicRanges::reduce(tumor_arbs_gr) 
# Save annotations
annot_list = list(
    tumor_AR = tumor_arbs_gr, 
    FOXA1 = foxa1_gr,
    HOXB13 = hoxb13_gr, 
    Open_chrom = open_chrom_gr
)
saveRDS(annot_list, paste0(input_dir, '/TF_gr_list.rds'))
