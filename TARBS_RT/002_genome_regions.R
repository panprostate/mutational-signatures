#' Format repli-seq data to GRanges and save to file
source('TARBS_RT/000_TARBS_RT_utils.R')
library(dplyr)


# Load repli-seq data
rt_df = read.table(paste0(input_dir, '/replication_timing/GSE98730_LNCaP_WA.bed'), sep = '\t')
names(rt_df) = c('chr', 'start', 'end', 'WA_score')
# 
first_quartile = quantile(rt_df$WA_score)[2]
third_quartile = quantile(rt_df$WA_score)[4]
#
rt_df$rt_label = 'mid'
rt_df$rt_label[rt_df$WA_score < first_quartile] = 'late'
rt_df$rt_label[rt_df$WA_score > third_quartile] = 'early'
#
rt_gr_list = list()
for (rt_label in c('early', 'mid', 'late')) {
    this_rt_df = rt_df[rt_df$rt_label == rt_label, ]
    this_rt_gr = mut_df2gr(this_rt_df, no_seq = TRUE, add_col = TRUE)
    rt_gr_list[[rt_label]] = this_rt_gr
}
# Save GRanges list
saveRDS(rt_gr_list, paste0(input_dir, '/repli_seq_gr_list.rds'))


# --- ARBS coordinates ---
# Normal tissue AR binding sites
narbs_df = read.table(paste0(input_dir, '/sites/NARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(narbs_df) = c('chr', 'start', 'end')
# Tumor AR binding sites
tarbs_df = read.table(paste0(input_dir, '/sites/TARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(tarbs_df) = c('chr', 'start', 'end')
narbs_gr = rm2_site_flank(narbs_df, window_size = 200)
names(narbs_gr) = paste0('narbs_', names(narbs_gr))
tarbs_gr = rm2_site_flank(tarbs_df, window_size = 200)
names(tarbs_gr) = paste0('tarbs_', names(tarbs_gr))
gr_list = c(narbs_gr, tarbs_gr)
saveRDS(gr_list, paste0(input_dir, '/tarbs_gr_list.rds'))


# --- Length of TARBS/NARBS site/flanks ---
# ARBS site length
site_len_df = data.frame(region = names(gr_list))
site_len_df$site_num = sapply(site_len_df$region, function(x) length(gr_list[[x]]))
site_len_df$total_size = sapply(site_len_df$region, function(x) sum(width(gr_list[[x]])))
site_len_df$total_size_mb = site_len_df$total_size / 10^6
# Save site length for other analysis
saveRDS(site_len_df, paste0(input_dir, '/ARBS_site_length.rds'))
