#' Replication timing bias of mutational process clusters and signatures (Supp Fig 15) 
source('TARBS_RT/000_TARBS_RT_utils.R')
library(dplyr)
library(RM2)

# --- Load mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region.rds'))
# Convert to GRanges
all_muts_gr = mut_df2gr(all_muts_df, add_col = TRUE, use_ref = TRUE)


# --- Load replication timing data ---
rt_df = read.table(paste0(input_dir, '/replication_timing/GSE98730_LNCaP_WA.bed'), sep = '\t')
names(rt_df) = c('chr', 'start', 'end', 'WA_score')
# Group windows
first_quartile = quantile(rt_df$WA_score)[2]
third_quartile = quantile(rt_df$WA_score)[4]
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


# --- Label mutations with replication timing ---
all_muts_df$rt_label = ''
for (rt_label in c('early', 'mid', 'late')) {
    this_rt_gr = rt_gr_list[[rt_label]]
    this_mut_gr = subsetByOverlaps(all_muts_gr, this_rt_gr)
    all_muts_df$rt_label[all_muts_df$mut_index %in% unique(this_mut_gr$mut_index)] = rt_label
}
# Save mutations with RT info
saveRDS(all_muts_df, paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))


# --- RT fold change statistics fo each cluster (Supp Fig 15a) ---
count_df = dplyr::count(all_muts_df, Sample_ID, cluster_id, rt_label)
count_df = count_df[count_df$rt_label != '', ]
count_df = reshape2::dcast(count_df, Sample_ID + cluster_id ~ rt_label, value.var = 'n', fill = 0)
count_df$late_early_ratio = count_df$late / count_df$early
count_df = count_df[count_df$cluster_id != 'No_cluster', ]
cluster_rt_median = tapply(count_df$late_early_ratio, count_df$cluster_id, median)
print(cluster_rt_median)
cat(paste0('All cluster median = ', median(count_df$late_early_ratio), '\n'))


# --- Replication timing of signatures by sample (Supp Fig 15b) ---
sig_count_df = dplyr::count(all_muts_df, Sample_ID, Top_Signature, rt_label)
sig_count_df = sig_count_df[sig_count_df$rt_label != '', ]
sig_count_df = sig_count_df[sig_count_df$n >= 10, ]
sig_count_df = reshape2::dcast(sig_count_df, Sample_ID + Top_Signature ~ rt_label, 
                                value.var = 'n', fill = NA)
sig_count_df = sig_count_df[!is.na(sig_count_df$rt_early) & !is.na(sig_count_df$rt_late), ]
sig_count_df$late_early_ratio = sig_count_df$late / sig_count_df$early

