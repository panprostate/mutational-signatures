#' Replication timing bias of mutational process clusters (Ext Data Fig 5b) 
setwd('/u/kcheng/scripts/hmf')
source('TARBS_RT/000_TARBS_RT_utils.R')
library(dplyr)


# --- Load mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region.rds'))
# Convert to GRanges
all_muts_gr = mut_df2gr(all_muts_df, add_col = TRUE, use_ref = TRUE)


# --- Label mutations with replication timing ---
rt_gr_list = readRDS(paste0(input_dir, '/repli_seq_gr_list.rds'))
all_muts_df$rt_label = ''
for (rt_label in c('early', 'mid', 'late')) {
    this_rt_gr = rt_gr_list[[rt_label]]
    this_mut_gr = subsetByOverlaps(all_muts_gr, this_rt_gr)
    all_muts_df$rt_label[all_muts_df$mut_index %in% unique(this_mut_gr$mut_index)] = rt_label
}
# Save mutations with RT info
saveRDS(all_muts_df, paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))


# --- Load simulated mutations ---
sim_muts_df = readRDS(paste0(input_dir, '/sigprofiler_simulator/annotated_muts/simulated_mut_df_region_RT.rds'))


# --- Compute late/early RT ratio of each cluster ---
count_df = dplyr::count(all_muts_df, Sample_ID, cluster_id, rt_label)
count_df = count_df[count_df$rt_label != '', ]
# Filter out regions with n < 10, whole sample will be excluded in these cases
count_df = count_df[count_df$n >= 10, ]
count_df = reshape2::dcast(count_df, Sample_ID + cluster_id ~ rt_label, 
                            value.var = 'n', fill = 0)
count_df = count_df[!is.na(count_df$early) & !is.na(count_df$late), ]
count_df$late_early_ratio = count_df$late / count_df$early
count_df = count_df[count_df$cluster_id != 'No_cluster', ]


# --- Compute simulated late/early RT ratio ---
sim_count_df = dplyr::count(sim_muts_df, Sample_ID, cluster_id, rt_label)
sim_count_df = sim_count_df[sim_count_df$rt_label != '', ]
# Filter out regions with n < 10, whole sample will be excluded in these cases
sim_count_df = sim_count_df[sim_count_df$n >= 10, ]
sim_count_df = reshape2::dcast(sim_count_df, Sample_ID + cluster_id ~ rt_label, 
                                value.var = 'n', fill = NA)
sim_count_df = sim_count_df[!is.na(sim_count_df$early) & !is.na(sim_count_df$late), ]
sim_count_df$late_early_ratio = sim_count_df$late / sim_count_df$early
sim_count_df = sim_count_df[sim_count_df$cluster_id != 'No_cluster', ]


# --- Late/Early RT ratio correction (Ext Data Fig 5b) ---
all_count_df = dplyr::inner_join(count_df, sim_count_df, 
                                    by = 'Sample_ID', suffix = c('.obs', '.sim'))
all_count_df$corrected_RT_ratio = all_count_df$late_early_ratio.obs / all_count_df$late_early_ratio.sim
#
cluster_rt_median = tapply(all_count_df$corrected_RT_ratio, 
                            all_count_df$cluster_id.obs, median)
print(cluster_rt_median)
cat(paste0('All cluster median = ', median(all_count_df$corrected_RT_ratio), '\n'))

