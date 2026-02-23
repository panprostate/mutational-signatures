#' Comparing the replication timing bias of TARBS/NARBS and genome (Fig 3h, Supp Fig 10a)
setwd('/u/kcheng/scripts/hmf')
source('TARBS_RT/000_TARBS_RT_utils.R')
library(dplyr)


# --- Load data ---
# Observed mutations
obs_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
# Simulated mutations
sim_muts_df = readRDS(paste0(input_dir, '/sigprofiler_simulator/annotated_muts/simulated_mut_df_region_RT.rds'))
# Replication timing regions
rt_gr_list = readRDS(paste0(input_dir, '/repli_seq_gr_list.rds'))


# --- Count ARBS in RT regions (Supp Fig 10a) ---
gr_list = readRDS(paste0(input_dir, '/tarbs_gr_list.rds'))
rt_count_df = data.frame()
for (region_name in names(gr_list)[1:4]) {
    this_gr = gr_list[[region_name]]
    this_gr$id = paste0(region_name, '_', 1:length(this_gr))
    this_gr$rt_label = ''
    #
    for (rt_label in c('early', 'mid', 'late')) {
        this_rt_gr = rt_gr_list[[rt_label]]
        this_overlap_gr = subsetByOverlaps(this_gr, this_rt_gr)
        overlap_index = (this_gr$id %in% unique(this_overlap_gr$id))        
        this_gr$rt_label[overlap_index] = paste(this_gr$rt_label[overlap_index], rt_label, sep = ',')    
    }
    this_gr$rt_label = gsub('^,', '', this_gr$rt_label)
    # Save annotated gr
    gr_list[[region_name]] = this_gr
    # Count RT label
    this_count = data.frame(table(this_gr$rt_label))
    this_count$region = region_name
    rt_count_df = rbind(rt_count_df, this_count)
}
names(rt_count_df)[1:2] = c('rt_label', 'n')
# Multi-label regions not considered, ~0.5% of all sites
rt_count_df$rt_label[grepl(',|^$', rt_count_df$rt_label)] = NA 
rt_count_df = rt_count_df[!is.na(rt_count_df$rt_label), ] 
# Proportion of sites in RT region
rt_count_df$site_total = tapply(rt_count_df$n, rt_count_df$region, sum)[rt_count_df$region]
rt_count_df$proportion = rt_count_df$n / rt_count_df$site_total


# --- Test for enrichment/depletion of ARBS in RT regions (Supp Fig 10a) ---
# Null hypothesis: TARBS and NARBS have the same RT distribution as genome
p_list = c(early = 0.25, mid = 0.5, late = 0.25) # h0 probabilities
rt_count_df$h0_p = sapply(rt_count_df$rt_label, function(x) p_list[x]) 
rt_count_df$binom_p = NA
for (i in 1:nrow(rt_count_df)) {
    this_row = rt_count_df[i, ]
    this_test = binom.test(x = this_row$n, n = this_row$site_total, 
                            p = this_row$h0_p, alternative = 'two.sided')
    rt_count_df$binom_p[i] = this_test$p.value
}
rt_count_df$fdr = p.adjust(rt_count_df$binom_p, method = 'BH')


# --- Sequence length of RT regions ---
rt_df2 = read.table(paste0(input_dir, '/replication_timing/GSE98730_LNCaP_WA_hg19.bed'), sep = '\t', header = TRUE)
names(rt_df2)[4] = 'rt_label'
rt_gr = mut_df2gr(rt_df2, no_seq = TRUE, add_col = TRUE)
len_vec = c()
for (rt_label in c('early', 'mid', 'late')) {
    len_vec[[rt_label]] = sum(width(rt_gr[rt_gr$rt_label == rt_label]))
}
len_df = data.frame(region = 'region_length', rt_label = names(len_vec), 
                    n = len_vec)
len_df$region = 'genome'
#
mut_rate_df = rt_count_df[c('rt_label', 'n', 'region')]
mut_rate_df$n = mut_rate_df$n * 400 # Number of sites to bp
#
mut_rate_df = rbind(mut_rate_df, len_df)
mut_rate_df$len_Mb = mut_rate_df$n / 10^6
names(mut_rate_df)[2] = 'len'


# --- Mutation rate in TARBS RT regions by sample ---
# Observed
obs_samp_rt_counts = dplyr::count(obs_muts_df, Sample_ID, region, rt_label)
obs_samp_rt_counts$region[obs_samp_rt_counts$region == ''] = 'genome'
obs_samp_rt_counts = obs_samp_rt_counts[obs_samp_rt_counts$rt_label != '', ]
obs_samp_rt_counts$joint_label = paste0(obs_samp_rt_counts$region, '.', 
                                        obs_samp_rt_counts$rt_label)
obs_samp_rt_counts = dplyr::left_join(obs_samp_rt_counts, 
                                        mut_rate_df[c('region', 'rt_label', 'len_Mb')], 
                                        by = c('region', 'rt_label'))
obs_samp_rt_counts$mut_per_mb = obs_samp_rt_counts$n / obs_samp_rt_counts$len_Mb
obs_samp_rt_counts = reshape2::dcast(obs_samp_rt_counts, Sample_ID ~ joint_label, 
                                      value.var = 'mut_per_mb', fill = 0)
saveRDS(obs_samp_rt_counts, paste0(input_dir, '/replication_timing/obs_samp_rt_counts.rds'))
# Simulated
sim_samp_rt_counts = dplyr::count(sim_muts_df, Sample_ID, region, rt_label)
sim_samp_rt_counts$region[sim_samp_rt_counts$region == ''] = 'genome'
sim_samp_rt_counts = sim_samp_rt_counts[sim_samp_rt_counts$rt_label != '', ]
sim_samp_rt_counts$joint_label = paste0(sim_samp_rt_counts$region, '.', 
                                    sim_samp_rt_counts$rt_label)
sim_samp_rt_counts = dplyr::left_join(sim_samp_rt_counts, 
                                    mut_rate_df[c('region', 'rt_label', 'len_Mb')], 
                                    by = c('region', 'rt_label'))
sim_samp_rt_counts$mut_per_mb = sim_samp_rt_counts$n / sim_samp_rt_counts$len_Mb
sim_samp_rt_counts = reshape2::dcast(sim_samp_rt_counts, Sample_ID ~ joint_label, 
                                      value.var = 'mut_per_mb', fill = 0)
saveRDS(sim_samp_rt_counts, paste0(input_dir, '/replication_timing/sim_samp_rt_counts.rds'))
# Combined
samp_rt_counts = dplyr::inner_join(obs_samp_rt_counts, sim_samp_rt_counts, 
                                    by = 'Sample_ID', suffix = c('.obs', '.sim'))


# --- Regional RT bias in all samples by bootstrapping (Fig 3h) ---
rt_boot_func <- function(data, indices, col_name) {
    obs_late_sum = sum(data[indices, paste0(col_name, '.late.obs')])
    obs_early_sum = sum(data[indices, paste0(col_name, '.early.obs')])
    sim_late_sum = sum(data[indices, paste0(col_name, '.late.sim')])
    sim_early_sum = sum(data[indices, paste0(col_name, '.early.sim')])
    #
    if (obs_late_sum == 0 || obs_early_sum == 0) {
        return(NA)
    } else {
        obs_ratio = obs_late_sum / obs_early_sum
    }
    #
    if (sim_late_sum == 0 || sim_early_sum == 0) {
        return(NA)
    } else {
        sim_ratio = sim_late_sum / sim_early_sum
    }
    return(obs_ratio / sim_ratio)
}

#
library(boot)
boot_r = 10000
col_list = c('narbs_site', 'tarbs_site', 'genome')
boot_df = data.frame()
obj_list = list()
pb = progress_bar_init(length(col_list), msg = paste0('Bootstraping'))
for (col_name in col_list) {
    boot_obj = boot::boot(
        samp_rt_counts, 
        statistic = rt_boot_func,         
        col_name = col_name,
        R = boot_r
    )
    ci_obj = boot::boot.ci(boot_obj)
    boot_df = rbind(
        boot_df, 
        data.frame(col_name = col_name, mean = boot_obj$t0, 
                    lower = ci_obj$normal[2], upper = ci_obj$normal[3])
    )
    obj_list[[col_name]] = list(boot_obj = boot_obj, ci_obj = ci_obj)
    pb$tick()
}
pb$terminate()

