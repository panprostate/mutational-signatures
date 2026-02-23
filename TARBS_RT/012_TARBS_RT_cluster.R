#' Replication timing bias of TARBS by mutational process groups and AR binding signal (Supp Fig 10c,d)
setwd('/u/kcheng/scripts/hmf')
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)
library(dplyr)


# --- Load data ---
# Observed mutations
obs_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
obs_muts_gr = mut_df2gr(obs_muts_df, add_col = TRUE, use_ref = TRUE)
# Simulated mutations
sim_muts_df = readRDS(paste0(input_dir, '/sigprofiler_simulator/annotated_muts/simulated_mut_df_region_RT.rds'))
sim_muts_df$mut_index = sim_muts_df$mut_id
sim_muts_gr = mut_df2gr(sim_muts_df, add_col = TRUE, use_ref = TRUE)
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


# --- ARBS replication timing bias compared to genome RT bias by cluster (Supp Fig 10d) ---
# RT mutation rate by cluster
cluster_rt_counts = dplyr::count(obs_muts_df, region, cluster_id, rt_label)
cluster_rt_counts = within(cluster_rt_counts, cluster_id[cluster_id == ''] <- 'No_cluster')
cluster_rt_counts = cluster_rt_counts[cluster_rt_counts$rt_label != '', ]
cluster_rt_counts$region[cluster_rt_counts$region == ''] = 'genome'
cluster_rt_counts = dplyr::left_join(cluster_rt_counts, mut_rate_df[c('region', 'rt_label', 'len', 'len_Mb')], 
                                by = c('region', 'rt_label'))
cluster_rt_counts$mut_per_mb = cluster_rt_counts$n / cluster_rt_counts$len_Mb
cluster_rt_counts = cluster_rt_counts[cluster_rt_counts$cluster_id != 'No_cluster', ] 


# --- Calculate 95% CI of RT bias from Poisson distribution (Supp Fig 10d) ---
test_df1 = data.frame()
for (region_name in unique(cluster_rt_counts$region)) {
    for (cluster_id in unique(cluster_rt_counts$cluster)) {
        this_count = cluster_rt_counts[cluster_rt_counts$region == region_name, ]
        this_count = this_count[this_count$cluster_id == cluster_id, ]
        #
        early_muts = this_count[this_count$rt_label == 'early', 'n']
        late_muts = this_count[this_count$rt_label == 'late', 'n']
        early_seq = this_count[this_count$rt_label == 'early', 'len']
        late_seq = this_count[this_count$rt_label == 'late', 'len']
        # Poisson test
        this_test = poisson.test(x = c(late_muts, early_muts), 
                                    T = c(late_seq, early_seq), alternative = 'two.sided')
        this_test_df = data.frame(
            region = region_name,
            cluster_id = cluster_id,
            p_val = this_test$p.value,
            rate_ratio = this_test$estimate, 
            ci_low = this_test$conf.int[1], 
            ci_high = this_test$conf.int[2]
        )
        test_df1 = rbind(test_df1, this_test_df)
    }
}


# --- Poisson test: TARBS RT bias different from genome RT bias (Supp Fig 10d) ---
test_df2 = data.frame()
for (cluster_id in unique(cluster_rt_counts$cluster_id)) {
    this_count = cluster_rt_counts[cluster_rt_counts$region == 'tarbs_site', ]
    this_count = this_count[this_count$cluster_id == cluster_id, ]
    #
    early_muts = this_count[this_count$rt_label == 'early', 'n']
    late_muts = this_count[this_count$rt_label == 'late', 'n']
    early_seq = this_count[this_count$rt_label == 'early', 'len']
    late_seq = this_count[this_count$rt_label == 'late', 'len']
    # Poisson test
    ref_rate_ratio = test_df1$rate_ratio[test_df1$cluster_id == cluster_id & test_df1$region == 'genome']
    this_test = poisson.test(x = c(late_muts, early_muts), T = c(late_seq, early_seq), 
                                r = ref_rate_ratio, alternative = 'two.sided')
    this_test_df = data.frame(
        region = 'TARBS',
        cluster_id = cluster_id,
        p_val = this_test$p.value,
        rate_ratio = this_test$estimate, 
        ci_low = this_test$conf.int[1], 
        ci_high = this_test$conf.int[2], 
        ref_rate_ratio = ref_rate_ratio
    )
    test_df2 = rbind(test_df2, this_test_df)
}
test_df2$fdr = p.adjust(test_df2$p_val, method = 'BH')


# --- Simulated rate ratios ---
sim_cluster_rt_counts = dplyr::count(sim_muts_df, region, cluster_id, rt_label)
sim_cluster_rt_counts = within(sim_cluster_rt_counts, cluster_id[cluster_id == ''] <- 'No_cluster')
sim_cluster_rt_counts = sim_cluster_rt_counts[sim_cluster_rt_counts$rt_label != '', ]
sim_cluster_rt_counts$region[sim_cluster_rt_counts$region == ''] = 'genome'
sim_cluster_rt_counts = dplyr::left_join(sim_cluster_rt_counts, mut_rate_df[c('region', 'rt_label', 'len', 'len_Mb')], 
                                by = c('region', 'rt_label'))
sim_cluster_rt_counts$mut_per_mb = sim_cluster_rt_counts$n / sim_cluster_rt_counts$len_Mb
sim_cluster_rt_counts = sim_cluster_rt_counts[sim_cluster_rt_counts$cluster_id != 'No_cluster', ]
#
sim_rate_ratio = data.frame()
for (region_name in unique(sim_cluster_rt_counts$region)) {
    for (cluster_id in unique(sim_cluster_rt_counts$cluster_id)) {
        this_count = sim_cluster_rt_counts[sim_cluster_rt_counts$region == region_name, ]
        this_count = this_count[this_count$cluster_id == cluster_id, ]
        #
        early_muts = this_count[this_count$rt_label == 'early', 'n']
        late_muts = this_count[this_count$rt_label == 'late', 'n']
        early_seq = this_count[this_count$rt_label == 'early', 'len']
        late_seq = this_count[this_count$rt_label == 'late', 'len']
        # Estimate rate ratio
        this_test = poisson.test(x = c(late_muts, early_muts), 
                                    T = c(late_seq, early_seq), alternative = 'two.sided')
        this_test_df = data.frame(
            region = region_name,
            cluster_id = cluster_id,
            rate_ratio = this_test$estimate
        )
        sim_rate_ratio = rbind(sim_rate_ratio, this_test_df)
    }
}


# --- Calculate corrected rate ratios and CI (Supp Fig 10d) ---
corrected_test_df = test_df1[test_df1$region %in% c('tarbs_site', 'genome'), ]
sim_rate_ratio = sim_rate_ratio[sim_rate_ratio$region %in% c('tarbs_site', 'genome'), ]
corrected_test_df = merge(corrected_test_df, sim_rate_ratio, by = c('region', 'cluster_id'), 
                            suffixes = c('_obs', '_sim'))
corrected_test_df$rate_ratio = corrected_test_df$rate_ratio_obs / corrected_test_df$rate_ratio_sim
corrected_test_df$ci_low = corrected_test_df$ci_low / corrected_test_df$rate_ratio_sim
corrected_test_df$ci_high = corrected_test_df$ci_high / corrected_test_df$rate_ratio_sim


# --- Replication timing of ARBS by tumor binding intensity (Supp Fig 10c) ---
# Group TARBS into quartiles by mean tumor binding intensity and annotate mutations
site_file_list = list.files(paste0(input_dir, '/sites'), 
                            pattern = 'mean_tumor_score', full.names = TRUE)
site_file_list = c(site_file_list, paste0(input_dir, '/sites/NARBS.bed'))
# Annotate observed and simulated mutations with TARBS group
obs_muts_df$tarbs_group = ''
sim_muts_df$tarbs_group = ''
tarbs_gr_list = list()
for (site_file in site_file_list) {
    this_tarbs_df = read.table(site_file, sep = '\t', header = FALSE, quote = '', 
                                stringsAsFactors = FALSE)
    names(this_tarbs_df) = c('chr', 'start', 'end')

    this_gr_list = rm2_site_flank(this_tarbs_df, window_size = 200)
    this_tarbs_gr = this_gr_list$site
    if (grepl('NARBS', site_file)) {
        grp_name = 'NARBS'
    } else {
        # Get group name
        file_number = gsub('TARBS_mean_tumor_score_4_grps|\\.bed', '', basename(site_file))
        grp_name = paste0('TARBS_Q', as.integer(file_number))
    }
    this_muts_gr = subsetByOverlaps(obs_muts_gr, this_tarbs_gr)
    obs_muts_df$tarbs_group[obs_muts_df$mut_index %in% unique(this_muts_gr$mut_index)] = grp_name

    sim_this_muts_gr = subsetByOverlaps(sim_muts_gr, this_tarbs_gr)
    sim_muts_df$tarbs_group[sim_muts_df$mut_index %in% unique(sim_this_muts_gr$mut_index)] = grp_name

    #
    tarbs_gr_list[[grp_name]] = this_gr_list$site
}


# --- Count RT seq length by TARBS group ---
site_count_df = data.frame()
for (region_name in names(tarbs_gr_list)) {
    this_gr = tarbs_gr_list[[region_name]]
    this_gr$id = paste0(region_name, '_', 1:length(this_gr))
    this_gr$rt_label = ''
    #
    for (rt_label in c('early', 'mid', 'late')) {
        this_rt_gr = rt_gr[rt_gr$rt_label == rt_label]
        this_overlap_gr = subsetByOverlaps(this_gr, this_rt_gr)
        overlap_index = (this_gr$id %in% unique(this_overlap_gr$id))        
        this_gr$rt_label[overlap_index] = paste(this_gr$rt_label[overlap_index], rt_label, sep = ',')    
    }
    this_gr$rt_label = gsub('^,', '', this_gr$rt_label)
    # Count RT label
    this_count = data.frame(table(this_gr$rt_label))
    this_count$region = region_name
    site_count_df = rbind(site_count_df, this_count)
}
names(site_count_df)[1:2] = c('rt_label', 'n_sites')
site_count_df$rt_label[grepl(',|^$', site_count_df$rt_label)] = NA
site_count_df$total_site = tapply(site_count_df$n, site_count_df$region, sum)[site_count_df$region]
site_count_df$proportion = site_count_df$n / site_count_df$total_site
site_count_df$len = site_count_df$n_site * 200 * 2
site_count_df$len_Mb = site_count_df$len / 10^6
site_count_df = site_count_df[!is.na(site_count_df$rt_label), ]


# --- TARBS group RT bias ---
grp_count_df = count(obs_muts_df, tarbs_group, rt_label)
grp_count_df = grp_count_df[grp_count_df$tarbs_group != '', ]
grp_count_df = grp_count_df[grp_count_df$rt_label != '', ]
grp_count_df = dplyr::left_join(grp_count_df, site_count_df[c('region', 'rt_label', 'len', 'len_Mb')], 
                                by = join_by(tarbs_group == region, rt_label == rt_label))
grp_count_df$mut_per_mb = grp_count_df$n / grp_count_df$len_Mb
grp_count_df$mut_per_mb_per_patient = grp_count_df$mut_per_mb / length(unique(obs_muts_df$Sample_ID))


# --- 95% CI estimate with Poisson test (Supp Fig 10c) ---
test_df3 = data.frame()
for (region_name in unique(grp_count_df$tarbs_group)) {
    this_count = grp_count_df[grp_count_df$tarbs_group == region_name, ]
    #
    early_muts = this_count[this_count$rt_label == 'early', 'n']
    late_muts = this_count[this_count$rt_label == 'late', 'n']
    early_seq = this_count[this_count$rt_label == 'early', 'len']
    late_seq = this_count[this_count$rt_label == 'late', 'len']
    # Poisson test
    this_test = poisson.test(x = c(late_muts, early_muts), 
                                T = c(late_seq, early_seq), alternative = 'two.sided')
    this_test_df = data.frame(
        region = region_name,
        p_val = this_test$p.value,
        rate_ratio = this_test$estimate, 
        ci_low = this_test$conf.int[1], 
        ci_high = this_test$conf.int[2]
    )
    test_df3 = rbind(test_df3, this_test_df)
}


# --- Simulated rate ratios ---
sim_grp_count_df = count(sim_muts_df, tarbs_group, rt_label)
sim_grp_count_df = sim_grp_count_df[sim_grp_count_df$tarbs_group != '', ]
sim_grp_count_df = sim_grp_count_df[sim_grp_count_df$rt_label != '', ]
sim_grp_count_df = dplyr::left_join(sim_grp_count_df, site_count_df[c('region', 'rt_label', 'len', 'len_Mb')], 
                                by = join_by(tarbs_group == region, rt_label == rt_label))
sim_grp_count_df$mut_per_mb = sim_grp_count_df$n / sim_grp_count_df$len_Mb
sim_grp_count_df$mut_per_mb_per_patient = sim_grp_count_df$mut_per_mb / length(unique(obs_muts_df$Sample_ID))
#
sim_grp_rate_ratio = data.frame()
for (region_name in unique(sim_grp_count_df$tarbs_group)) {
    this_count = sim_grp_count_df[sim_grp_count_df$tarbs_group == region_name, ]
    #
    early_muts = this_count[this_count$rt_label == 'early', 'n']
    late_muts = this_count[this_count$rt_label == 'late', 'n']
    early_seq = this_count[this_count$rt_label == 'early', 'len']
    late_seq = this_count[this_count$rt_label == 'late', 'len']
    # Estimate rate ratio
    this_test = poisson.test(x = c(late_muts, early_muts), 
                                T = c(late_seq, early_seq), alternative = 'two.sided')
    this_test_df = data.frame(
        region = region_name,
        rate_ratio = this_test$estimate
    )
    sim_grp_rate_ratio = rbind(sim_grp_rate_ratio, this_test_df)
}


# --- Calculate corrected rate ratios and CI (Supp Fig 10c) ---
corrected_test_df3 = merge(test_df3, sim_grp_rate_ratio, by = 'region', suffixes = c('_obs', '_sim'))
corrected_test_df3$rate_ratio = corrected_test_df3$rate_ratio_obs / corrected_test_df3$rate_ratio_sim
corrected_test_df3$ci_low = corrected_test_df3$ci_low / corrected_test_df3$rate_ratio_sim
corrected_test_df3$ci_high = corrected_test_df3$ci_high / corrected_test_df3$rate_ratio_sim


