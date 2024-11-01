#' Replication timing bias of location and mutations in ARBS (Fig 3h, Supp Fig 16a,c-d)
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)
library(dplyr)

# --- Load mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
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


# --- Count ARBS in RT regions (Supp Fig 16a) ---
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


# --- Test for enrichment/depletion of ARBS in RT regions (Supp Fig 16a) ---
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


# --- Mutation rate in RT regions by sample ---
samp_rt_counts = dplyr::count(all_muts_df, Sample_ID, cluster_id, region, rt_label)
samp_rt_counts$region[samp_rt_counts$region == ''] = 'genome'
samp_rt_counts = samp_rt_counts[samp_rt_counts$rt_label != '', ]
samp_rt_counts$joint_label = paste0(samp_rt_counts$region, '.', 
                                    samp_rt_counts$rt_label)
samp_rt_counts = dplyr::left_join(samp_rt_counts, 
                                    mut_rate_df[c('region', 'rt_label', 'len_Mb')], 
                                    by = c('region', 'rt_label'))
samp_rt_counts$mut_per_mb = samp_rt_counts$n / samp_rt_counts$len_Mb
samp_rt_counts = reshape2::dcast(samp_rt_counts, Sample_ID + cluster_id ~ joint_label, 
                                    value.var = 'mut_per_mb', fill = 0)
saveRDS(samp_rt_counts, paste0(input_dir, '/replication_timing/samp_rt_counts.rds'))


# --- ARBS replication timing bias compared to genome RT bias by cluster (Supp Fig 16d) ---
# RT mutation rate by cluster
cluster_rt_counts = dplyr::count(all_muts_df, region, cluster_id, rt_label)
cluster_rt_counts = within(cluster_rt_counts, cluster_id[cluster_id == ''] <- 'No_cluster')
cluster_rt_counts = cluster_rt_counts[cluster_rt_counts$rt_label != '', ]
cluster_rt_counts$region[cluster_rt_counts$region == ''] = 'genome'
cluster_rt_counts = dplyr::left_join(cluster_rt_counts, mut_rate_df[c('region', 'rt_label', 'len', 'len_Mb')], 
                                by = c('region', 'rt_label'))
cluster_rt_counts$mut_per_mb = cluster_rt_counts$n / cluster_rt_counts$len_Mb
cluster_rt_counts = cluster_rt_counts[cluster_rt_counts$cluster_id != 'No_cluster', ] 


# --- 95% CI of RT bias from Poisson distribution (Supp Fig 16d) ---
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


# --- Poisson test: TARBS RT bias different from genome RT bias (Supp Fig 16d) ---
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


# --- Regional RT bias in all samples by bootstrapping (Fig 3h) ---
rt_boot_func <- function(data, indices, col_name) {
    late_sum = sum(data[indices, paste0(col_name, '.late')])
    early_sum = sum(data[indices, paste0(col_name, '.early')])
    if (late_sum == 0 || early_sum == 0) {
        return(NA)
    } else {
        return(late_sum / early_sum)
    }
    return(late_sum / early_sum)
}
#
library(boot)
boot_r = 10000
col_list = grep('early$|mid$|late$', names(samp_rt_counts), value = TRUE)
col_list = unique(gsub('\\.(early$|mid$|late$)', '', col_list))
boot_df = data.frame()
obj_list = list()
samp_rt_counts = samp_rt_counts[samp_rt_counts$cluster_id != 'No_cluster', ]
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


# --- Replication timing of ARBS by tumor binding intensity ---
# Group TARBS into quartiles by mean tumor binding intensity and annotate mutations
site_file_list = list.files(paste0(input_dir, '/sites'), 
                            pattern = 'mean_tumor_score|NARBS', full.names = TRUE)
all_muts_df$tarbs_group = ''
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
    this_muts_gr = subsetByOverlaps(all_muts_gr, this_tarbs_gr)
    all_muts_df$tarbs_group[all_muts_df$mut_index %in% unique(this_muts_gr$mut_index)] = grp_name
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
grp_count_df = count(all_muts_df, tarbs_group, rt_label)
grp_count_df = grp_count_df[grp_count_df$tarbs_group != '', ]
grp_count_df = grp_count_df[grp_count_df$rt_label != '', ]
grp_count_df = dplyr::left_join(grp_count_df, site_count_df[c('region', 'rt_label', 'len', 'len_Mb')], 
                                by = join_by(tarbs_group == region, rt_label == rt_label))
grp_count_df$mut_per_mb = grp_count_df$n / grp_count_df$len_Mb
grp_count_df$mut_per_mb_per_patient = grp_count_df$mut_per_mb / length(unique(all_muts_df$Sample_ID))


# --- 95% CI estimate with Poisson test (Supp Fig 16c) ---
test_df7 = data.frame()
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
    test_df7 = rbind(test_df7, this_test_df)
}
