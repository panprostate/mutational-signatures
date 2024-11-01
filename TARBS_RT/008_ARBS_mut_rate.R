# Mutation rate of ARBS and open chromatin sites (Fig 3d, Supp Fig 12a-d, Supp Fig 13, Supp Fig 16b)
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)


# --- Load mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
all_muts_df$mut_index = mut_index(all_muts_df, id_col = 'Sample_ID')
all_muts_df = cbind(all_muts_df, get_mut_trinuc_strand(all_muts_df))


# --- Generate subset of mutations ---
# All mutations (Supp Fig 12a-d)
save_txt(all_muts_df$mut_index, paste0(input_dir, '/mutation_lists/all.txt'))

# Signatures (Fig 3d)
sig_list = unique(all_muts_df$Top_Signature)
sig_list = setdiff(sig_list, c('SBS52', 'SBS54')) # Remove artefact signature
for (sig in sig_list) {
    muts_subset = all_muts_df$mut_index[all_muts_df$Top_Signature == sig]
    save_txt(muts_subset, paste0(input_dir, '/mutation_lists/', sig, '.txt'))
}

# Mutational process clusters (Supp Fig 13b)
cluster_list = unique(all_muts_df$cluster_id)
cluster_list = setdiff(cluster_list, 'No_cluster')
for (cluster_id in cluster_list) {
    muts_subset = all_muts_df$mut_index[all_muts_df$cluster_id == cluster_id]
    save_txt(muts_subset, paste0(input_dir, '/mutation_lists/', cluster_id, '.txt'))
}

# Signatures in each cluster (Supp Fig 13a,c)
for (cluster_id in cluster_list) {
    for (sig in sig_list) {
        muts_subset = all_muts_df$mut_index[all_muts_df$Top_Signature == sig & all_muts_df$cluster_id == cluster_id]
        save_txt(muts_subset, paste0(input_dir, '/mutation_lists/', cluster_id, '-', sig, '.txt'))
    }
}

# Replication timing (Supp Fig 16b)
rt_label_list = c('early', 'mid', 'late')
for (rt_label in rt_label_list) {
    muts_subset = all_muts_df$mut_index[all_muts_df$rt_label == rt_label]
    save_txt(muts_subset, paste0(input_dir, '/mutation_lists/', rt_label, '.txt'))
}


# --- RM2 ---
# PARAMETERS
win_size = 200 # AR window size (each side from centre point)
n_min_mut = 30 # Minimum number of mutations to run linear model
# List of mutation sets
mut_file_list = list.files(paste0(input_dir, '/mutation_lists'), full.names = TRUE)
# List of sites - NARBS, TARBS, openchromatin etc.
site_file_list = list.files(paste0(input_dir, '/sites'), full.names = TRUE)
#
rm2_results = data.frame()
for (mut_file in mut_file_list) {
    # Subset mutations
    mut_subset_index = read_txt(mut_file)
    mut_df = all_muts_df[all_muts_df$mut_index %in% mut_subset_index, ]
    for (site_file in site_file_list) {
        save_file = paste0(input_dir, '/rm2_results/', basename(mut_file), '_', 
                            basename(site_file), '.csv')
        if (file.exists(save_file)) {
            results = read.csv(save_file, stringsAsFactors = FALSE)
            rm2_results = rbind(rm2_results, results)
            cat('Skipping ', basename(mut_file), ' with ', basename(site_file), ', already done\n')
            next
        }
        # Load sites
        site_df = read.table(site_file, sep = '\t', header = TRUE, quote = '', 
                                stringsAsFactors = FALSE)
        names(site_df) = c('chr', 'start', 'end')
        # Run RM2
        results = RM2(mut_df, site_df, window_size = win_size, n_min_mut = n_min_mut)
        results$sample = basename(mut_file)
        results$site = basename(site_file)
        rm2_results = rbind(rm2_results, results)
        write.csv(results, save_file, row.names = FALSE)
        cat('Processed ', basename(mut_file), ' with ', basename(site_file), '\n')
    }
}

# Save results
saveRDS(rm2_results, paste0(input_dir, '/rm2_results.rds'))