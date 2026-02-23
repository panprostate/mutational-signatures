# Compare ARBS mutation rate of each IMF group to all other samples, Supp fig 8b
setwd('/u/kcheng/scripts/hmf')
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)


# --- Load mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
all_muts_df$mut_index = mut_index(all_muts_df, id_col = 'Sample_ID')
all_muts_df = cbind(all_muts_df, get_mut_trinuc_strand(all_muts_df))
cluster_list = c(paste0('CIN.Cluster_', 1:8), 'NoCIN')
all_muts_df = all_muts_df[all_muts_df$cluster_id %in% cluster_list, ]


# --- RM2 ---
# PARAMETERS
win_size = 200 
n_min_mut = 30 
# List of sites - testing TARBS only
site_file_list = list.files(paste0(input_dir, '/sites'), pattern = 'TARBS.bed', full.names = TRUE)
#
rm2_results = data.frame()
for (cluster_id in cluster_list) {
    # Subset mutations
    mut_df = all_muts_df[all_muts_df$cluster_id == cluster_id, ] # Cluster tested
    not_mut_df = all_muts_df[all_muts_df$cluster_id != cluster_id, ] # Other samples
    # Add cofactor column
    mut_df$cofac = 'cofac_0'
    not_mut_df$cofac = 'cofac_1'
    combined_mut_df = rbind(mut_df, not_mut_df)   
    #
    for (site_file in site_file_list) {
        # Check if already done
        save_file = paste0(input_dir, '/rm2_results/', cluster_id, '_vs_other_', 
                            basename(site_file), '.csv')
        if (file.exists(save_file)) {
            results = read.csv(save_file, stringsAsFactors = FALSE)
            rm2_results = rbind(rm2_results, results)
            cat('Skipping ', cluster_id, ' with ', basename(site_file), ', already done\n')
            next
        }
        # Load sites
        site_df = read.table(site_file, sep = '\t', header = TRUE, quote = '', 
                                stringsAsFactors = FALSE)
        names(site_df) = c('chr', 'start', 'end')
        # Run RM2
        results = RM2(combined_mut_df, site_df, window_size = win_size, 
                        cofactor_column = 'cofac', n_min_mut = n_min_mut)
        # Save results
        results$sample = cluster_id
        results$site = basename(site_file)
        rm2_results = rbind(rm2_results, results)
        write.csv(results, save_file, row.names = FALSE)
        cat('Processed ', cluster_id, ' with ', basename(site_file), '\n')
    }
}
# Apply FDR correction
rm2_results = apply_fdr(rm2_results, 'pp_cofac')
# Save results
saveRDS(rm2_results, paste0(input_dir, '/cluster_cofac_rm2_results.rds'))

