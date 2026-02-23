# Process mutations
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)


all_muts_df = read.table(paste0(input_dir, '/mutations/SNV_indel_sig_annotated.tsv'), header = TRUE)
# Sample filtering
feat_df = read.csv(paste0(input_dir, '/ppcg_mutational_feature_chart.csv'))
feat_df = feat_df[feat_df$SampleType == 'TUM', ]
feat_df = feat_df[feat_df$selected_one_primary_per_donor, ]
remove_list = c(
	'PPCG0213a_DNA',  # Has < 100 any caller SNV+Indel
	'PPCG0142a_DNA' # All SNVs are SBS52 (artefact signature) in this sample, no indels
)
sample_list = setdiff(feat_df$WGS_AssayID, remove_list)
all_muts_df = all_muts_df[all_muts_df$Sample_ID %in% sample_list, ]
# Add IMF IDs 
act_df = readRDS(paste0(input_dir, '/Activities_Clusters_Classification_PPCG_CIN.rds'))
feat_df$max_clust = act_df$max.clust[match(feat_df$WGS_AssayID, rownames(act_df))]
# Add IMF to mutations
feat_df$cluster_id = gsub('-', '_', feat_df$max_clust)
feat_df$cluster_id[is.na(feat_df$max_clust) & feat_df$NoCIN_prop == 1] = 'NoCIN'
feat_df$cluster_id[is.na(feat_df$cluster_id)] = 'No_cluster'
all_muts_df$cluster_id = feat_df[match(all_muts_df$Sample_ID, feat_df$WGS_AssayID), 'cluster_id']
# Save filtered mutations
saveRDS(all_muts_df, paste0(input_dir, '/mutations/all_muts_df.rds'))
# Save formatted IMF IDs-sample mapping
write.csv(feat_df[c('WGS_AssayID', 'cluster_id')], paste0(input_dir, '/sample_cluster_id.csv'), 
            row.names = FALSE)

