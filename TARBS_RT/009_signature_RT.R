#' Replication timing bias of signatures (Ext Data Fig 5a) 
setwd('/u/kcheng/scripts/hmf')
source('TARBS_RT/000_TARBS_RT_utils.R')



# --- Load mutations ---
# Observed
obs_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
# Simulated
sim_muts_df = readRDS(paste0(input_dir, '/sigprofiler_simulator/annotated_muts/simulated_mut_df_region_RT.rds'))


# --- Compute observed RT ratios ---
obs_count_df = dplyr::count(obs_muts_df, Sample_ID, Top_Signature, rt_label)
# Add all signature counts
obs_all_count_df = dplyr::count(obs_muts_df, Sample_ID, rt_label)
obs_all_count_df$Top_Signature = 'All mutations' 
obs_count_df = rbind(obs_count_df, obs_all_count_df)
# Filter
obs_count_df = obs_count_df[obs_count_df$rt_label != '', ]
obs_count_df = obs_count_df[obs_count_df$n >= 10, ]
obs_count_df = reshape2::dcast(obs_count_df, Sample_ID + Top_Signature ~ rt_label, 
                                value.var = 'n', fill = NA)
obs_count_df = obs_count_df[!is.na(obs_count_df$early) & !is.na(obs_count_df$late), ]
obs_count_df$late_early_ratio = obs_count_df$late / obs_count_df$early


# --- Compute simulated RT ratios ---
sim_count_df = dplyr::count(sim_muts_df, samp_id, max_prob_sig, rt_label)
# Add all signature counts
sim_all_count_df = dplyr::count(sim_muts_df, samp_id, rt_label)
sim_all_count_df$max_prob_sig = 'All mutations' 
sim_count_df = rbind(sim_count_df, sim_all_count_df)
#
sim_count_df = sim_count_df[sim_count_df$rt_label != '', ]
sim_count_df = sim_count_df[sim_count_df$n >= 10, ]
sim_count_df = reshape2::dcast(sim_count_df, samp_id + max_prob_sig ~ rt_label, 
                                value.var = 'n', fill = NA)
sim_count_df = sim_count_df[!is.na(sim_count_df$early) & !is.na(sim_count_df$late), ]
sim_count_df$late_early_ratio = sim_count_df$late / sim_count_df$early


# --- Combine dataframes ---
obs_count_df$group = 'Observed'
sim_count_df$group = 'Simulated'
names(sim_count_df) = names(obs_count_df)
combined_df = rbind(obs_count_df, sim_count_df)
combined_df = combined_df[!(combined_df$Top_Signature %in% c('SBS52', 'SBS54')), ]


# --- Calculate corrected RT ratio ---
corrected_df = reshape2::dcast(combined_df, Sample_ID + Top_Signature ~ group, 
                                value.var = 'late_early_ratio', fill = NA)
# Remove samples with either simulated or observed not computable
corrected_df = corrected_df[!is.na(corrected_df$Simulated) & !is.na(corrected_df$Observed), ]
corrected_df$corrected_RT_ratio =  corrected_df$Observed / corrected_df$Simulated

