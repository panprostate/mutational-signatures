#' Compute corrected RT ratio for TCGA samples
source('TARBS_RT/000_TARBS_RT_utils.R')


# --- Load observed and simulated mutations ---
mut_dir = paste0(input_dir, '/TCGA')
obs_mut_df = readRDS(paste0(mut_dir, '/hg19_TCGA_observed_mut_df.rds'))
obs_mut_df$Sample_ID = obs_mut_df$samp_id
sim_mut_df = readRDS(paste0(mut_dir, '/hg19_TCGA_simulated_mut_df.rds'))
sim_mut_df$Sample_ID = sim_mut_df$samp_id


# --- Compute observed RT ratios ---
obs_count_df = dplyr::count(obs_mut_df, Sample_ID, rt_label)
# Filtering
obs_count_df = obs_count_df[obs_count_df$rt_label != '', ]
obs_count_df = obs_count_df[obs_count_df$n >= 10, ]
obs_count_df = reshape2::dcast(obs_count_df, Sample_ID ~ rt_label, value.var = 'n', fill = NA)
cat('Observed: Low mut number = ', sum(is.na(obs_count_df$early) | is.na(obs_count_df$late)), '\n')
obs_count_df = obs_count_df[!is.na(obs_count_df$early) & !is.na(obs_count_df$late), ]
# Late/early ratio
obs_count_df$late_early_ratio = obs_count_df$late / obs_count_df$early


# --- Compute simulated RT ratios ---
# All mutation counts
sim_count_df = dplyr::count(sim_mut_df, Sample_ID, rt_label)
# Filtering
sim_count_df = sim_count_df[sim_count_df$rt_label != '', ]
sim_count_df = sim_count_df[sim_count_df$n >= 10, ]
sim_count_df = reshape2::dcast(sim_count_df, Sample_ID ~ rt_label, value.var = 'n', fill = NA)
cat('Simulated: Low mut number = ', sum(is.na(sim_count_df$early) | is.na(sim_count_df$late)), '\n')
sim_count_df = sim_count_df[!is.na(sim_count_df$early) & !is.na(sim_count_df$late), ]
# Late/early ratio
sim_count_df$late_early_ratio = sim_count_df$late / sim_count_df$early


# --- Correct RT ratio ---
obs_count_df$group = 'Observed'
sim_count_df$group = 'Simulated'
correct_df = rbind(obs_count_df, sim_count_df)
correct_df = reshape2::dcast(correct_df, Sample_ID ~ group, value.var = 'late_early_ratio', 
                                fill = NA)
# Remove samples with either simulated or observed not computable
correct_df = correct_df[!is.na(correct_df$Simulated) & !is.na(correct_df$Observed), ]
correct_df$OE_ratio =  correct_df$Observed / correct_df$Simulated


# --- Save corrected RT ratio ---
names(correct_df) = c('Observed_RT_ratio', 'Expected_RT_ratio', 'Corrected_RT_ratio')
write.csv(correct_df, paste0(input_dir, '/TCGA/TCGA_RT_ratio.csv'), row.names = FALSE)
