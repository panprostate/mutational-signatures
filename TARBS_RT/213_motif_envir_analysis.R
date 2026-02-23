#' Combined analysis of motif change, nearby motifs and ChIP-seq annotations to identify 
#' mutations generating potential new TF binding combos
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)


# Save paths
data_save_path = paste0(input_dir, '/SNV_fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')


# --- Load annotated mutations ---
mut_df = readRDS(paste0(data_save_path, '/annotated_SNVs.rds'))
mut_id_counts = dplyr::count(mut_df, mut_index)
mut_id_counts = mut_id_counts[order(-mut_id_counts$n), ]


# --- Load processed motif df ---
df = readRDS(paste0(data_save_path, '/processed_motif_df.rds'))
df$loc_id = sapply(strsplit(df$uid, '\\|'), function(x) x[1])
df$mut_id = sapply(strsplit(df$uid, '\\|'), function(x) x[2])
df$motif_id = df$motif_alt_id_ref
# Combined motif change of mutation - process mutations that have multiple motif hits of the same TF
mut_list = unique(df$mut_id)
motif_list = unique(df$motif_id)
motif_change_df = data.frame()
pb = progress_bar_init(length(mut_list), 'Processing mutations for motif changes')
for (mut_id in mut_list) {
    for (motif_name in motif_list) {
        sub_df = df[df$mut_id == mut_id & df$motif_id == motif_name, ]
        if (nrow(sub_df) == 0) next
        change_str = fimo_diff.motif_change(motif_name, sub_df)
        motif_change_df = rbind(
            motif_change_df, 
            data.frame(mut_id = mut_id, motif_id = motif_name, motif_change = change_str)
        )
    }
    pb$tick()
}
pb$terminate()

# Add mutation counts to df and motif_change_df
df$mut_count = mut_id_counts$n[match(df$mut_id, mut_id_counts$mut_index)]
motif_change_df$mut_count = mut_id_counts$n[match(motif_change_df$mut_id, mut_id_counts$mut_index)]


# --- Propagate combined motif change to mut_df, which has entries of multiple patients having the same mutation ---
for (motif_name in motif_list) {
    col_name = paste0(motif_name, '_motif_change')
    this_motif_change = motif_change_df[motif_change_df$motif_id == motif_name, ]
    #
    mut_df[[col_name]] = this_motif_change$motif_change[match(mut_df$mut_index, this_motif_change$mut_id)]
    mut_df[[col_name]][is.na(mut_df[[col_name]])] = 'None'
}


# --- Mutation of interest: any mutation that has a significant motif overlap in either ref or alt sequence --- 
mut_oi_df = mut_df[mut_df$mut_index %in% df$mut_id, ]
saveRDS(motif_change_df, paste0(data_save_path, '/motif_change.rds'))
saveRDS(mut_oi_df, paste0(data_save_path, '/muts_of_interest.rds'))


# --- Potential new TF binding combos ---
mut_oi_df = within(mut_oi_df, new_combo_AR <- (AR_motif_change == 'Gain' & (nearby_FOXA1_motif | nearby_HOXB13_motif | FOXA1 | HOXB13)))
mut_oi_df = within(mut_oi_df, new_combo_FOXA1 <- (FOXA1_motif_change == 'Gain' & (nearby_AR_motif | nearby_HOXB13_motif | tumor_AR | HOXB13)))
mut_oi_df = within(mut_oi_df, new_combo_HOXB13 <- (HOXB13_motif_change == 'Gain' & (nearby_AR_motif | nearby_FOXA1_motif | tumor_AR | FOXA1)))
new_combo_df = mut_oi_df[mut_oi_df$new_combo_AR | mut_oi_df$new_combo_FOXA1 | mut_oi_df$new_combo_HOXB13, ]
saveRDS(new_combo_df, paste0(data_save_path, '/muts_with_new_combos.rds'))

