#' Annotate SNV with nearby motifs and ChIP-seq peaks 
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)


# Save paths
data_save_path = paste0(input_dir, '/SNV_fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')


# --- Load annotated mutations ---
mut_df = readRDS(paste0(input_dir, '/mutations/all_muts_df.rds'))
mut_df$mut_index = mut_index(mut_df, id_col = NULL)
# SNVs only
mut_df$mut_class = vectorized.classify_mut(mut_df)
mut_df = mut_df[mut_df$mut_class == 'snv', ]
mut_gr = mut_df2gr(mut_df, use_ref = TRUE, add_col = TRUE)
# De-duplicate muts
cat(paste0('Total muts = ', length(mut_gr), '\nUnique muts = ', 
            length(unique(mut_gr$mut_index)), '\n'))
mut_gr = mut_gr[!duplicated(mut_gr$mut_index)]


# Load ChIP-seq GRanges
annot_list = readRDS(paste0(input_dir, '/TF_gr_list.rds'))
# Overlap with mutations
for (annot_name in names(annot_list)) {
    annot_gr = annot_list[[annot_name]]
    this_overlap_gr = subsetByOverlaps(mut_gr, annot_gr)
    mut_df[[annot_name]] = FALSE
    mut_df[[annot_name]][mut_df$mut_index %in% unique(this_overlap_gr$mut_index)] = TRUE
}


# Expand mut_gr by 200bp on each side to check for existing motifs nearby
mut_gr_expanded = resize(mut_gr, width = width(mut_gr) + 400, fix = 'center')

# Load ref seq motifs
fimo_df1 = readRDS(paste0(data_save_path, '/ref_fimo1_df.rds'))
fimo_gr = mut_df2gr(fimo_df1, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)

# Initialize boolean columns 
mut_df$nearby_AR_motif = FALSE
mut_df$nearby_FOXA1_motif = FALSE
mut_df$nearby_HOXB13_motif = FALSE
mut_df$nearby_motif_loc_ids = ''

overlaps = findOverlaps(mut_gr_expanded, fimo_gr)
query_idx = queryHits(overlaps)
subject_idx = subjectHits(overlaps)

# Get TF names for all overlapping FIMO hits
tf_names = fimo_gr$motif_alt_id[subject_idx]
loc_ids = fimo_gr$loc_id[subject_idx]
overlapping_mut_indices = mut_gr$mut_index[query_idx]

# Overlap AR motifs
ar_mut_indices = unique(overlapping_mut_indices[tf_names == 'AR'])
if (length(ar_mut_indices) > 0) {
    mut_df$nearby_AR_motif[mut_df$mut_index %in% ar_mut_indices] = TRUE
}

# Overlap FOXA1 motifs
foxa1_mut_indices = unique(overlapping_mut_indices[tf_names == 'FOXA1'])
if (length(foxa1_mut_indices) > 0) {
    mut_df$nearby_FOXA1_motif[mut_df$mut_index %in% foxa1_mut_indices] = TRUE
}

# Overlap HOXB13 motifs
hoxb13_mut_indices = unique(overlapping_mut_indices[tf_names == 'HOXB13'])
if (length(hoxb13_mut_indices) > 0) {
    mut_df$nearby_HOXB13_motif[mut_df$mut_index %in% hoxb13_mut_indices] = TRUE
}

# Aggregate loc_ids for each mutation
loc_df = data.frame(mut_index = overlapping_mut_indices, loc_id = loc_ids, stringsAsFactors = FALSE)
loc_agg = aggregate(loc_id ~ mut_index, loc_df, function(x) paste(unique(x), collapse = ','))
mut_df$nearby_motif_loc_ids[match(loc_agg$mut_index, mut_df$mut_index)] = loc_agg$loc_id


saveRDS(mut_df, paste0(data_save_path, '/annotated_SNVs.rds'))


