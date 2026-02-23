#' Rerun FIMO on hits that dont have matching ref/alt pairs, for getting p-value for comparison 
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)
library(universalmotif)


# --- Parameters ---
dist_threshold = 25 # bp flanking mutation position considered
p_diff_threshold = 2


# Save paths
data_save_path = paste0(input_dir, '/SNV_fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')


# --- Load mutations ---
mut_df = readRDS(paste0(input_dir, '/mutations/all_muts_df.rds'))
mut_df$mut_id = mut_index(mut_df, id_col = NULL)
# SNVs only
mut_df$mut_class = vectorized.classify_mut(mut_df)
mut_df = mut_df[mut_df$mut_class == 'snv', ]
mut_gr = mut_df2gr(mut_df, use_ref = TRUE, add_col = TRUE)
# De-duplicate muts
cat(paste0('Total muts = ', length(mut_gr), '\nUnique muts = ', 
            length(unique(mut_gr$mut_id)), '\n'))
mut_gr = mut_gr[!duplicated(mut_gr$mut_id)]


# --- Load ref fimo results ---
fimo_df = readRDS(paste0(data_save_path, '/ref_fimo_df.rds'))
# Motif location
fimo_df$chr = fimo_df$sequence_name
fimo_df$end = fimo_df$stop
fimo_df$loc_id = paste0(fimo_df$chr, '_', fimo_df$start, '_', fimo_df$end, '_', 
                        fimo_df$strand, '_', fimo_df$motif_id)


# --- Load Alt fimo results ---
alt_df = readRDS(paste0(data_save_path, '/alt_fimo_df.rds'))
# Deduce motif chromosome positions
alt_df$chr = sapply(strsplit(alt_df$sequence_name, '_'), function(x) x[1])
alt_df$mut_pos = sapply(strsplit(alt_df$sequence_name, '_'), function(x) as.integer(x[2]))
alt_df$chr_start = alt_df$mut_pos - (dist_threshold + 1 - alt_df$start)
alt_df$chr_end = alt_df$mut_pos + (alt_df$stop - (dist_threshold + 1))
alt_df$loc_id = paste0(alt_df$chr, '_', alt_df$chr_start, '_', alt_df$chr_end, '_', 
                        alt_df$strand, '_', alt_df$motif_id)
alt_df$rerun_name = paste0(alt_df$loc_id, '|', alt_df$sequence_name)


# --- Generate alt rerun sequences (for motifs in ref with no matching alt) ---
# Annotate fimo results with overlapping mut_id
fimo_gr = mut_df2gr(fimo_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
overlaps = findOverlaps(fimo_gr, mut_gr)
fimo_with_mut = fimo_gr[queryHits(overlaps)]
mcols(fimo_with_mut)[['mut_id']] = mut_gr$mut_id[subjectHits(overlaps)]
fimo_df$overlap_mut = fimo_df$loc_id %in% fimo_with_mut$loc_id
# Does the ref motif have a matching alt motif result?
fimo_df$has_matching = (fimo_df$loc_id %in% alt_df$loc_id)
# Processed ref fimo results for saving
fimo_df1 = mut_gr2df(fimo_with_mut, no_seq = TRUE, add_col = TRUE)
fimo_df1$rerun_name = paste0(fimo_df1$loc_id, '|', fimo_df1$mut_id, '_ref')
# Format motif positions
alt_rerun_df = mut_gr2df(fimo_with_mut, no_seq = TRUE, add_col = TRUE)
alt_rerun_df$start = as.integer(alt_rerun_df$start)
alt_rerun_df$end = as.integer(alt_rerun_df$end)
alt_rerun_df$mut_ref = sapply(strsplit(alt_rerun_df$mut_id, '_'), function(x) x[4])
alt_rerun_df$mut_alt = sapply(strsplit(alt_rerun_df$mut_id, '_'), function(x) x[5])
alt_rerun_df$mut_chr_pos = sapply(strsplit(alt_rerun_df$mut_id, '_'), function(x) as.integer(x[2]))
# Substitution base is reverse complement if on negative strand
alt_rerun_df$substituted_base = ifelse(alt_rerun_df$strand == '-', 
                                      reverseComplement(DNAStringSet(alt_rerun_df$mut_alt)), 
                                      alt_rerun_df$mut_alt)
# Positive strand alt sequence
pos_alt_rerun_df = alt_rerun_df[alt_rerun_df$strand == '+', ]
pos_alt_rerun_df$mut_pos_in_motif = (pos_alt_rerun_df$mut_chr_pos - pos_alt_rerun_df$start) + 1
pos_alt_rerun_df$mutated_seq = with(pos_alt_rerun_df, {
    paste0(
        substr(matched_sequence, 1, mut_pos_in_motif - 1),
        substituted_base,
        substr(matched_sequence, mut_pos_in_motif + 1, nchar(matched_sequence))
    )
})
# Negative strand alt sequence
neg_alt_rerun_df = alt_rerun_df[alt_rerun_df$strand == '-', ]
# neg_alt_rerun_df$mut_pos_in_motif = (neg_alt_rerun_df$mut_chr_pos - neg_alt_rerun_df$start) + 1
neg_alt_rerun_df$mut_pos_in_motif = neg_alt_rerun_df$end - neg_alt_rerun_df$mut_chr_pos + 1
neg_alt_rerun_df$mutated_seq = with(neg_alt_rerun_df, {
    paste0(
        substr(matched_sequence, 1, mut_pos_in_motif - 1),
        substituted_base,
        substr(matched_sequence, mut_pos_in_motif + 1, nchar(matched_sequence))
    )
})
# Filter for motifs with no matching alt 
rerun_df = rbind(pos_alt_rerun_df, neg_alt_rerun_df)
rerun_df$rerun_name = paste0(rerun_df$loc_id, '|', rerun_df$mut_id, '_alt')
# rerun_df$has_matching = (rerun_df$loc_id %in% alt_df$loc_id)
rerun_df$has_matching = (rerun_df$rerun_name %in% alt_df$rerun_name)
rerun_df = rerun_df[!rerun_df$has_matching, ]
# Write fasta file for alt rerun
alt_rerun_seq = rerun_df$mutated_seq
alt_rerun_names = rerun_df$rerun_name
alt_rerun_fasta_file = paste0(data_save_path, '/alt_rerun_seq.fasta')
write_fasta(alt_rerun_seq, alt_rerun_names, alt_rerun_fasta_file)
cat(paste0(length(alt_rerun_seq), ' alt seq for rerun\n'))


# --- Generate ref rerun sequences (for motifs in alt with no matching ref) ---
# Match with ref motifs
alt_df$has_matching = (gsub('_alt', '_ref', alt_df$rerun_name) %in% fimo_df1$rerun_name)
# Make alt motif GRanges
alt_df$motif_start = alt_df$start
alt_df$motif_stop = alt_df$stop
alt_df$start = alt_df$chr_start
alt_df$end = alt_df$chr_end
alt_gr = mut_df2gr(alt_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
# Write fasta file for ref rerun
ref_rerun_gr = alt_gr[!alt_gr$has_matching]
ref_rerun_seq = get_hg19_seq(ref_rerun_gr)
ref_rerun_names = paste0(ref_rerun_gr$loc_id, '|', ref_rerun_gr$sequence_name)
ref_rerun_names = gsub('_alt$', '_ref', ref_rerun_names)
#
ref_rerun_fasta_file = paste0(data_save_path, '/ref_rerun_seq.fasta')
write_fasta(ref_rerun_seq, ref_rerun_names, ref_rerun_fasta_file)
cat(paste0(length(ref_rerun_seq), ' ref seq for rerun\n'))


# --- Save processed fimo1 results ---
saveRDS(fimo_df1, paste0(data_save_path, '/ref_fimo1_df.rds'))
saveRDS(alt_df, paste0(data_save_path, '/alt_fimo1_df.rds'))


