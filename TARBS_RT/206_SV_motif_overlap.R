#' Overlap SV breakpoint flanks with FIMO motif hits
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)


# --- Take shell args ---
default_list = list(
	simulation_name = 'observed'
)
# Parse command line args
args = commandArgs(traillingOnly = TRUE, asValue = TRUE, excludeReserved = TRUE, 
                    default = default_list)
simulation_name = args$simulation_name
cat(paste0('Procsessing ', simulation_name, '\n'))


# Paths
dist_threshold = 200
data_save_path = paste0(input_dir, '/SV/fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')
rand_dir = paste0(input_dir, '/SV/randomized_SVs')
save_dir = paste0(input_dir, '/SV/processed_fimo_data')


# --- Load cSV breakpoint flanks ---
if (simulation_name == 'observed') {
    brkpt_file_path = paste0(input_dir, '/SV/fimo/brkpt_flank_gr.rds')
} else {
    brkpt_file_path = paste0(rand_dir, '/rand_SV_', simulation_name, 
                                '_brkpt_flank_gr.rds')
}
brkpt_flank_gr = readRDS(brkpt_file_path)
brkpt_flank_df = mut_gr2df(brkpt_flank_gr, no_seq = TRUE, add_col = TRUE)
brkpt_flank_df$mut_index = with(brkpt_flank_df, paste(chr, start, end, sep = '_'))
# SV_id to match fimo_df 
brkpt_flank_df$SV_id = brkpt_flank_df$id
brkpt_flank_df$flank_id = mapply(function(x, y) gsub(paste0('^', x, '_'), '', y), 
                                    brkpt_flank_df$SV_id , brkpt_flank_df$uid)


# --- Load FIMO results ---
fimo_df = readRDS(paste0(data_save_path, '/wg_fimo_df.rds'))
fimo_gr = readRDS(paste0(data_save_path, '/wg_fimo_gr.rds'))


# --- Match fimo results to breakpoint flanks by overlap ---
overlap_hits = findOverlaps(fimo_gr, brkpt_flank_gr, ignore.strand = TRUE)
fimo_expanded_df = data.frame()
pb = progress_bar_init(length(overlap_hits), 'Matching FIMO to breakpoint flanks')
for (i in 1:length(overlap_hits)) {
    fimo_idx = queryHits(overlap_hits)[i]
    brkpt_idx = subjectHits(overlap_hits)[i]    
    # Copy the fimo_df row
    expanded_row = fimo_df[fimo_idx, ]
    # Add the SV_id from the overlapping brkpt_flank_gr
    expanded_row$overlap_SV_id = brkpt_flank_gr$uid[brkpt_idx]
    fimo_expanded_df = rbind(fimo_expanded_df, expanded_row)
    pb$tick()
}
pb$terminate()
# Replace original fimo_df with expanded version
fimo_df = fimo_expanded_df


# Breakpoint identity
fimo_df$sequence_name = fimo_df$overlap_SV_id # To match downstream scripts
fimo_df$SV_id = gsub('_brkpt[12]_(up|down)stream', '', fimo_df$sequence_name)
fimo_df$brkpt = sapply(fimo_df$sequence_name, function(x) unlist(strsplit(x, '_'))[3])
fimo_df$flank_side = sapply(fimo_df$sequence_name, function(x) unlist(strsplit(x, '_'))[4])
fimo_df$flank_id = paste0(fimo_df$brkpt, '_', fimo_df$flank_side)
# Breakpoint flank coordinates 
fimo_df$flank_start = as.integer(brkpt_flank_df$start[match(fimo_df$sequence_name, brkpt_flank_df$uid)])
fimo_df$flank_end = as.integer(brkpt_flank_df$end[match(fimo_df$sequence_name, brkpt_flank_df$uid)])
# Motif distance from breakpoint
fimo_df$dist_from_brkpt = with(fimo_df, ifelse(grepl('upstream', sequence_name), 
												flank_end - end, 
                                                start - flank_start))
# Gene annotation
fimo_df$gene_name = fimo_df$motif_alt_id
# Motif tag for aggregation
fimo_df$motif_tag = paste0(fimo_df$gene_name, '_', fimo_df$dist_from_brkpt, 'bp')
# FDR
fimo_df = apply_fdr(fimo_df, p_val_col = 'p.value')
saveRDS(fimo_df, paste0(save_dir, '/', simulation_name, '_processed_fimo_df.rds'))


# --- Make GRanges for SV overlapping motifs ---
fimo_df$brkpt_chr = fimo_df$chr
fimo_df$motif_chr_start = fimo_df$start
fimo_df$motif_chr_end = fimo_df$end
motif_df = fimo_df[, c('chr', 'start', 'end', 'strand', 'gene_name', 'motif_id', 
                        'score', 'p.value', 'q.value', 'dist_from_brkpt', 
                        'sequence_name', 'matched_sequence')]
motif_gr = mut_df2gr(motif_df, no_seq = TRUE, use_ref = TRUE, add_col = TRUE)
# Save motif GRanges
saveRDS(motif_gr, paste0(save_dir, '/', simulation_name, '_motif_gr.rds'))
