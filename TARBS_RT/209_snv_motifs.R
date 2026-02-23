#' Run FIMO on SNV alt sequences and reference genome 
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)
library(universalmotif)


# --- Parameters ---
MAKE_FASTA = TRUE
RUN_FIMO = TRUE
ANALYSIS = TRUE
flank_bp = 25  # Number of flanking bases on each side of mutation


# Save paths
data_save_path = paste0(input_dir, '/SNV_fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')


# --- JASPAR 2024 motif table ---
jaspar_info_df = read.csv(paste0(input_dir, '/jaspar2024/jaspar_info.csv'), 
							stringsAsFactors = FALSE)
selected_df = read.csv(paste0(input_dir, '/jaspar2024/selected_motifs.csv'), 
						stringsAsFactors = FALSE)


# --- Write fasta file for FIMO runs ---
alt_fasta_file = paste0(data_save_path, '/ppcg_all_muts_alt.fasta')
if (MAKE_FASTA) {
    # Load mutations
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
    # Get left and right flanking sequences separately
    l_flank = GenomicRanges::flank(mut_gr, flank_bp)
    r_flank = GenomicRanges::flank(mut_gr, -flank_bp)
    r_flank = GenomicRanges::shift(r_flank, 1)
    l_seq = get_hg19_seq(l_flank)
    r_seq = get_hg19_seq(r_flank)
    # Make full sequences
    full_alt_seq = paste0(l_seq, mut_gr$alt, r_seq)
    names(full_alt_seq) = paste0(mut_gr$mut_id, '_alt')
    # Save fasta
    write_fasta(full_alt_seq, names(full_alt_seq), alt_fasta_file)
}


# --- Make FASTA file ---
fasta_file = paste0(data_save_path, '/hg19_plus_alt.fasta')
if (MAKE_FASTA) {
    cat('Generating whole genome FASTA...')
    hg19_seq = BSgenome::getSeq(BSgenome.Hsapiens.UCSC.hg19::Hsapiens)
    # Select major chromosomes without mitochondria
    permitted_chrs = paste0('chr', c(1:22, 'X', 'Y'))
    hg19_seq = hg19_seq[permitted_chrs]
	alt_seq = read_fasta(paste0(data_save_path, '/ppcg_all_muts_alt.fasta'))
    # Combine and save fasta
	hg19_alt_seq = c(hg19_seq, alt_seq)
    write_fasta(hg19_alt_seq, names(hg19_alt_seq), fasta_file)
    cat('Done\n')
}


# --- Run FIMO ---
if (RUN_FIMO) {
    selected_df = selected_df[selected_df$name %in% c('AR', 'FOXA1', 'HOXB13'), ]
    for (i in 1:nrow(selected_df)) {
        #
        motif_name = selected_df$name[i]
        motif_id = gsub('\\.', '_', selected_df$matrix_id[i])
        motif_str = selected_df$motif_str[i]
        motif_file = selected_df$file_path[i]
        #
        output_dir = paste0(fimo1_folder, '/', motif_str)
        if (dir.exists(output_dir)) {
            cat(paste0('Skipping ', motif_name, '(', motif_id, '). Output exists.\n'))
            next
        }
        cat(paste0('Running FIMO for ', motif_name, '(', motif_id, ') on hg19...'))
        run_fimo_fasta(fasta_file = fasta_file, 
                        output_dir = output_dir, 
                        motif_file = motif_file, 
                        verbosity = 1)
        cat('Done\n')
    }
}


# --- Load and aggregate FIMO results ---
if (ANALYSIS) {
    folder_list = list.files(fimo1_folder, pattern = 'AR-|FOXA1-|HOXB13-', full.names = TRUE)
    fimo_df = data.frame()
    for (folder in folder_list) {
        motif_id = basename(folder)
        this_df = read.table(paste0(folder, '/fimo.tsv'), sep = '\t', header = TRUE)
        fimo_df = rbind(fimo_df, this_df)
    }
    cat('Total FIMO hits = ', nrow(fimo_df), '\n')   

    # --- Alt seq hits ---
    alt_df = fimo_df[grepl('_', fimo_df$sequence_name), ]
    # Filter out motifs that do not actually overlap the Alt base
    alt_df$is_alt = ((alt_df$start <= flank_bp + 1) & 
                            (alt_df$stop >= flank_bp + 1))
    alt_df = alt_df[alt_df$is_alt, ]
    # Save
    saveRDS(alt_df, paste0(data_save_path, '/alt_fimo_df.rds'))

    # --- Genome hits ---
    fimo_df = fimo_df[!grepl('_', fimo_df$sequence_name), ]
    # Make GRanges
    fimo_df$chr = fimo_df$sequence_name
    fimo_df$end = fimo_df$stop
    fimo_gr = mut_df2gr(fimo_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
    # Save
    saveRDS(fimo_df, paste0(data_save_path, '/ref_fimo_df.rds'))
}

