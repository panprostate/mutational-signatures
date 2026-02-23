#' FIMO analysis on genome + fusion sequences
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)
library(universalmotif)


# --- To-do ---
MAKE_FASTA = TRUE
RUN_FIMO = TRUE
ANALYSIS = TRUE


# Save paths
data_save_path = paste0(input_dir, '/SV/fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')


# --- JASPAR 2024 motif table ---
jaspar_info_df = read.csv(paste0(input_dir, '/jaspar2024/jaspar_info.csv'), 
							stringsAsFactors = FALSE)
selected_df = read.csv(paste0(input_dir, '/jaspar2024/selected_motifs.csv'), 
						stringsAsFactors = FALSE)


# --- Make FASTA file ---
fasta_file = paste0(data_save_path, '/hg19_plus_fusion.fasta')
if (MAKE_FASTA) {
    cat('Generating whole genome FASTA...')
    hg19_seq = BSgenome::getSeq(BSgenome.Hsapiens.UCSC.hg19::Hsapiens)
    # Select major chromosomes without mitochondria
    permitted_chrs = paste0('chr', c(1:22, 'X', 'Y'))
    hg19_seq = hg19_seq[permitted_chrs]
	fusion_seq = read_fasta(paste0(input_dir, '/SV/obs_rand_fusion_seq/all_fusion_seq.fasta'))
    # Combine and save fasta
	hg19_fusion_seq = c(hg19_seq, fusion_seq)
    write_fasta(hg19_fusion_seq, names(hg19_fusion_seq), fasta_file)
    cat('Done\n')
}


# --- Run FIMO ---
verbosity = 1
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
                        verbosity = verbosity)
        cat('Done\n')
    }
}


# --- Load and aggregate selected FIMO results ---
if (ANALYSIS) {
    folder_list = list.files(fimo1_folder, pattern = 'AR-|FOXA1-|HOXB13-', full.names = TRUE)
    fimo_df = data.frame()
    for (folder in folder_list) {
        motif_id = basename(folder)
        this_df = read.table(paste0(folder, '/fimo.tsv'), sep = '\t', header = TRUE)
        fimo_df = rbind(fimo_df, this_df)
    }
    cat('Total FIMO hits = ', nrow(fimo_df), '\n')   


    # --- Fusion seq hits ---
    # Fusion hits needs to be processed first, it will later be filtered out from genome hits
    fusion_df = fimo_df[grepl('PPCG', fimo_df$sequence_name), ]
    fusion_df$dataset_name = sapply(strsplit(fusion_df$sequence_name, '_'), function(x) x[1])
    # Filter out motifs that do not actually overlap the fusion point
    dist_threshold = 15
    fusion_df$is_fusion = ((fusion_df$start < dist_threshold) & 
                            (fusion_df$stop > dist_threshold + 1))
    fusion_df = fusion_df[fusion_df$is_fusion, ]
    # Save
    saveRDS(fusion_df, paste0(data_save_path, '/fusion_fimo_df.rds'))


    # --- Collapse multiple hits per SV ---
    fusion_df$hit_pos_str = paste0(fusion_df$motif_id, '_', fusion_df$start, '_', fusion_df$stop)
    fusion_df$SV_id = gsub('^obs_|^iter[0-9]+_', '', fusion_df$sequence_name)
    fusion_df$SV_id = gsub('_[0-9]+$', '', fusion_df$SV_id)
    sv_fusion_df = reshape2::dcast(fusion_df, dataset_name + SV_id + motif_alt_id ~ ., 
                                    value.var = 'hit_pos_str', 
                                    fun.aggregate = function(x) paste(unique(x), collapse = ';'))
    saveRDS(sv_fusion_df, paste0(data_save_path, '/fusion_fimo_df_by_SV2.rds'))


    # --- Genome hits ---
    fimo_df = fimo_df[!grepl('PPCG', fimo_df$sequence_name), ]
    # Make GRanges
    fimo_df$chr = fimo_df$sequence_name
    fimo_df$end = fimo_df$stop
    fimo_gr = mut_df2gr(fimo_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
    # Save
    saveRDS(fimo_df, paste0(data_save_path, '/wg_fimo_df.rds'))
    saveRDS(fimo_gr, paste0(data_save_path, '/wg_fimo_gr.rds'))    
}


