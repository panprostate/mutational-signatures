#' Fusion sequences produced by SVs
source('TARBS_RT/000_TARBS_RT_utils.R')


dist_threshold = 15 # Motif len: AR=15, FOXA1=11-12, HOXB13=10-14
rand_dir = paste0(input_dir, '/SV/randomized_SVs')
data_save_path = paste0(input_dir, '/SV/obs_rand_fusion_seq')


dataset_list = c('obs', paste0('iter', 1:100))


for (dataset in dataset_list) {
    cat(paste0('Processing ', dataset, '...'))
    if (dataset == 'obs') {
        csv_df = read.table(paste0(input_dir, '/SV/PPCG_unique_primaries_complex_sv_w_CT_20231001.TARBS_hg19.txt'), 
                            header = TRUE, sep = '\t', stringsAsFactors = FALSE)
        csv_df = csv_df[c('chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 
                            'id', 'pairs', 'strand1', 'strand2', 'svtype', 'svmethod', 
                            'scna', 'samples')]
        csv_df = csv_df[!duplicated(csv_df), ]
    } else {
        csv_df = readRDS(paste0(rand_dir, '/rand_SV_', dataset, '_randomized_SVs.rds'))
    }
    csv_df$id = paste0(dataset, '_', csv_df$id)

    # Generate breakpoints Grange objects 
    brkpt1_df = csv_df[c('chrom1', 'start1', 'end1', 'id')]
    names(brkpt1_df)[1:3] = c('chr', 'start', 'end')
    brkpt1_df$uid = paste0(brkpt1_df$id, '_brkpt1')
    # 
    brkpt2_df = csv_df[c('chrom2', 'start2', 'end2', 'id')]
    names(brkpt2_df)[1:3] = c('chr', 'start', 'end')
    brkpt2_df$uid = paste0(brkpt2_df$id, '_brkpt2')
    #
    brkpt_df = rbind(brkpt1_df, brkpt2_df)
    brkpt_gr = mut_df2gr(brkpt_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)

    # --- Get breakpoint flanks ---
    upstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = TRUE), 1)
    downstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = FALSE), -1)
    upstream_gr$uid = paste0(upstream_gr$uid, '_upstream')
    downstream_gr$uid = paste0(downstream_gr$uid, '_downstream')
    brkpt_flank_gr = c(upstream_gr, downstream_gr)

    # --- Get breakpoint flank sequences ---
    brkpt_flank_gr$sequence = get_hg19_seq(brkpt_flank_gr)
    # 
    csv_df$brkpt1_upstream_seq = brkpt_flank_gr$sequence[match(paste0(csv_df$id, '_brkpt1_upstream'), brkpt_flank_gr$uid)]
    csv_df$brkpt1_downstream_seq = brkpt_flank_gr$sequence[match(paste0(csv_df$id, '_brkpt1_downstream'), brkpt_flank_gr$uid)]
    csv_df$brkpt2_upstream_seq = brkpt_flank_gr$sequence[match(paste0(csv_df$id, '_brkpt2_upstream'), brkpt_flank_gr$uid)]
    csv_df$brkpt2_downstream_seq = brkpt_flank_gr$sequence[match(paste0(csv_df$id, '_brkpt2_downstream'), brkpt_flank_gr$uid)]
    # Reverse complement
    csv_df$brkpt1_downstream_seq = as.character(reverseComplement(DNAStringSet(csv_df$brkpt1_downstream_seq)))
    csv_df$brkpt2_upstream_seq = as.character(reverseComplement(DNAStringSet(csv_df$brkpt2_upstream_seq)))
    # Get the correct left and right sequences based on strand
    csv_df$left_seq = ifelse(csv_df$strand1 == '+', csv_df$brkpt1_upstream_seq, 
                                csv_df$brkpt1_downstream_seq)
    csv_df$right_seq = ifelse(csv_df$strand2 == '+', csv_df$brkpt2_upstream_seq, 
                                csv_df$brkpt2_downstream_seq)
    # Make fusion sequence
    csv_df$fusion_seq = paste0(csv_df$left_seq, csv_df$right_seq)
    # Save fasta file
    fasta_file = paste0(data_save_path, '/', dataset, '_fusion_seq.fasta')
    fusion_seq = csv_df$fusion_seq
    names(fusion_seq) = csv_df$id
    write_fasta(fusion_seq, names(fusion_seq), fasta_file)
    cat('Done\n')
}


# Check if all FASTA files exist
fasta_file_list = paste0(data_save_path, '/', dataset_list, '_fusion_seq.fasta')
cat('All FASTA file exist = ', all(file.exists(fasta_file_list)), '\n')


# --- Combine all fusion sequences into one FASTA file ---
all_fusion_seq = c()
pb = progress_bar_init(length(fasta_file_list), 'Combining FASTA files')
for (fasta_file in fasta_file_list) {
  	this_fusion_seq = read_fasta(fasta_file)
    all_fusion_seq = c(all_fusion_seq, this_fusion_seq)
    pb$tick()
}
pb$terminate()
write_fasta(all_fusion_seq, names(all_fusion_seq), 
            paste0(data_save_path, '/all_fusion_seq.fasta'))


