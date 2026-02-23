#' Process TCGA simulated mutations
source('TARBS_RT/000_TARBS_RT_utils.R')


# --- Load simulation maf file ---
maf_file = paste0(input_dir, 
				'/TCGA/TCGA_sigprofiler_simulator/output/simulations/TCGA_prostate_simulation_simulations_GRCh37_ID_DBS_96/1.maf') 
maf_df = read.table(maf_file, header = TRUE, sep = '\t', quote = '', 
                        comment.char = '#', stringsAsFactors = FALSE)
maf_df = maf_df[maf_df$Variant_Type != 'DBS', ]  # Filter out DBS variants
maf_df$samp_id = gsub('_[0-9]+$', '', maf_df$Tumor_Sample_Barcode)
# Format muts
col_list = c('Chrom', 'Start_position', 'End_position',  'Reference_Allele', 
                'Tumor_Seq_Allele2', 'Variant_Type', 'samp_id', 'matGenClass')
mut_df = maf_df[, col_list]
names(mut_df)[1:5] = c('chr', 'start', 'end', 'ref', 'alt')
names(mut_df)[7] = 'samp_id'
mut_df$chr = paste0('chr', mut_df$chr)
mut_df$mut_id = mut_index(mut_df, id_col = 'samp_id', no_end = TRUE)
# Make GRanges object
mut_gr = mut_df2gr(mut_df, add_col = TRUE, use_ref = TRUE)


# --- Assign replication timing labels to mutations ---
rt_gr_list = readRDS(paste0(input_dir, '/repli_seq_gr_list.rds'))
mut_df$rt_label = ''
for (rt_label in c('early', 'mid', 'late')) {
    this_rt_gr = rt_gr_list[[rt_label]]
    this_mut_gr = subsetByOverlaps(mut_gr, this_rt_gr)
    mut_df$rt_label[mut_df$mut_id %in% unique(this_mut_gr$mut_id)] = rt_label
}


# --- Save simulated muts with RT labels ---
saveRDS(mut_df, paste0(input_dir, '/TCGA/hg19_TCGA_simulated_mut_df.rds'))
