#' Annotate SigProfilerSimulator generate mutations with signatures and replication timing
source('TARBS_RT/000_TARBS_RT_utils.R')


# --- Load Signature Probability Matrices ---
# SBS signatures
prob_mat = read.table(
    paste0(input_dir, '/signature/SBS96_12_Signatures/Decompose_Solution/Activities/Decomposed_MutationType_Probabilities.txt'), 
    header = TRUE, 
    sep = '\t'
)
# Sample Id formatting
prob_mat$samp_id = sapply(prob_mat$Sample.Names, function(x) strsplit(x, '_vs_')[[1]][1])
# Most likely signature for each sample-mut type
prob_mat$max_prob_sig = '' 
prob_mat$max_prob_sig = apply(
    prob_mat[, grep('SBS', names(prob_mat), value = TRUE)], 1, 
    function(x) names(prob_mat)[which.max(x) + 2]
)
# ID signatures
indel_prob_mat = read.table(
    paste0(input_dir, '/signature/COSMIC_ID83_Decomposed_Solution/Activities/De_Novo_MutationType_Probabilities.txt'), 
    header = TRUE, 
    sep = '\t'
)
# Sample Id formatting
indel_prob_mat$samp_id = gsub('_indels_Tier_1', '', indel_prob_mat$Sample.Names)
# Most likely signature for each sample-mut type
indel_prob_mat$max_prob_sig = '' 
indel_prob_mat$max_prob_sig = apply(
    indel_prob_mat[, grep('ID', names(indel_prob_mat), value = TRUE)], 1, 
    function(x) names(indel_prob_mat)[which.max(x) + 2]
)


# --- Load simulation maf file ---
sim_dir = paste0(input_dir, 
                    '/sigprofiler_simulator/simulator/output/simulations/PPCG_WG_simulation_simulations_GRCh37_ID_DBS_96')
maf_df = read.table(paste0(sim_dir, '/1.maf'), header = TRUE, sep = '\t', quote = '', 
                        comment.char = '#', stringsAsFactors = FALSE)
maf_df = maf_df[maf_df$Variant_Type != 'DBS', ] # Filter out DBS variants
maf_df$samp_id = gsub('_[0-9]+$', '', maf_df$Tumor_Sample_Barcode)


# --- Format SNV mutation types ---
trinuc_list = unique(prob_mat$MutationType)
snv_df = maf_df[maf_df$Variant_Type == 'SNP', ]
snv_df$matGenClass_midnuc = sapply(snv_df$matGenClass, function(x)  substr(x, 2, 2))
# Check that sigprofiler derived mid nuc is consistent with ref
cat(paste0('sigprofiler derived mid nuc is consistent with ref = ', 
            all(snv_df$Reference_Allele == snv_df$matGenClass_midnuc)), '\n')
# Plain trinuc classes
snv_df$formatted_class = mapply(
    function(x, y) paste0(substr(x, 1, 1), '[', substr(x, 2, 2), '>', y, ']', substr(x, 3, 3)), 
    snv_df$matGenClass, 
    snv_df$Tumor_Seq_Allele2
)
# Make reverse complement components
snv_df$comp_matGenClass = as.character(reverseComplement(DNAStringSet(snv_df$matGenClass)))
snv_df$comp_Tumor_Seq_Allele2 = as.character(reverseComplement(DNAStringSet(snv_df$Tumor_Seq_Allele2)))
# Correct trinuc classes that need reverse complement
snv_df$is_SBS_trinuc = (snv_df$formatted_class %in% trinuc_list)
snv_df$real_matGenClass = with(snv_df, ifelse(is_SBS_trinuc, matGenClass, comp_matGenClass))
snv_df$real_Tumor_Seq_Allele2 = with(snv_df, ifelse(is_SBS_trinuc, Tumor_Seq_Allele2, comp_Tumor_Seq_Allele2))
snv_df$mut_type = mapply(
    function(x, y) paste0(substr(x, 1, 1), '[', substr(x, 2, 2), '>', y, ']', substr(x, 3, 3)), 
    snv_df$real_matGenClass, 
    snv_df$real_Tumor_Seq_Allele2
)
# Check that all complemented trinuc classes are valid
cat(paste0('all complemented trinuc classes are valid = ', 
            all(snv_df$mut_type %in% trinuc_list)), '\n')


# --- Match signatures by SNV trinuc class ---
snv_df$match_str = paste0(snv_df$samp_id, '-', snv_df$mut_type)
prob_mat$match_str = paste0(prob_mat$samp_id, '-', prob_mat$MutationType)
snv_df$max_prob_sig = prob_mat$max_prob_sig[match(snv_df$match_str, prob_mat$match_str)]


# --- Format ID mutation types and match signatures ---
indel_df = maf_df[maf_df$Variant_Type == 'ID', ]
indel_df$mut_type = indel_df$matGenClass
indel_df$match_str = paste0(indel_df$samp_id, '-', indel_df$mut_type)
indel_prob_mat$match_str = paste0(indel_prob_mat$samp_id, '-', indel_prob_mat$MutationType)
indel_df$max_prob_sig = indel_prob_mat$max_prob_sig[match(indel_df$match_str, indel_prob_mat$match_str)]


# --- Format mutations ---
col_list = c('Chrom', 'Start_position', 'End_position',  'Reference_Allele', 
                'Tumor_Seq_Allele2', 'Variant_Type', 'samp_id', 'mut_type', 'max_prob_sig')
mut_df = rbind(snv_df[, col_list], indel_df[, col_list])
names(mut_df)[1:5] = c('chr', 'start', 'end', 'ref', 'alt')
mut_df$chr = paste0('chr', mut_df$chr)
mut_df$mut_id = mut_index(mut_df, id_col = 'samp_id', no_end = TRUE)
mut_gr = mut_df2gr(mut_df, add_col = TRUE, use_ref = TRUE)


# --- Add sample IMF labels ---
feat_df = read.csv(paste0(input_dir, '/sample_cluster_id.csv'))
mut_df$cluster_id = feat_df$cluster_id[match(mut_df$samp_id, feat_df$WGS_AssayID)]
mut_df$Sample_ID = mut_df$samp_id

# --- Add ARBS annotations ---
tarbs_gr_list = readRDS(paste0(input_dir, '/tarbs_gr_list.rds'))
# Label mutation regions 
mut_df$region = ''
for (region_name in names(tarbs_gr_list)) {
    this_gr = tarbs_gr_list[[region_name]]
    overlap_muts = subsetByOverlaps(mut_gr, this_gr)
    mut_df$region[mut_df$mut_id %in% unique(overlap_muts$mut_id)] = region_name
}


# --- Assign replication timing labels to mutations ---
# Load replication timing data
rt_gr_list = readRDS(paste0(input_dir, '/repli_seq_gr_list.rds'))
# Assign RT labels
mut_df$rt_label = ''
for (rt_label in c('early', 'mid', 'late')) {
    this_rt_gr = rt_gr_list[[rt_label]]
    this_mut_gr = subsetByOverlaps(mut_gr, this_rt_gr)
    mut_df$rt_label[mut_df$mut_id %in% unique(this_mut_gr$mut_id)] = rt_label
}


# --- Save annotated mutations ---
saveRDS(mut_df, paste0(input_dir, '/sigprofiler_simulator/annotated_muts/simulated_mut_df_region_RT.rds'))
