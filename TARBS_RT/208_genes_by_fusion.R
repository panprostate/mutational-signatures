#' Annotate genes near SV of interest
source('TARBS_RT/000_TARBS_RT_utils.R')


data_save_path = paste0(input_dir, '/SV/fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')
rand_dir = paste0(input_dir, '/SV/randomized_SVs')


# --- Load data ---
# Load SV coordinates
csv_df = read.table(paste0(input_dir, '/SV/PPCG_unique_primaries_complex_sv_w_CT_20231001.TARBS_hg19.txt'), 
                    header = TRUE, sep = '\t', stringsAsFactors = FALSE)
csv_df = csv_df[c('chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 
                    'id', 'pairs', 'strand1', 'strand2', 'svtype', 'svmethod', 
                    'scna', 'samples')]
csv_df = csv_df[!duplicated(csv_df), ]
# Load SVs of interest
svoi_df = read.table(paste0(input_dir, '/SV/obs_SVs_of_interest.tsv'), 
                      sep = '\t', header = TRUE)
svoi_df$id = svoi_df$SV_id
for (col_name in c('chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2')) {
    svoi_df[[col_name]] = csv_df[match(svoi_df$SV_id, csv_df$id), col_name]
}
svoi_df$group = 'SV'
# Load fusion junctions of interest
fusion_df = read.table(paste0(input_dir, '/SV/fusion_junction_of_interest.tsv'), 
                      sep = '\t', header = TRUE)
fusion_df$group = 'fusion'


# --- Compute left and right flanking regions of SVs ---
col_list = c('id', 'group', 'chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 'strand1', 'strand2')
combined_df = rbind(svoi_df[col_list], fusion_df[col_list])
combined_df$left_gr_id = paste0(combined_df$id, '_brkpt1', ifelse(combined_df$strand1 == '+', '_upstream', '_downstream'))
combined_df$right_gr_id = paste0(combined_df$id, '_brkpt2', ifelse(combined_df$strand1 == '+', '_upstream', '_downstream'))
#
dist_threshold = 20 * 10^3
brkpt_gr = readRDS(paste0(input_dir, '/SV/fimo/cSV_brkpt_gr.rds'))
brkpt_gr = brkpt_gr[brkpt_gr$id %in% c(combined_df$id)]
brkpt_gr$brkpt = ifelse(grepl('_brkpt1$', brkpt_gr$uid), 'brkpt1', 'brkpt2')
brkpt_gr$brkpt_id = paste0(brkpt_gr$id, '_', brkpt_gr$brkpt)
#
upstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = TRUE), 1)
upstream_gr$side = 'upstream'
downstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = FALSE), -1)
downstream_gr$side = 'downstream'
#
brkpt_side_gr = c(upstream_gr, downstream_gr)
brkpt_side_gr$side_id = paste0(brkpt_side_gr$id, '_', brkpt_side_gr$brkpt, '_', brkpt_side_gr$side)
#
left_gr = brkpt_side_gr[match(combined_df$left_gr_id, brkpt_side_gr$side_id)]
right_gr = brkpt_side_gr[match(combined_df$right_gr_id, brkpt_side_gr$side_id)]


# --- Load gene annotations ---
cat('Loading genome annotations...')
gene_gr = get_annotations(src = 'grch37')
gene_gr = gene_gr[gene_gr$type == 'gene'] # Select main transcript
mcols(gene_gr)[, 'gene_name'] = gsub('^gene-', '', gene_gr$site)
cat('Done\n')


# --- Genes overlapping left and right flanking regions ---
left_match = findOverlaps(left_gr, gene_gr)
right_match = findOverlaps(right_gr, gene_gr)
#
left_match_list = data.frame(
    sv_id = left_gr$id[queryHits(left_match)],
    side = 'left',
    gene_name = gene_gr$gene_name[subjectHits(left_match)],
    stringsAsFactors = FALSE
)
#
right_match_list = data.frame(
    sv_id = right_gr$id[queryHits(right_match)],
    side = 'right', 
    gene_name = gene_gr$gene_name[subjectHits(right_match)],
    stringsAsFactors = FALSE
)
all_match_list = rbind(left_match_list, right_match_list)


# --- Annotate PPCG driver genes ---
driver_file = paste0(input_dir, '/PPCG_driver_list.txt')
driver_df = read.table(driver_file, quote = '', sep = '\t', header = TRUE)
all_match_list$is_prostate_cancer_gene = (all_match_list$gene_name %in% driver_df$symbol)


# --- Calculate gene - breakpoint distance ---
# Get gene ranges for matched genes
gene_match_idx = match(all_match_list$gene_name, gene_gr$gene_name)
matched_gene_gr = gene_gr[gene_match_idx]
# Get breakpoint ranges for each SV
all_match_list$brkpt_id = paste0(all_match_list$sv_id, '_', ifelse(all_match_list$side == 'left', 'brkpt1', 'brkpt2'))
sv_brkpt_gr = brkpt_gr[match(all_match_list$brkpt_id, brkpt_gr$brkpt_id)]
# Calculate distance
all_match_list$distance_to_brkpt = distance(matched_gene_gr, sv_brkpt_gr)
