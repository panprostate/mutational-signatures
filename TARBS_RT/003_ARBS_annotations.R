#' TARBS overlapping FOXA1/HOXB13 co-binding, open chromatin site and enhancer sites (Supp Fig 7b-d, 11a)
source('TARBS_RT/000_TARBS_RT_utils.R')


#' Find sites that matches cloest to query by a given parameter
match_sites <- function(subject_gr, query_gr, match_param, randomize_subject = FALSE) {
    if (randomize_subject) {
        # randomize subject GRanges
        subject_gr = subject_gr[sample(length(subject_gr))]
    }
    # initialize
    n_query = length(query_gr)
    matched_idx = integer(n_query)
    available_idx = seq_along(subject_gr)
    # compute matching values
    query_vals = mcols(query_gr)[[match_param]]
    subject_vals = mcols(subject_gr)[[match_param]]
    # progress bar
    pb = progress_bar_init(n_query, msg = 'Finding matched sites')
    for (i in seq_len(n_query)) {
        diffs = abs(subject_vals - query_vals[i])
        # ignore already matched
        diffs[-available_idx] = NA
        # find best match
        idx = which.min(diffs)
        matched_idx[i] = idx
        available_idx = setdiff(available_idx, idx)
        pb$tick()
    }
    pb$terminate()
    # return matched subject GRanges in same order as query_gr
    return(subject_gr[matched_idx])
}


# --- Load sites ---
# Normal tissue AR binding sites
narbs_df = read.table(paste0(input_dir, '/sites/NARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(narbs_df) = c('chr', 'start', 'end')
narbs_df$id = paste0('NARBS_', 1:nrow(narbs_df))
narbs_gr = mut_df2gr(narbs_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
# Tumor AR binding sites
tarbs_df = read.table(paste0(input_dir, '/sites/TARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(tarbs_df) = c('chr', 'start', 'end')
tarbs_df$id = paste0('TARBS_', 1:nrow(tarbs_df))
tarbs_gr = mut_df2gr(tarbs_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
# FOXA1 
foxa1_df = read.table(paste0(input_dir, '/sites/GSM1716762_Tumor_FOXA1_peaks.bed'), 
                        sep = '\t', header = FALSE, stringsAsFactors = FALSE)
names(foxa1_df)[1:3] = c('chr', 'start', 'end')
foxa1_gr = mut_df2gr(foxa1_df, no_seq = TRUE, use_ref = TRUE)
# HOXB13 
hoxb13_df = read.table(paste0(input_dir, '/sites/GSM1716763_Tumor_HOXB13_peaks.bed'), 
                        sep = '\t', header = FALSE, stringsAsFactors = FALSE)
names(hoxb13_df)[1:3] = c('chr', 'start', 'end')
hoxb13_gr = mut_df2gr(hoxb13_df, no_seq = TRUE, use_ref = TRUE)
# Open chromatin (Prostate)
open_chrom_df = read.table(paste0(input_dir, '/sites/TCGA_ATAC_PRAD_full_info.txt'), 
                            sep = '\t', header = FALSE, stringsAsFactors = FALSE)
# names(open_chrom_df)[1:3] = c('chr', 'start', 'end')
names(open_chrom_df) = c('chr', 'start', 'end', 'width', 'strand', 'id', 
                            'score', 'annotation', 'percentGC', 'percentAT')
open_chrom_gr = mut_df2gr(open_chrom_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)


# --- FOXA1/HOXB13 Cobinding annotations (Supp Fig 11a) ---
annot_list = list(
    FOXA1 = foxa1_gr,
    HOXB13 = hoxb13_gr,
    Open_chrom = open_chrom_gr
)
for (annot_name in names(annot_list)) {
    annot_gr = annot_list[[annot_name]]
    cobind_gr = subsetByOverlaps(tarbs_gr, annot_gr)
    mcols(tarbs_gr)[[annot_name]] = FALSE
    mcols(tarbs_gr)[[annot_name]][tarbs_gr$id %in% cobind_gr$id] = TRUE
}


# --- Open chromatin with AR binding (Supp Fig 7c) ---
tarbs_overlap_gr = subsetByOverlaps(open_chrom_gr, tarbs_gr)
mcols(open_chrom_gr)$TARBS = (open_chrom_gr$id %in% tarbs_overlap_gr$id)
narbs_overlap_gr = subsetByOverlaps(open_chrom_gr, narbs_gr)
mcols(open_chrom_gr)$NARBS = (open_chrom_gr$id %in% narbs_overlap_gr$id)
# ATAC sites with matching scores
ATAC_not_TARBS_matched_gr = match_sites(open_chrom_gr[!open_chrom_gr$TARBS], 
                                        open_chrom_gr[open_chrom_gr$TARBS], 
                                        match_param = 'score', 
                                        randomize_subject = TRUE)
ATAC_not_NARBS_matched_gr = match_sites(open_chrom_gr[!open_chrom_gr$NARBS], 
                                        open_chrom_gr[open_chrom_gr$NARBS], 
                                        match_param = 'score', 
                                        randomize_subject = TRUE)


# --- Downsample TARBS to match NARBS by ATAC scores (Supp Fig 7b) ---
# TARBS ATAC scores 
pb = progress_bar_init(length(tarbs_gr), msg = paste0('TARBS ATAC score annotation'))
tarbs_gr$atac_score = 0
for (i in 1:length((tarbs_gr))) {
    atac_overlap_gr = subsetByOverlaps(open_chrom_gr, tarbs_gr[i])
    if (length(atac_overlap_gr) > 0) {
        tarbs_gr$atac_score[i] = max(atac_overlap_gr$score) 
    }
    pb$tick()
}
pb$terminate()
# NARBS ATAC scores
pb = progress_bar_init(length(narbs_gr), msg = paste0('NARBS ATAC score annotation'))
narbs_gr$atac_score = 0
for (i in 1:length((narbs_gr))) {
    atac_overlap_gr = subsetByOverlaps(open_chrom_gr, narbs_gr[i])
    if (length(atac_overlap_gr) > 0) {
        narbs_gr$atac_score[i] = max(atac_overlap_gr$score)   
    }
    pb$tick()
}
pb$terminate()
# TARBS downsampled to match NARBS with ATAC scores
tarbs_matched_narbs_atac_gr = match_sites(tarbs_gr, narbs_gr, 
                                        match_param = 'atac_score')


# --- Enhancers with AR binding (Supp Fig 7d) ---
# Load chromHMM sites
chmm_df = read.table(paste0(input_dir, '/ChromHMM.bed'), 
                        header = TRUE, stringsAsFactors = FALSE)
chmm_df$chmm_id = paste0('chmm_', 1:nrow(chmm_df))
# chromHMM coordinates are 0-based, so needed to be converted to 1-based
chmm_df$start = chmm_df$start + 1
chmm_df$end = chmm_df$end + 1
# Group promoter/enhancer states
chmm_df$chmm_group = as.character(chmm_df$name)
chmm_df$chmm_group[grepl('enhancer', chmm_df$name)] = 'Enhancer'
chmm_df$chmm_group[grepl('promoter', chmm_df$name)] = 'Promoter'
chmm_gr = mut_df2gr(chmm_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
# Enhancers with TARBS
enh_gr = chmm_gr[chmm_gr$chmm_group == 'Enhancer']
tarbs_overlap_gr = subsetByOverlaps(enh_gr, tarbs_gr)
mcols(enh_gr)$TARBS = (enh_gr$chmm_id %in% tarbs_overlap_gr$chmm_id)
# Downsample non-TARBS enhancers
random_not_tarbs_enh_gr = enh_gr[!enh_gr$TARBS]
random_not_tarbs_enh_gr = random_not_tarbs_enh_gr[sample(length(random_not_tarbs_enh_gr), 
                                                            sum(enh_gr$TARBS))]


# --- Save TARBS/NARBS subsets ---
save_list = list(
    # Only FOXA1 co-binding
    TARBS_FOXA1 = tarbs_gr[tarbs_gr$FOXA1],
    neg_TARBS_FOXA1 = tarbs_gr[!tarbs_gr$FOXA1],
    # Only HOXB13 co-binding
    TARBS_HOXB13 = tarbs_gr[tarbs_gr$HOXB13], 
    neg_TARBS_HOXB13 = tarbs_gr[!tarbs_gr$HOXB13],
    # Both FOXA1 and HOXB13 co-binding
    TARBS_FOXA1_HOXB13 = tarbs_gr[tarbs_gr$FOXA1 & tarbs_gr$HOXB13],
    neg_TARBS_FOXA1_HOXB13 = tarbs_gr[!(tarbs_gr$FOXA1 & tarbs_gr$HOXB13)], 
    # TARBS downsampled
    TARBS_match_NARBS_ATAC = tarbs_matched_narbs_atac_gr, 
    # Open chromatin with/without AR binding
    ATAC_TARBS = open_chrom_gr[open_chrom_gr$TARBS],
    neg_ATAC_TARBS_matched_score = ATAC_not_TARBS_matched_gr, 
    ATAC_NARBS = open_chrom_gr[open_chrom_gr$NARBS],
    neg_ATAC_NARBS_matched_score = ATAC_not_NARBS_matched_gr, 
    # Enhancers with/without AR binding
    enh_TARBS = enh_gr[enh_gr$TARBS],
    neg_enh_TARBS_random = random_not_tarbs_enh_gr
)
for (subset_name in names(save_list)) {
        write.table(save_list[[subset_name]], 
                    paste0(input_dir, '/sites/', subset_name, '.bed'), 
                    sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
}

