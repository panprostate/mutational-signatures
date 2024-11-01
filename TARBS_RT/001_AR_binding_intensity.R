#' AR binding sites analysis (Supp Fig 12e,f)
source('TARBS_RT/000_TARBS_RT_utils.R')
library(dplyr)

# Normal tissue AR binding sites
narbs_df = read.table(paste0(input_dir, '/sites/NARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(narbs_df) = c('chr', 'start', 'end')
narbs_gr = mut_df2gr(narbs_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
# Tumor AR binding sites
tarbs_df = read.table(paste0(input_dir, '/sites/TARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(tarbs_df) = c('chr', 'start', 'end')
tarbs_gr = mut_df2gr(tarbs_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)


# --- ChromHMM state of ARBS (Supp Fig 12e,f) --- 
# Load chromHMM sites
chmm_df = read.table(paste0(input_dir, '/combined_10_states_colour_final_mod.bed'), 
                        header = TRUE, stringsAsFactors = FALSE)
# chromHMM coordinates are 0-based, so needed to be converted to 1-based
chmm_df$start = chmm_df$start + 1
chmm_df$end = chmm_df$end + 1
# NARBS/TARBS overlap with ChromHMM states in basepairs
chmm_gr = mut_df2gr(chmm_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
state_list = unique(chmm_df$name)
base_df = data.frame()
for (state_name in state_list) {
    state_gr = chmm_gr[chmm_gr$name == state_name]
    overlap_narbs_bp = sum(width(intersect(narbs_gr, state_gr)))
    overlap_tarbs_bp = sum(width(intersect(tarbs_gr, state_gr)))
    base_df = rbind(base_df, data.frame(chmm = state_name, NARBS = overlap_narbs_bp, TARBS = overlap_tarbs_bp))
}
# Group promoters and enhancers
base_df$chmm_group = as.character(base_df$chmm)
base_df$chmm_group[grepl('enhancer', base_df$chmm_group)] = 'Enhancer'
base_df$chmm_group[grepl('promoter', base_df$chmm_group)] = 'Promoter'
base_df$chmm_group[grepl('Repressed', base_df$chmm_group)] = 'Repressed'
base_df$chmm_group[grepl('Heterochromatin', base_df$chmm_group)] = 'Heterochromatin'
base_df$chmm_group = factor(base_df$chmm_group, levels = c('Enhancer', 'Promoter', 'Repressed', 
                                                                'Heterochromatin', 'Mixed/NA'))
# Proportion of sequence in each group
base_df = reshape2::melt(base_df, id.vars = c('chmm', 'chmm_group'), 
                            variable.name = 'site_group', value.name = 'bp_overlap')
base_df = base_df %>%
    group_by(site_group) %>%
    mutate(prop_seq = bp_overlap / sum(bp_overlap)) %>%
    ungroup()


# --- TARBS/NARBS score ---
file_list = list.files(paste0(input_dir, '/GSE56288_chipseq'), pattern = 'DF', 
                        full.names = TRUE)
# Load Chipseq data from GSE56288
chip_df = data.frame()
for (file_path in file_list) {
    this_df = read.table(file_path, stringsAsFactors = FALSE)
    names(this_df)[1:5] = c('chr', 'start', 'end', 'site', 'score')
    this_df$sample = basename(file_path)
    chip_df = rbind(chip_df, this_df)
}
chip_df$sample = gsub('_peaks.bed.txt', '', chip_df$sample)
chip_df$sample_type = ifelse(grepl('tumor', chip_df$sample), 'tumor', 'normal')
# Merge overlapping sites
chip_gr = mut_df2gr(chip_df, no_seq = TRUE, use_ref = TRUE, add_col = TRUE)
chip_gr = GenomicRanges::reduce(chip_gr) 
# Calculate average binding score for each site
metrics_df = data.frame(peak_id = 1:length(chip_gr), n_overlap = 0, n_tumor = 0, n_normal = 0, 
                        mean_tumor_score = 0, mean_normal_score = 0)
pb = progress_bar_init(length(chip_gr), msg = 'Annotating merged sites')
for (i in 1:length(chip_gr)) {
    overlap_gr = subsetByOverlaps(chip_gr, chip_gr[i])
    tumor_num = sum(grepl('tumor', overlap_gr$sample))
    normal_num = sum(grepl('normal', overlap_gr$sample))
    mean_tumor_score = mean(overlap_gr$score[grepl('tumor', overlap_gr$sample)])
    mean_normal_score = mean(overlap_gr$score[grepl('normal', overlap_gr$sample)])
    metrics_df[i, ] = c(i, length(overlap_gr), tumor_num, normal_num, mean_tumor_score, mean_normal_score)
    pb$tick()
}
pb$terminate()


# --- Map average binding score to TARBS ---
tarbs_gr$peak_id = 1:length(tarbs_gr)
total_tumor_sample = length(unique(chip_df$sample[grepl('tumor', chip_df$sample)]))
total_normal_sample = length(unique(chip_df$sample[grepl('normal', chip_df$sample)]))
tarbs_metrics_df = data.frame(peak_id = 1:length(tarbs_gr), n_overlap = 0, 
                                n_tumor = 0, n_normal = 0, mean_tumor_score = 0, 
                                mean_normal_score = 0)
pb = progress_bar_init(length(tarbs_gr), msg = 'Annotating merged sites')
for (i in 1:length(tarbs_gr)) {
    overlap_gr = subsetByOverlaps(chip_gr, tarbs_gr[i])
    tumor_num = sum(grepl('tumor', unique(overlap_gr$sample)))
    normal_num = sum(grepl('normal', unique(overlap_gr$sample)))
    # Average multiple scores from the same sample and split normal and tumor scores by column
    if (length(overlap_gr) == 0) {
        score_df = data.frame(sample = c('tumor', 'normal'), score = c(0, 0))
    } else {
        score_df = reshape2::dcast(data.frame(mcols(overlap_gr)), sample ~ sample_type, value.var = 'score', 
                                    fun.aggregate = mean, fill = 0)
    }
    mean_tumor_score = sum(score_df$tumor, na.rm = TRUE) / total_tumor_sample
    mean_normal_score = sum(score_df$normal, na.rm = TRUE) / total_normal_sample
    tarbs_metrics_df[i, ] = c(i, length(overlap_gr), tumor_num, normal_num, mean_tumor_score, mean_normal_score)
    pb$tick()
}
pb$terminate()


# --- Split TARBS by binding score ---
tarbs_df = mut_gr2df(tarbs_gr, no_seq = TRUE, add_col = TRUE)
tarbs_df = dplyr::left_join(tarbs_df, tarbs_metrics_df, by = 'peak_id')
grp_num = 4
group_by = 'mean_tumor_score'
col_name = paste0(group_by, '_',  grp_num, '_grps') 
tarbs_df = tarbs_df[order(tarbs_df[[group_by]]), ]
tarbs_df[[col_name]] = paste0('grp_', as.numeric(cut(seq(1, nrow(tarbs_df)), 
                                grp_num)))
for (i in 1:grp_num) {
    grp_df = tarbs_df[tarbs_df[[col_name]] == paste0('grp_', i), ]    
    write.table(grp_df, paste0(input_dir, '/sites/TARBS_', col_name, i, '.bed'), 
                sep = '\t', quote = FALSE, row.names = FALSE, col.names = FALSE)
}
