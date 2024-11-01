#' Mutation rate associations between replication timing and mutational process clusters (Supp Fig 30)
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)
library(reshape2)
library(dplyr)
library(ggplot2)

plots_path = paste0(input_dir, '/plots')

# Create a GRanges object for the hg19 genome
get_hg19_gr <- function() {
    # Get the seqinfo for hg19
    seqinfo_hg19 <- seqinfo(BSgenome.Hsapiens.UCSC.hg19)
    genome_gr <- GRanges(seqnames = seqnames(seqinfo_hg19),
                        ranges = IRanges(start = rep(1, length(seqinfo_hg19)),
                                        end = seqlengths(seqinfo_hg19)),
                        seqinfo = seqinfo_hg19)
    # Selected main chromosomes only
    chr_list = paste0('chr', c(1:22, 'X', 'Y')) 
    genome_gr = genome_gr[as.character(seqnames(genome_gr)) %in% chr_list]
    return(genome_gr)
}

# Min-max scaling
min_max_scale <- function(x, min_val = 0, max_val = 1, x_min = NULL, x_max = NULL) {
	if (is.null(x_min)) {
		x_min <- min(x, na.rm = TRUE)
	}
	if (is.null(x_max)) {
		x_max <- max(x, na.rm = TRUE)
	}
	scaled_x <- (x - x_min) / (x_max - x_min) * (max_val - min_val) + min_val
	return(scaled_x)
}

#' Group items by a quantitative column
#' @param df Data frame
#' @param group_by Column to group by
#' @param grp_num Number of groups
#' @return Data frame with new column of group labels 
grp_by_col <- function(df, group_by, grp_num) {	
	df = df[order(df[[group_by]]), ]
	col_name = paste0(group_by, '_',  grp_num, '_grps') 
	df[[col_name]] = paste0('grp_', as.numeric(cut(seq(1, nrow(df)), grp_num)))
	return(df)
}


# --- Sample labels ---
samp_rt_counts = readRDS(paste0(input_dir, '/replication_timing/samp_rt_counts.rds'))
# Group samples into 4 quartiles by late/early mutation rate
samp_rt_counts$genome.late_early = samp_rt_counts$genome.late / samp_rt_counts$genome.early
samp_rt_counts = grp_by_col(samp_rt_counts, 'genome.late_early', 4)
samp_rt_counts$genome.late_early_4_grps = gsub('^grp_', 'RT_Q', samp_rt_counts$genome.late_early_4_grps)
# Add formatted cluster_id 
feat_df = read.csv(paste0(input_dir, '/sample_cluster_id.csv'))
samp_rt_counts = dplyr::left_join(samp_rt_counts[, -2], feat_df[, c('WGS_AssayID', 'cluster_id')], by = c('Sample_ID' = 'WGS_AssayID'))
# Add mutational process assignment labels
assignment_labels = read.csv(paste0(input_dir, '/assignment_labels.csv'))
samp_rt_counts = dplyr::left_join(samp_rt_counts, assignment_labels, by = 'Sample_ID')
samp_rt_counts = within(samp_rt_counts, assignment_id[is.na(assignment_id)] <- cluster_id[is.na(assignment_id)])


# --- Load annotated mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df_region_RT.rds'))
all_muts_df = dplyr::left_join(all_muts_df, samp_rt_counts[c('Sample_ID', 'genome.late_early_4_grps', 'assignment_id')], 
                            by = 'Sample_ID')
# Convert to GRanges
all_muts_gr = mut_df2gr(all_muts_df, add_col = FALSE, use_ref = TRUE)
cat(' Done\n')


# --- Load repli-seq data ---
rt_df = read.table(paste0(input_dir, '/replication_timing/GSE98730_LNCaP_WA.bed'), sep = '\t')
names(rt_df) = c('chr', 'start', 'end', 'WA_score')
rt_df = within(rt_df, end <- end -1) # Make regions non-overlapping
rt_df$width = rt_df$end - rt_df$start + 1
#
rt_df = within(rt_df, rt_bin_index <- paste(chr, start, end, sep = '_'))
# Covnert to GRanges
rt_gr = mut_df2gr(rt_df, no_seq = TRUE, add_col = TRUE, use_ref = FALSE)


# --- Label mutations with RT window index ---
overlaps = findOverlaps(all_muts_gr, rt_gr)
all_muts_df$rt_bin_index = NA
all_muts_df$rt_bin_index[queryHits(overlaps)] = rt_gr$rt_bin_index[subjectHits(overlaps)]
all_muts_df = all_muts_df[!is.na(all_muts_df$rt_bin_index), ]


# --- Calculate mutation rate in each RT window ---
# Sample size in each group
samp_count = rbind(
	data.frame(table(samp_rt_counts$assignment_id)), 
	data.frame(table(samp_rt_counts$genome.late_early_4_grps))
)
#
cluster_bin_count = count(all_muts_df, rt_bin_index, assignment_id)
cluster_bin_count$samp_size = samp_count$Freq[match(cluster_bin_count$assignment_id, samp_count$Var1)]
cluster_bin_count$adj_n = cluster_bin_count$n / cluster_bin_count$samp_size
#
rtq_bin_count = count(all_muts_df, rt_bin_index, genome.late_early_4_grps)
rtq_bin_count$samp_size = samp_count$Freq[match(rtq_bin_count$genome.late_early_4_grps, samp_count$Var1)]
rtq_bin_count$adj_n = rtq_bin_count$n / rtq_bin_count$samp_size
#
cluster_count_cast = reshape2::dcast(cluster_bin_count, rt_bin_index ~ assignment_id, value.var = 'adj_n', fill = 0)
rtq_count_cast = reshape2::dcast(rtq_bin_count, rt_bin_index ~ genome.late_early_4_grps, value.var = 'adj_n', fill = 0)
# Number of muts per RT window
count_df = rt_df
count_df = dplyr::left_join(count_df, cluster_count_cast, by = 'rt_bin_index')
count_df = dplyr::left_join(count_df, rtq_count_cast, by = 'rt_bin_index')
count_df[is.na(count_df)] = 0
count_cols = grep('NoCIN|[Cc]luster|Mixed|Q', names(count_df), value = TRUE)


# --- Generate genome bins ---
bin_size = 10^5
hg19_gr = get_hg19_gr()
bin_df = data.frame()
for (i in 1:length(hg19_gr)) {
	chr_name = as.character(seqnames(hg19_gr[i]))
	chr_len = width(hg19_gr[i])
	#
	coord_series = 1:floor(chr_len / bin_size) * bin_size
	bin_start = c(1, coord_series)
	bin_end = c(coord_series - 1, chr_len)
	#
	bin_df = rbind(
		bin_df, 
		data.frame(chr = chr_name, start = as.integer(bin_start), end = as.integer(bin_end))
	)
}
bin_df$bin_index = paste(bin_df$chr, bin_df$start, bin_df$end, sep = '_')
bin_gr = mut_df2gr(bin_df, no_seq = TRUE, add_col = TRUE, use_ref = FALSE)
# Propagate genome bin IDs to mutation rate dataframe
overlap_bins = findOverlaps(rt_gr, bin_gr)
rt_df$bin_index = NA
rt_df$bin_index[queryHits(overlap_bins)] = bin_gr$bin_index[subjectHits(overlap_bins)]
count_df$bin_index = rt_df$bin_index[match(count_df$rt_bin_index, rt_df$rt_bin_index)]


# --- Remove bins with insufficient RT data ---
# Number of RT bins in each large bin
bin_df$num_rt_bins = dplyr::left_join(bin_df, count(rt_df, bin_index), by = 'bin_index')$n
# Remove bins with no rt data
bin_df = bin_df[!is.na(bin_df$num_rt_bins), ]
valid_rt_threshold = 50
cat(paste0('Number of large bins with <', valid_rt_threshold, ' valid RT windows = ', 
			sum(bin_df$num_rt_bins < valid_rt_threshold), '\n'))
bin_df = bin_df[bin_df$num_rt_bins >= valid_rt_threshold, ]
# Calculate average RT score in each genome bin
bin_df$total_width = tapply(rt_df$width, rt_df$bin_index, sum)[bin_df$bin_index]
bin_df$mean_WA_score = tapply(rt_df$WA_score, rt_df$bin_index, mean)[bin_df$bin_index]
for (col_name in c('total_width', 'mean_WA_score')) {
	bin_df[[col_name]] = as.numeric(bin_df[[col_name]])
}


# --- Number of mutations in each large bin ---
# Mutation frequency adjusted by seq length and sample size
for (col_name in count_cols) {
	bin_df[[col_name]] = tapply(count_df[[col_name]], count_df$bin_index, sum)[bin_df$bin_index] / bin_df$total_width * bin_size
	bin_df[[col_name]] = as.numeric(bin_df[[col_name]])
}
# Coordinate of genome bins
bin_df$chr = factor(bin_df$chr, levels = gtools::mixedsort(unique(bin_df$chr)))
bin_df$bin_mid_point = (bin_df$start + bin_df$end) / 2
bin_df$bin_mid_point_mb = bin_df$bin_mid_point / 10^6
# Scale RT score to 0-1
bin_df$scaled_WA_score = min_max_scale(bin_df$mean_WA_score, min_val = 1, max_val = 0)


# --- Mutation rate in genomic windows grouped by replication timing (Supp Fig 30a,b) ---
grp_num = 10
plot_df1 = bin_df
plot_df1 = grp_by_col(plot_df1, group_by = 'scaled_WA_score', grp_num = grp_num)
#
grp_width = data.frame(tapply(plot_df1$total_width, 
						plot_df1[[paste0('scaled_WA_score_', grp_num, '_grps')]], sum))
grp_width$rt_grp = rownames(grp_width)
names(grp_width)[1] = 'total_width'
grp_width$total_width = grp_width$total_width / 10^6
#
plot_df2 = data.frame()
for (col_name in count_cols) {
	this_df = data.frame(tapply(plot_df1[[col_name]], 
							plot_df1[[paste0('scaled_WA_score_', grp_num, '_grps')]], sum))
	this_df$rt_grp = rownames(this_df)
	this_df$group = col_name
	names(this_df)[1] = 'mut_freq'
	this_df$total_width_mb = grp_width$total_width[match(this_df$rt_grp, grp_width$rt_grp)]
	plot_df2 = rbind(plot_df2, this_df)
}
plot_df2$rt_grp_num = as.integer(gsub('grp_', '', plot_df2$rt_grp))
plot_df2$rt_grp = factor(plot_df2$rt_grp, levels = gtools::mixedsort(unique(plot_df2$rt_grp)))
plot_df2$mut_freq_mb = plot_df2$mut_freq / plot_df2$total_width_mb


# --- Composite plot of RT quartile mutation rates and replication timing (Supp Fig 30c) ---
# Plot params
chr_name = 'chr2'
mut_rate_smooth = 10
chr_plot_width = 14
RT_color = 'steelblue'
use_linetype = 1
use_alpha = 0.7
# Load centromere coordinates 
library(rCGH)
data(hg19)
cent_df = hg19
cent_df$chrom = paste0('chr', cent_df$chrom)
cent_start = cent_df$centromerStart[cent_df$chr == chr_name] / 10^6
cent_end = cent_df$centromerEnd[cent_df$chr == chr_name] / 10^6
# Smooth mutation rate by averaging across neighboring bins
this_plot_df = bin_df
this_plot_df = this_plot_df[this_plot_df$chr == chr_name, ]
for (col_name in grep('RT', count_cols, value = TRUE)) {
	this_plot_df[[paste0(col_name, '_smoothed_mut')]] = zoo::rollapply(this_plot_df[[col_name]], width = mut_rate_smooth, 
																		FUN = mean, fill = NA, align = 'center')
	this_plot_df[[paste0(col_name, '_scaled_smoothed_mut')]] = min_max_scale(this_plot_df[[paste0(col_name, '_smoothed_mut')]], 
																				min_val = 0, max_val = 1, x_min = 0)
}
# Set centromere regions to NA
centromere_rm_buffer = 0.3
this_plot_df = within(this_plot_df, in_cent_var <- (bin_mid_point_mb > cent_start - centromere_rm_buffer) & (bin_mid_point_mb < cent_end + centromere_rm_buffer))
cat(paste0(chr_name, ' - Bins masked by centromere region = ', sum(this_plot_df$in_cent_var), '\n'))
this_plot_df = within(this_plot_df, scaled_WA_score[in_cent_var] <- NA)
this_plot_df = within(this_plot_df, RT_Q1_scaled_smoothed_mut[in_cent_var] <- NA)
this_plot_df = within(this_plot_df, RT_Q2_scaled_smoothed_mut[in_cent_var] <- NA)
this_plot_df = within(this_plot_df, RT_Q3_scaled_smoothed_mut[in_cent_var] <- NA)
this_plot_df = within(this_plot_df, RT_Q4_scaled_smoothed_mut[in_cent_var] <- NA)
# Make composite line plot
p = ggplot(this_plot_df, aes(x = bin_mid_point_mb)) + 
	theme_bw() +
	geom_line(aes(y = scaled_WA_score, color = 'Replication timing')) + 
	geom_line(aes(y = RT_Q1_scaled_smoothed_mut, color = 'RT_Q1 mut rate'), linetype = use_linetype, alpha = use_alpha) + 
	geom_line(aes(y = RT_Q2_scaled_smoothed_mut, color = 'RT_Q2 mut rate'), linetype = use_linetype, alpha = use_alpha) + 
	geom_line(aes(y = RT_Q3_scaled_smoothed_mut, color = 'RT_Q3 mut rate'), linetype = use_linetype, alpha = use_alpha) + 
	geom_line(aes(y = RT_Q4_scaled_smoothed_mut, color = 'RT_Q4 mut rate'), linetype = use_linetype, alpha = use_alpha) + 
	scale_color_manual(name = NULL, values = c('Replication timing' = RT_color, 
												'RT_Q1 mut rate' = 'darkred', 
												'RT_Q2 mut rate' = 'red', 
												'RT_Q3 mut rate' = 'orange', 
												'RT_Q4 mut rate' = 'yellow')) + 
	scale_x_continuous(limits = c(min(this_plot_df$bin_mid_point_mb), max(this_plot_df$bin_mid_point_mb)), 
						expand = c(0, 0)) +
	labs(title = chr_name, x = paste0(chr_name, ' coordinate (Mb)'), 
			y = 'Mutation rate (scaled)\nRT (early <---> late)') + 
	theme(plot.title = element_text(size = 13)) + 
	theme()
ggsave(paste0(plots_path, '/RT_mut_rate_example.svg'), 
		plot = p + labs(title = NULL) + theme(legend.position = 'bottom'), 
		width = 12, height = 3)


# --- KS test for pairwise similarity (Supp Fig 30d) ---
plot_df3 = bin_df
# Scale mutation rates to probability distributions
for (col_name in count_cols) {
	plot_df3[[paste0(col_name, '_scaled')]] = plot_df3[[col_name]] / sum(plot_df3[[col_name]], na.rm = TRUE)
}
# KS test
ks_df = data.frame()
for (i in 1:(length(count_cols) - 1)) {
	for (j in (i + 1):length(count_cols)) {
		col1 = paste0(count_cols[i], '_scaled')
		col2 = paste0(count_cols[j], '_scaled')
		ks_res = ks.test(plot_df3[[col1]], plot_df3[[col2]])
		ks_df = rbind(ks_df, data.frame(col1 = col1, col2 = col2, 
										D = ks_res$statistic, p = ks_res$p.value
										))
	}
}
