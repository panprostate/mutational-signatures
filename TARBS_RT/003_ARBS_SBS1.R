#' SBS1 mutation rate and DNA methylation in ARBS (Fig 3e,f) 
source('TARBS_RT/000_TARBS_RT_utils.R')
library(RM2)

# --- Load mutations ---
all_muts_df = readRDS(paste0(input_dir, '/mutations/all_muts_df.rds'))


# --- ARBS coordinates ---
# Normal tissue AR binding sites
narbs_df = read.table(paste0(input_dir, '/sites/NARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(narbs_df) = c('chr', 'start', 'end')
# Tumor AR binding sites
tarbs_df = read.table(paste0(input_dir, '/sites/TARBS.bed'), sep = '\t', header = FALSE, quote = '', 
                        stringsAsFactors = FALSE)
names(tarbs_df) = c('chr', 'start', 'end')
narbs_gr = rm2_site_flank(narbs_df, window_size = 200)
names(narbs_gr) = paste0('narbs_', names(narbs_gr))
tarbs_gr = rm2_site_flank(tarbs_df, window_size = 200)
names(tarbs_gr) = paste0('tarbs_', names(tarbs_gr))
gr_list = c(narbs_gr, tarbs_gr)
saveRDS(gr_list, paste0(input_dir, '/tarbs_gr_list.rds'))


# --- Label mutation regions ---
all_muts_df$mut_index = mut_index(all_muts_df, id_col = NULL)
# Convert to GRanges
all_muts_gr = mut_df2gr(all_muts_df, add_col = TRUE, use_ref = TRUE)
all_muts_df$region = ''
for (region_name in names(gr_list)) {
    this_gr = gr_list[[region_name]]
    overlap_muts = subsetByOverlaps(all_muts_gr, this_gr)
    all_muts_df$region[all_muts_df$mut_index %in% unique(subsetByOverlaps(all_muts_gr, this_gr)$mut_index)] = region_name
}
# Save mutations with ARBS info
saveRDS(all_muts_df, paste0(input_dir, '/mutations/all_muts_df_region.rds'))


# --- CpG dinucleotides in each region ---
cg_sums = c()
for (region_name in names(gr_list)) {
    reg_gr = gr_list[[region_name]]
    reg_seq = get_hg19_seq(reg_gr, return.DNAStringSet = TRUE) 
    reg_dinuc = seq_CpG_proportion(reg_seq, return_counts = TRUE)
    cg_sums[[region_name]] = sum(reg_dinuc)
}
# hg19 CpG counts
hg19_seq = BSgenome::getSeq(BSgenome.Hsapiens.UCSC.hg19::Hsapiens)
hg19_seq = hg19_seq[paste0('chr', c(1:22, 'X', 'Y'))] # Exclude mitochondria
hg19_CpG_dinuc = sum(seq_CpG_proportion(hg19_seq, return_counts = TRUE))
hg19_total = sum(width(hg19_seq) - 1)
cg_sums[['genome']] = hg19_CpG_dinuc


# --- SBS1 mutation rate per CpG position (Fig 3e) ---
sbs1_df = all_muts_df[all_muts_df$Top_Signature == 'SBS1', ]
sbs1_counts = dplyr::count(sbs1_df, region)
sbs1_counts$region[1] = 'genome'
sbs1_counts$cg_num = cg_sums[sbs1_counts$region]
sbs1_counts$sbs1_rate = sbs1_counts$n / sbs1_counts$cg_num * 1000


# --- Pairwise poisson test for SBS1 mutation rate between regions (Fig 3e) ---
pairwise_poisson_test <- function(x, y, cg_num_x, cg_num_y) {
    test_result <- poisson.test(x = c(x, y), T = c(cg_num_x, cg_num_y), alternative = 'two.sided')
    return(test_result$p.value)
}
pair_pois <- matrix(NA, nrow = nrow(sbs1_counts), ncol = nrow(sbs1_counts))
for (i in 1:nrow(sbs1_counts)) {
    for (j in 1:nrow(sbs1_counts)) {
        if (i != j) {
            pair_pois[i, j] <- pairwise_poisson_test(
                x = sbs1_counts$n[i],
                y = sbs1_counts$n[j],
                cg_num_x = sbs1_counts$cg_num[i],
                cg_num_y = sbs1_counts$cg_num[j]
            )
        }
    }
}
pair_pois = data.frame(pair_pois)
names(pair_pois) <- sbs1_counts$region
rownames(pair_pois) <- sbs1_counts$region


# --- ONT methylation data on NARBS/TARBS (Fig 3f) ---
narbs_meth_df = read.csv(paste0(input_dir, '/methylation/NARBS_ONT_methylation.csv'))
narbs_means = colMeans(narbs_meth_df[grepl('PPCG', names(narbs_meth_df))], na.rm = TRUE)
tarbs_meth_df = read.csv(paste0(input_dir, '/methylation/TARBS_ONT_methylation.csv'))
tarbs_means = colMeans(tarbs_meth_df[grepl('PPCG', names(tarbs_meth_df))], na.rm = TRUE)
#
p_val = wilcox.test(narbs_means, tarbs_means, paired = TRUE, alternative = 'two.sided')$p.value
cat(paste0('TARBS:NARBS FC = ', mean(narbs_means / tarbs_means), ', Wilxoxon p = ', p_val, '\n'))

