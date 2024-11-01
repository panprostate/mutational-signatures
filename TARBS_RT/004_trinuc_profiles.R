#' Comparing trinucleotide frequencies between regions (Supp Fig 14)
source('TARBS_RT/000_TARBS_RT_utils.R')

trinuc_list = read.table(paste0(input_dir, '/sample_matrix_SBS.txt'), header = TRUE)$MutationType

#' Get sequence trinucleotide frequency 
get_trinuc_frequency <- function(seq, complement = FALSE, return_counts = FALSE) {
    if (typeof(seq) == 'character') {
        seq = DNAStringSet(seq)
    }
    trinuc_count = trinucleotideFrequency(seq)
    trinuc_count = colSums(trinuc_count)
    # Calculate fraction
    if (return_counts) {
        trinuc_fraction = trinuc_count
    } else {
        trinuc_fraction = trinuc_count / sum(trinuc_count)
    }
    if (complement) {
        no_alt_trinuc_list = trinuc_format(trinuc_list, no_alt = TRUE)
        # Find complements
        trinuc_df = data.frame(trinuc_fraction)
        trinuc_df$raw_trinuc = rownames(trinuc_df)
        trinuc_df$is_SBS_trinuc = (trinuc_df$raw_trinuc %in% no_alt_trinuc_list)
        trinuc_df$SBS_trinuc = mapply(function(x, y) ifelse(x, y, as.character(reverseComplement(DNAStringSet(y)))), 
                                        trinuc_df$is_SBS_trinuc, trinuc_df$raw_trinuc)
        # Sum complementary probabilities
        trinuc_df = reshape2::dcast(trinuc_df, SBS_trinuc ~ ., value.var = 'trinuc_fraction', fun.aggregate = sum)
        rownames(trinuc_df) = trinuc_df$SBS_trinuc
        # Format
        trinuc_fraction = as.numeric(trinuc_df[[2]])
        names(trinuc_fraction) = rownames(trinuc_df)
    }
    return(trinuc_fraction)
}


# --- Regional sequence trinucleotide (Supp Fig 14) ---
# Setup dataframe
bkg_df = data.frame(
    MutationType = trinuc_list, 
    trinuc = sapply(trinuc_list, function(x) unlist(strsplit(trinuc_format(x), '_'))[1])
)
# Trinucleotide frequency of each region
gr_list = readRDS(paste0(input_dir, '/tarbs_gr_list.rds'))
for (region_name in names(gr_list)) {
    reg_gr = gr_list[[region_name]]
    reg_seq = get_hg19_seq(reg_gr + 1, return.DNAStringSet = TRUE) # Need to add 1 to consider edge cases
    reg_trinuc = get_trinuc_frequency(reg_seq, complement = TRUE)
    bkg_df[[region_name]] = reg_trinuc[match(bkg_df$trinuc, names(reg_trinuc))]
}
# hg19 trinuc frequency
hg19_seq = BSgenome::getSeq(BSgenome.Hsapiens.UCSC.hg19::Hsapiens)
# Exclude mitochondria
hg19_seq = hg19_seq[paste0('chr', c(1:22, 'X', 'Y'))]
hg19_trinuc = get_trinuc_frequency(hg19_seq, complement = TRUE)
bkg_df[['hg19']] = hg19_trinuc[match(bkg_df$trinuc, names(hg19_trinuc))]


# --- Trinucleotide cosine similarity (Supp Fig 14) ---
trinuc_df = bkg_df[!duplicated(bkg_df$trinuc), -1]
rownames(trinuc_df) = trinuc_df$trinuc
cos_df = data.frame()
for (i in 2:length(trinuc_df)) {
    for (j in 2:length(trinuc_df)) {
        cos_df = rbind(
            cos_df, 
            data.frame(x = names(trinuc_df)[i], y = names(trinuc_df)[j], 
                        cos = lsa::cosine(trinuc_df[, i], trinuc_df[, j]))
        )
    }
}

