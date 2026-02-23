#' Process TCGA mutations
source('TARBS_RT/000_TARBS_RT_utils.R')
library(liftOver)


#' Wrapper of vcf file reading with vcfR 
#' Returns a dataframe with the non-header, non-optional data
library(vcfR)
read_vcf <- function(file_name, get_info = FALSE) {
    vh = read.vcfR(file_name, verbose = FALSE)   
    if (get_info) {
        df = INFO2df(vh)
    } else {
        var_mat = getFIX(vh) # getFIX output is a matrix
        # correct for dimension issue for files with only 1 variant
        if (is.null(dim(var_mat))) {
            var_mat = array(var_mat, dim = c(1, length(var_mat)), dimnames = list(1, names(var_mat)))
        }
        df = data.frame(var_mat) 
    }
    return(df)
}


#' Deduce End position in rm2 input format from VCF annotation
#' Args: start_pos - POS field in VCF file as integer
#' Args: ref - REF field in VCF as factor or string
#' Args: alt - ALT field in VCF as factor or string
#' Returns the end position as integer
rm2_endpos <- function(start_pos, ref, alt) {
    ref_len = nchar(as.character(ref))
    alt_len = nchar(as.character(alt))
    if (ref_len == alt_len) { 
        # SNV/MNV
        end_pos = start_pos + ref_len - 1
    } else if (ref_len > alt_len) {
        # deletion
        end_pos = start_pos + ref_len - 1
    } else if (ref_len < alt_len) {
        # insertion
        end_pos = start_pos + ref_len
    } else {stop('Error getting end position')}
    return(end_pos)
}


#' Convert mutation dataframe to VCF format
make_vcf <- function(mut_df, save_path) {
    vcf_df = mut_df
    vcf_df$ID = 'vcf_ID_placeholder'
    vcf_df = vcf_df[c('chr', 'start', 'ID', 'ref', 'alt')]	
    names(vcf_df)[1:5] = c('#CHROM', 'POS', 'ID', 'REF', 'ALT')
    write.table(vcf_df, file = save_path, sep = '\t', quote = FALSE, 
                row.names = FALSE, col.names = TRUE)
}


vcf_dir = paste0(input_dir, '/TCGA/downloaded_muts')
mut_save_dir = paste0(input_dir, '/TCGA/TCGA_sigprofiler_simulator')


# --- Load mutations ---
file_list = list.files(vcf_dir, pattern = '.vcf.gz', full.names = T)
mut_df = data.frame()
pb = progress_bar_init(length(file_list), msg = 'Loading VCF files')
for (file_path in file_list) {
    this_mut_df = read_vcf(file_path)
    this_mut_df$samp_id = gsub('_all.vcf.gz$', '', basename(file_path))
    mut_df = rbind(mut_df, this_mut_df)
    pb$tick()
}
pb$terminate()
# Format filter info
mut_df$filter = sapply(
    mut_df$ID, 
    function(x) paste('mutect2'[grepl('mutect2', x)], 
                        'varscan2'[grepl('varscan2', x)], sep = ';')
)
# Use caller consensus mutations
mut_df = mut_df[mut_df$filter == 'mutect2;varscan2', ]
# Format mut_df
names(mut_df)[1:2] = c('chr', 'start')
names(mut_df)[4:5] = c('ref', 'alt')
# Deduce end positions
mut_df$start = as.integer(as.character(mut_df$start))
mut_df$end = 0 # set default
rm2_endpos_vectorized <- Vectorize(rm2_endpos) # Vectorized version of rm2_endpos()
mut_df$end = rm2_endpos_vectorized(mut_df$start, mut_df$ref, mut_df$alt)
cat(paste0('All end positions found = ', all(mut_df$end > 0), '\n'))
# Make GRanges object
mut_df$mut_id = mut_index(mut_df, id_col = 'samp_id', no_end = TRUE)
mut_gr = mut_df2gr(mut_df, add_col = TRUE, use_ref = TRUE, ref_genome = 'hg38')


# --- Liftover mutations to hg19 ---
hg38Tohg19_chain = import.chain(paste0(input_dir, '/TCGA/hg38ToHg19.over.chain'))
raw_hg19_mut_gr = unlist(liftOver(mut_gr, hg38Tohg19_chain))
raw_hg19_mut_df = mut_gr2df(raw_hg19_mut_gr, add_col = TRUE)
# Deduce end positions in hg19
raw_hg19_mut_df$start = as.integer(as.character(raw_hg19_mut_df$start))
raw_hg19_mut_df$hg19_end = 0 # set default
rm2_endpos_vectorized <- Vectorize(rm2_endpos) # Vectorized version of rm2_endpos()
raw_hg19_mut_df$hg19_end = rm2_endpos_vectorized(raw_hg19_mut_df$start, raw_hg19_mut_df$ref, raw_hg19_mut_df$alt)
cat('End pos deduced in hg19 == End pos deduced in hg38 lifted to hg19: ', 
    all(raw_hg19_mut_df$hg19_end == raw_hg19_mut_df$end), '\n')
# Format mut_df
hg19_mut_df = raw_hg19_mut_df
hg19_mut_df$end = hg19_mut_df$hg19_end
hg19_mut_gr = mut_df2gr(hg19_mut_df, add_col = TRUE, use_ref = TRUE, ref_genome = 'hg19')


# --- Overlap RT with mutations ---
rt_gr_list = readRDS(paste0(input_dir, '/repli_seq_gr_list.rds'))
hg19_mut_df$rt_label = ''
for (rt_label in c('early', 'mid', 'late')) {
    this_rt_gr = rt_gr_list[[rt_label]]
    this_mut_gr = subsetByOverlaps(hg19_mut_gr, this_rt_gr)
    hg19_mut_df$rt_label[hg19_mut_df$mut_id %in% unique(this_mut_gr$mut_id)] = rt_label
}


# --- Save observed muts with RT labels ---
saveRDS(hg19_mut_df, paste0(input_dir, '/TCGA/hg19_TCGA_observed_mut_df.rds'))


# --- Save hg19 mut vcf for Sigprofiler ---
hg19_vcf_dir = paste0(input_dir, '/TCGA/TCGA_sigprofiler_simulator')
dir.create(paste0(hg19_vcf_dir, '/input/'))
hg19_mut_df = data.frame(hg19_mut_df) # Need to remove data.table class from mut_df for make_vcf to work
samp_id_list = unique(hg19_mut_df$samp_id)
pb = progress_bar_init(length(samp_id_list), msg = 'Writing VCF files')
for (samp_id in samp_id_list) {
    this_mut_df = hg19_mut_df[hg19_mut_df$samp_id == samp_id, ]
    mut_file = paste0(hg19_vcf_dir, '/input/', samp_id, '.vcf')
    make_vcf(this_mut_df, mut_file)
    pb$tick()
}
pb$terminate()

