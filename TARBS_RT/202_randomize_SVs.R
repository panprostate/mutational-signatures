#' Randomize SV breakpoint coordinates for background comparison
#' This script takes complex SVs and randomizes their breakpoint coordinates
#' while keeping the same chromosome numbers
source('TARBS_RT/000_TARBS_RT_utils.R')
library(BSgenome.Hsapiens.UCSC.hg19)


# Parameters
n_iterations = 100
dist_threshold = 200


# Create output directory
rand_dir = paste0(input_dir, '/SV/randomized_SVs')

# --- Load original complex SVs ---
csv_df = read.table(paste0(input_dir, '/SV/PPCG_unique_primaries_complex_sv_w_CT_20231001.TARBS_hg19.txt'), 
                    header = TRUE, sep = '\t', stringsAsFactors = FALSE)
csv_df = csv_df[c('chrom1', 'start1', 'end1', 'chrom2', 
                  'start2', 'end2', 'id', 'pairs', 
                  'strand1', 'strand2', 'svtype', 'svmethod', 
                  'scna', 'samples')]
csv_df = csv_df[!duplicated(csv_df), ]


# --- Get chromosome information for randomization boundaries---
get_hg19_chr_info <- function() {
    seqinfo_hg19 <- seqinfo(BSgenome.Hsapiens.UCSC.hg19)
    genome_gr <- GRanges(seqnames = seqnames(seqinfo_hg19),
                        ranges = IRanges(start = rep(1, length(seqinfo_hg19)),
                                        end = seqlengths(seqinfo_hg19)),
                        seqinfo = seqinfo_hg19)
    # Select main chromosomes only (exclude random/unplaced)
    chr_list = paste0('chr', c(1:22, 'X', 'Y'))
    genome_gr = genome_gr[seqnames(genome_gr) %in% chr_list]
    return(genome_gr)
}

# Pre-compute chromosome information
cat('Loading chromosome information...\n')
hg19_gr = get_hg19_chr_info()
chr_lengths = width(hg19_gr)
names(chr_lengths) = as.character(seqnames(hg19_gr))


# --- Function to randomize SV breakpoints ---
randomize_sv_breakpoints <- function(csv_df, iter_id, chr_lengths, buffer = 1000) {
    cat(paste0('Randomizing iteration ', iter_id, '...\n'))
    
    # Create randomized dataframe
    rand_df = csv_df
        
    # Vectorized randomization for breakpoint 1
    chr1_lengths = chr_lengths[rand_df$chrom1]
    valid_chr1 = !is.na(chr1_lengths)
    rand_df$start1[valid_chr1] = sapply(chr1_lengths[valid_chr1], function(len) {
        sample(buffer:(len - buffer), 1)
    })
    rand_df$end1[valid_chr1] = rand_df$start1[valid_chr1] + 1
    
    # Vectorized randomization for breakpoint 2
    chr2_lengths = chr_lengths[rand_df$chrom2]
    valid_chr2 = !is.na(chr2_lengths)
    rand_df$start2[valid_chr2] = sapply(chr2_lengths[valid_chr2], function(len) {
        sample(buffer:(len - buffer), 1)
    })
    rand_df$end2[valid_chr2] = rand_df$start2[valid_chr2] + 1
    
    return(rand_df)
}


# --- Function to generate randomized SVs ---
generate_randomized_svs <- function(rand_df, iter_id) {
    # Generate unique identifier for iteration
    iter_case_name = paste0('rand_SV_iter', iter_id)
    
    # Generate Grange objects for randomized breakpoints
    brkpt1_df = rand_df[c('chrom1', 'start1', 'end1', 'id')]
    names(brkpt1_df)[1:3] = c('chr', 'start', 'end')
    brkpt1_df$uid = paste0(brkpt1_df$id, '_brkpt1')
    #
    brkpt2_df = rand_df[c('chrom2', 'start2', 'end2', 'id')]
    names(brkpt2_df)[1:3] = c('chr', 'start', 'end')
    brkpt2_df$uid = paste0(brkpt2_df$id, '_brkpt2')
    #
    brkpt_df = rbind(brkpt1_df, brkpt2_df)
    brkpt_gr = mut_df2gr(brkpt_df, no_seq = TRUE, add_col = TRUE, use_ref = TRUE)
    
    # Get breakpoint flanks
    upstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = TRUE), 1)
    downstream_gr = shift(flank(brkpt_gr, width = dist_threshold, start = FALSE), -1)
    upstream_gr$uid = paste0(upstream_gr$uid, '_upstream')
    downstream_gr$uid = paste0(downstream_gr$uid, '_downstream')
    brkpt_flank_gr = c(upstream_gr, downstream_gr)
    
    # Save results
    saveRDS(rand_df, paste0(rand_dir, '/', iter_case_name, '_randomized_SVs.rds'))
    saveRDS(brkpt_flank_gr, paste0(rand_dir, '/', iter_case_name, '_brkpt_flank_gr.rds'))
    
    return(list(rand_df = rand_df, brkpt_flank_gr = brkpt_flank_gr))
}


# --- Run randomization iterations ---
for (iter in 1:n_iterations) {
    # Randomize SV coordinates
    rand_df = randomize_sv_breakpoints(csv_df, iter, chr_lengths)
    
    # Process and save randomized SVs
    objs = generate_randomized_svs(rand_df, iter)
    
    cat(paste0('Completed iteration ', iter, '/', n_iterations, '\n'))
}

