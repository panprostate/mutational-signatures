#' Functions and packages
library(GenomicRanges)
library(IRanges)
library(Biostrings)
library(BSgenome.Hsapiens.UCSC.hg19)
library(GenomicRanges)


# Data folder
input_dir = paste0('TARBS_RT/data')


#' Covert variant dataframe to GRanges
#' Args: df as dataframe from txt variant format
#' Args: no_seq as boolean option to include ref/alt allele in gr object
#' Args: add_col as boolean option to add extra info columns to gr object
#' Args: use_ref as boolean option to use reference genome when making gr object
#' Returns GRanges object
mut_df2gr <- function(df, no_seq = FALSE, add_col = FALSE, use_ref = FALSE, 
                        use_strand = FALSE, ref_genome = 'hg19') {
    df$start = as.integer(df$start) 
    df$end = as.integer(df$end) 
    if (use_ref) {
        ref_seq = list(
            hg19 = BSgenome.Hsapiens.UCSC.hg19::Hsapiens,
            hg38 = BSgenome.Hsapiens.UCSC.hg38::Hsapiens
        )
        gr = GRanges(seqnames = df$chr, ranges = IRanges(df$start, df$end), 
                        seqinfo = GenomeInfoDb::seqinfo(ref_seq[[ref_genome]]))
    } else {
        gr = GRanges(seqnames = df$chr, ranges = IRanges(df$start, df$end))
    }
    if (use_strand) {
        strand(gr) = df$strand
    }
    # Option to include ref and alt alleles
    if (!no_seq) {
        mcols(gr) = data.frame(ref = df$ref, alt = df$alt)
    }
    # Option to include info columns
    if (add_col) {
        if (use_strand) {
            add_df = subset(df, select = -c(chr, start, end, strand))
        } else {
            add_df = subset(df, select = -c(chr, start, end))
        }
        mcols(gr) = add_df        
    }
    return(gr)
}

#' Covert variant GRanges to dataframe
#' *Complement of mutdf2gr()
#' Args: GRanges object with ref and alt mcol
#' Args: no_seq as boolean option to include ref/alt allele in dataframe
#' Args: add_col as boolean option to add extra info columns to dataframe
#' Returns dataframe as in txt variant format
mut_gr2df <- function(gr, no_seq = FALSE, add_col = FALSE) {
    df = data.frame(chr = as.character(seqnames(gr)), 
                    start = as.character(start(gr)), 
                    end = as.character(end(gr)))
    # Option to include ref and alt alleles
    if (!no_seq) {
        df$ref = as.character(gr$ref)
        df$alt = as.character(gr$alt)
    }
    # Option to include info columns
    if (add_col) {
        if (!no_seq) {
            add_df = subset(data.frame(mcols(gr)), select = -c(ref, alt))
        } else {
            add_df = data.frame(mcols(gr))
        }
        df = cbind(df, add_df)
    }
    return(df)
}


#' Initialize progress bar from the 'progress' package
progress_bar_init <- function(n, msg = NULL) {
    if(!('progress' %in% (.packages()))) library('progress')
    bar_format = '[:bar] :current/:total(:percent) [:elapsed|:eta]'
    if (!is.null(msg)) bar_format = paste0(msg, ':', bar_format)
    pb = progress_bar$new(format = bar_format, total = n, 
                            clear = FALSE, width = 100)
	return(pb)
}


#'
rm2_site_flank <- function(site_df, window_size, merge_overlap = TRUE
                            # , site_add_col = TRUE
                            ) {
    # RM2 format window size
    site_df$sites_mid = floor((site_df$start + site_df$end) / 2)
    site_df$rm2_start = site_df$sites_mid - window_size 
    site_df$rm2_end = site_df$sites_mid + window_size - 1
    site_df$flank_start = site_df$sites_mid - window_size * 3
    site_df$flank_end = site_df$sites_mid + window_size * 3 - 1
    # sites
    site_gr = GRanges(
        seqnames = site_df$chr, 
        ranges = IRanges(site_df$rm2_start, site_df$rm2_end), 
        seqinfo = GenomeInfoDb::seqinfo(BSgenome.Hsapiens.UCSC.hg19::Hsapiens)
    )
    # Option to include info columns
    # if (site_add_col) {
    #     add_df = subset(site_df, select = -c(chr, start, end))
    #     mcols(site_gr) = add_df        
    # }
    # remove sites from sites + flank to get only flank
    # flank_gr = GenomicRanges::setdiff(site_flank_gr, site_gr)
    flank_gr = c(GenomicRanges::shift(site_gr, -window_size * 2), 
                    GenomicRanges::shift(site_gr, window_size * 2))
    flank_gr$id = paste0(flank_gr$id, '_flank')
    if (merge_overlap) {
        # unique all sites to avoid counting muts multiple times, merge consecutive regions
        site_gr = GenomicRanges::reduce(site_gr)
        flank_gr = GenomicRanges::reduce(flank_gr)
        # site_flank_gr = GenomicRanges::reduce(site_flank_gr)
    }
    # *** Above are copied from RM2 workflow, do not change ***
    # whole_genome = GRanges(GenomeInfoDb::seqinfo(BSgenome.Hsapiens.UCSC.hg19::Hsapiens))
    # other_regions = GenomicRanges::setdiff(whole_genome, site_flank_gr)
    # other_regions = GenomicRanges::setdiff(whole_genome, site_gr)
    # other_regions = GenomicRanges::setdiff(other_regions, flank_gr)
    # return(list(site = site_gr, flank = flank_gr, other = other_regions))
    return(list(site = site_gr, flank = flank_gr))
}


#' Get hg19 reference sequence 
get_hg19_seq <- function(gr, return.DNAStringSet = FALSE) {
    if (return.DNAStringSet) {
        return(BSgenome::getSeq(BSgenome.Hsapiens.UCSC.hg19::Hsapiens, gr))
    } else {
        return(as.character(BSgenome::getSeq(BSgenome.Hsapiens.UCSC.hg19::Hsapiens, gr)))
    }
}


#' Accepts seq as a DNAStringSet object with multiple sequences
seq_CpG_proportion <- function(seq, return_counts = FALSE) {
    dinuc_freq = data.frame(dinucleotideFrequency(seq, as.prob = !return_counts))
    dinuc_freq$total = rowSums(dinuc_freq)
    dinuc_freq$CpG_freq = dinuc_freq$CG + dinuc_freq$GC
    dinuc_freq = within(dinuc_freq, CpG_freq[total == 0] <- NA) # For marking 'NNNNNN' sequences at chromosome ends
    return(dinuc_freq$CpG_freq)
}


mut_index <- function(mut_df, id_col = 'patient', no_end = FALSE, sep_char = '_') {
    output_vec = paste(mut_df$chr, mut_df$start, sep = sep_char)
    if (!no_end) {
        if (!('end' %in% names(mut_df))) {
            stop(paste0('mut_index: End column is not provided'))
        }
        output_vec = paste(output_vec, mut_df$end, sep = sep_char)
    }
    output_vec = paste(output_vec, mut_df$ref, mut_df$alt, sep = sep_char)
    if (!(is.null(id_col))) {
        # Check id_col valid
        if (!(id_col %in% names(mut_df))) {
            stop(paste0('mut_index: Column ', id_col, ' not in mut_df'))
        }
        output_vec = paste(output_vec, mut_df[[id_col]], sep = sep_char)
    }
    return(output_vec)
}


#' Get frequency of sigprofiler 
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
        trinuc_list = signature_mut_type_list('SBS_trinuc_only')
        # Find complements
        trinuc_df = data.frame(trinuc_fraction)
        trinuc_df$raw_trinuc = rownames(trinuc_df)
        trinuc_df$is_SBS_trinuc = (trinuc_df$raw_trinuc %in% trinuc_list)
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


#' Convert sigprofiler trinuc format to RM2 format
trinuc_format <- function(input_str, no_alt = FALSE) {
    alt = substr(input_str, 5, 5)
    ref = gsub('>[ATCG]\\]', '', input_str)
    ref = gsub('\\[', '', ref)
    if (no_alt) {
        return(ref)
    } else {
        return(paste(ref, alt, sep = '_'))
    }
}


#' Save a vector of strings as a text file 
#' Args: x as vector of strings
#' Args: file_path as full path of file 
#' No return
save_txt <- function(x, file_path) {
    f = file(file_path)
    writeLines(x, f)
    close(f) 
}

#' Read a text file as a vector of strings
#' Args: Full path of file 
#' Args: gz as option to input gzipped file
#' Returns vector of string, each element is a line in file
read_txt <- function(file_path, gz = FALSE) {
    if (gz) fh = gzfile(file_path)
    else fh = file(file_path)
    line_ls = readLines(fh)
    close(fh)
    return(line_ls)
}
