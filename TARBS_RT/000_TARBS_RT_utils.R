#' Functions and packages
library(GenomicRanges)
library(IRanges)
library(Biostrings)
library(BSgenome.Hsapiens.UCSC.hg19)
library(GenomicRanges)


# Data folder
input_dir = paste0('input_data/TARBS_RT/input_data')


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
rm2_site_flank <- function(site_df, window_size, merge_overlap = TRUE) {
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
    # flanking regoins
    flank_gr = c(GenomicRanges::shift(site_gr, -window_size * 2), 
                    GenomicRanges::shift(site_gr, window_size * 2))
    flank_gr$id = paste0(flank_gr$id, '_flank')
    if (merge_overlap) {
        # unique all sites to avoid counting muts multiple times, merge consecutive regions
        site_gr = GenomicRanges::reduce(site_gr)
        flank_gr = GenomicRanges::reduce(flank_gr)
    }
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


#' Function to read FASTA files into a named vector
read_fasta <- function(file_path) {   
    seq_set <- Biostrings::readDNAStringSet(file_path)
    sequences <- as.character(seq_set)
    names(sequences) <- names(seq_set)
    return(sequences)    
}


#' Write sequences to a FASTA file
write_fasta <- function(seq_vec, id_vec, file_path) {
	# Check number of sequences and identifiers equal
    if (length(seq_vec) != length(id_vec)) {
        stop("The length of seq_vec must be equal to the length of id_vec")
    }
	# Put together FASTA lines
    fasta_lines <- mapply(function(seq, id) {
        paste0(">", id, '\n', seq) # Second '\n' is added by writeLines in save_txt
    }, seq_vec, id_vec)
	# Write to file
    save_txt(fasta_lines, file_path)
}


#' Run FIMO on a fasta file - base wrapper of shell FIMO
#' @param fasta_file Input FASTA file path
#' @param motif_file Input motif file path. If NULL, use fimo.motif_file() function default.
#' @param output_dir A character string specifying the path to the output directory.
#' @param p_threshold Optionally override FIMO default p-value threshold. 
#' @param motif_name Optionally specify a single motif name to run on.
#' @param no_run Optionally do not run FIMO and only output the command string.
#' @return The function does not return a value but generates output files as specified by FIMO.
run_fimo_fasta <- function(fasta_file, motif_file = NULL,
                            output_dir = '', 
                            p_threshold = NULL, 
                            motif_name = NULL, 
                            max_stored_scores = NULL, 
                            verbosity = 1, no_run = FALSE) {
    unlink(output_dir, recursive = TRUE)
    # --oc allows overwriting if results folder already exists
    cmd_str = paste('fimo', '-oc', output_dir, '--verbosity', verbosity)
    if (!is.null(p_threshold)) { 
        cmd_str = paste(cmd_str, '--thresh', 
                        format(p_threshold, scientific = FALSE))
    }
    if (!is.null(motif_name)) {
        cmd_str = paste(cmd_str, '--motif', motif_name) 
    }
    if (!is.null(max_stored_scores)) {
        cmd_str = paste(cmd_str, '--max-stored-scores', 
                        format(max_stored_scores, scientific = FALSE))
    }
    if (is.null(motif_file)) {
        motif_file = fimo.motif_file(core_motif_only = TRUE) # Default motif catalog
    }
    cmd_str = paste(cmd_str, motif_file, fasta_file)
    # Optionally skip running command and output only command string
    res = ifelse(no_run, -1, system(cmd_str))
    return(list(cmd_str = cmd_str, sys.return = res))
}


#' Classify mutations into snv, mnv, indel and cnv
classify_mut <- function(ref_len, alt_len) {
    diff = alt_len - ref_len 
    if (diff == 0) {
        if (max(ref_len, alt_len) == 1) {
            return('snv')
        } else if (max(ref_len, alt_len) > 1) {
            return('mnv')
        } else {
            return('undefined')
        }
    } else if (diff > 0 && diff < 1000) {
        return('ins')
    } else if (diff < 0 && diff > -1000) {
        return('del')
    } else {return('cnv')}
}


#' Classify mutations into snv, mnv, indel and cnv
vectorized.classify_mut <- function(mut_df) {
	mut_df$ref_len = sapply(mut_df$ref, nchar)
	mut_df$alt_len = sapply(mut_df$alt, nchar)
	mut_df$mut_class = mapply(classify_mut, mut_df$ref_len, mut_df$alt_len)
	return(mut_df$mut_class)
}


#'
fimo_diff.motif_change <- function(motif_key, diff_df) {
	motif_df = diff_df[diff_df$motif_id == motif_key, ]
	# Categorize change
	if (nrow(motif_df) == 0) {
		output_str = 'None'
	} else {
		change_str = paste(sort(unique(motif_df$change)), collapse = '_')
		if (change_str == 'Conserved') {
			output_str = 'Conserved'
		} else if (change_str == 'Conserved_Gain') {
			output_str = 'Partial_Gain'
		} else if (change_str == 'Conserved_Lost') {
			output_str = 'Partial_Loss'
		} else if (change_str == 'Gain') {
			output_str = 'Gain'
		} else if (change_str == 'Lost') {
			output_str = 'Lost'
		} else if (grepl('Gain', change_str) && grepl('Lost', change_str)) {
			output_str = 'Mixed'
		} else {
			stop(paste0('fimo_diff.motif_change(): unrecognized change_str - ', change_str))
		}
	}
	return(output_str)
}


#' Format chromosomes for GRC annotations
grc.format_chr <- function(df) {
    # Chromosome format and selection
    df = df[grepl('^NC_[0]+', df$chr), ] # remove non-standard chromosomes
    df$chr = sapply(as.character(df$chr), 
                    function(x) gsub('^NC_[0]+', 'chr', unlist(strsplit(x, '\\.'))[1]))
    df = df[grepl('^chr[1-9]?[0-9]?$', df$chr), ] # select double-digit chromosomes
    df$chr = gsub('^chr23$', 'chrX', df$chr)
    df$chr = gsub('^chr24$', 'chrY', df$chr)
    return(df)
}


#' Get genome annotation as GRanges object
#' Args: src as string indicating source of annotation
#' Returns a GRange object
get_annotations <- function(src = 'gencode', df = FALSE) {
    if (src == 'grch37') {
        annot_file = paste0(input_dir, '/GRCh37_annotations.bed')
        # annot_df = read_sites(annot_file, all_info = TRUE, mode = 'grc')
        annot_df = read.table(annot_file, sep = '\t', quote = '', stringsAsFactors = FALSE)
        names(annot_df) = c('chr', 'start', 'end' , 'site', 'score', 'strand', 'source', 'type', 'phase', 'atributes')    
        annot_df = annot_df[!duplicated(annot_df), ]
        exclu_vec = c('region')
        annot_df = annot_df[!(annot_df$type %in% exclu_vec), ]
        annot_df = grc.format_chr(annot_df)
        annot_df$strand = gsub('\\.', '*', annot_df$strand) # Format strand to fit GRanges requirement
        annot_gr = GRanges(seqnames = annot_df$chr, ranges = IRanges(annot_df$start, annot_df$end), 
                            strand = annot_df$strand)
        mcols(annot_gr) = annot_df[setdiff(names(annot_df)[4:length(annot_df)], 'strand')]
    }
    if (df) {
        return(annot_df)
    } else {
        return(annot_gr)
    }
}


#'
apply_fdr <- function(test_df, p_val_col = NULL, grp_col = NULL, 
                        fdr_thres = 0.05, reorder_rows = TRUE) {
	if (!is.null(grp_col)) {
        test_df = test_df[order(test_df[[grp_col]]), ]
        q = tapply(test_df[[p_val_col]], test_df[[grp_col]], 
                    function(x) {p.adjust(x, method = 'BH')}, simplify = TRUE)
    	test_df$fdr = unlist(q)
    } else {
        test_df$fdr = p.adjust(test_df[[p_val_col]], method = 'BH')
    }
	test_df$significant = test_df$fdr < fdr_thres
	if (reorder_rows) test_df = test_df[order(test_df[[p_val_col]]), ]
	return(test_df)
}
