#' Overlap SV breakpoint flanks with FIMO motif hits and TF binding sites
#' Filter for potential new combinations
source('TARBS_RT/000_TARBS_RT_utils.R')


dist_threshold = 200
data_save_path = paste0(input_dir, '/SV/fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')
rand_dir = paste0(input_dir, '/SV/randomized_SVs')


# --- Load data ---
# Load fusion seq fimo data
fusion_df = readRDS(paste0(data_save_path, '/fusion_fimo_df_by_SV.rds'))
# Load csv table
csv_df = read.table(paste0(input_dir, '/SV/PPCG_unique_primaries_complex_sv_w_CT_20231001.TARBS_hg19.txt'), 
                    header = TRUE, sep = '\t', stringsAsFactors = FALSE)
csv_df = csv_df[c('chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 
                    'id', 'pairs', 'strand1', 'strand2', 'svtype', 'svmethod', 
                    'scna', 'samples')]
csv_df = csv_df[!duplicated(csv_df), ]
# TF annotations
annot_list = readRDS(paste0(input_dir, '/TF_gr_list.rds'))


#
save_df = data.frame()
pb = progress_bar_init(101, 'Processing simulations')
for (simulation_name in c('observed', paste0('iter', 1:100))) {
    cat(paste0('\n', simulation_name, ': \n'))


    # --- Load cSV breakpoint flanks ---
    this_save_df = data.frame(sim_name = simulation_name)
    if (simulation_name == 'observed') {
        brkpt_file_path = paste0(input_dir, '/SV/fimo/brkpt_flank_gr.rds')
    } else {
        brkpt_file_path = paste0(rand_dir, '/rand_SV_', simulation_name, '_brkpt_flank_gr.rds')
    }
    brkpt_flank_gr = readRDS(brkpt_file_path)
    # Add TF binding annotations to breakpoint flanks
    for (annot_name in names(annot_list)) {
        annot_gr = annot_list[[annot_name]]
        overlaps = findOverlaps(brkpt_flank_gr, annot_gr)
        overlap_widths = width(pintersect(brkpt_flank_gr[queryHits(overlaps)], 
                                         annot_gr[subjectHits(overlaps)]))
        # Keep only overlaps >= 50bp
        valid_overlaps = overlaps[overlap_widths >= 50]
        cobind_gr = brkpt_flank_gr[queryHits(valid_overlaps)]
        mcols(brkpt_flank_gr)[[annot_name]] = FALSE
        mcols(brkpt_flank_gr)[[annot_name]][brkpt_flank_gr$uid %in% cobind_gr$uid] = TRUE
        this_save_df[[annot_name]] = sum(mcols(brkpt_flank_gr)[[annot_name]])
    }
    #
    brkpt_flank_df = mut_gr2df(brkpt_flank_gr, no_seq = TRUE, add_col = TRUE)
    # SV_id to match fimo_df 
    brkpt_flank_df$SV_id = brkpt_flank_df$id
    brkpt_flank_df$flank_id = mapply(function(x, y) gsub(paste0('^', x, '_'), '', y), 
                                        brkpt_flank_df$SV_id , brkpt_flank_df$uid)
    # Generate a combined TF binding tag for each breakpoint flank
    binding_site_list = c('tumor_AR', 'FOXA1', 'HOXB13', 'Open_chrom')
    brkpt_flank_df$binding_tag = apply(brkpt_flank_df[, binding_site_list], 1, 
                                        function(x) paste(names(x)[x], collapse = ','))


    # --- Load motif overlap data ---
    fimo_df = readRDS(paste0(input_dir, '/SV/processed_fimo_data/', simulation_name, 
                                '_processed_fimo_df.rds'))
    fimo_df$sequence_name = sapply(
        fimo_df$sequence_name, 
        function(x) paste(unlist(strsplit(x, '_'))[c(1,2,4,5)], collapse = '_'), 
        USE.NAMES = FALSE
    )
    fimo_df$overlap_SV_id = sapply(
        fimo_df$overlap_SV_id, 
        function(x) paste(unlist(strsplit(x, '_'))[c(1,2,4,5)], collapse = '_'), 
        USE.NAMES = FALSE
    )


    # --- Motif and TF binding by SV ---
    binding_tag_df = brkpt_flank_df[, c('SV_id', 'flank_id', 'binding_tag')]
    binding_tag_df = binding_tag_df[binding_tag_df$binding_tag != '', ]
    names(binding_tag_df)[3] = 'motif_tag'
    # Combine and aggregate FIMO and binding tag by SV
    sv_df = reshape2::dcast(rbind(fimo_df[c('SV_id', 'flank_id', 'motif_tag')], binding_tag_df), 
                            SV_id ~ flank_id, value.var = 'motif_tag', 
                            fun.aggregate = function(x) paste(x, collapse = ','))
    sv_df = dplyr::left_join(sv_df, csv_df[, c('id', 'strand1', 'strand2')], 
                                by = c('SV_id' = 'id'))


    # --- Breakpoint combined flank labels ---
    sv_df$brkpt1 = mapply(function(x, y) paste0(unique(c(unlist(strsplit(x, ',')), unlist(strsplit(y, ',')))), collapse = ','),
                            sv_df$brkpt1_upstream, sv_df$brkpt1_downstream)
    sv_df$brkpt2 = mapply(function(x, y) paste0(unique(c(unlist(strsplit(x, ',')), unlist(strsplit(y, ',')))), collapse = ','),
                            sv_df$brkpt2_upstream, sv_df$brkpt2_downstream)
    brkpt_df = reshape2::melt(sv_df[, c('SV_id', 'brkpt1', 'brkpt2')], id.vars = 'SV_id', 
                            variable.name = 'brkpt', value.name = 'brkpt_label')
    # Motif labels format
    for (gene_name in c('AR', 'FOXA1', 'HOXB13')) {
        brkpt_df$brkpt_label = gsub(paste0(gene_name, '_[\\-]?[0-9]+bp'), 
                                    paste0(gene_name, '_motif'), brkpt_df$brkpt_label)
    }
    # Break down brkpt_label into boolean columns for each binding site
    annotation_list = c('tumor_AR', 'FOXA1', 'HOXB13', 'Open_chrom', 'AR_motif', 'FOXA1_motif', 'HOXB13_motif')
    for (col_name in annotation_list) {
        brkpt_df[[col_name]] = sapply(brkpt_df$brkpt_label, function(x) {
            annotations = unlist(strsplit(x, ','))
            col_name %in% annotations
        })
        this_save_df[[paste0('brkpt_', col_name)]] = sum(brkpt_df[[col_name]])
    }


    # --- Screening labels ---
    # Add left_label based on strand1
    sv_df$left_label = ifelse(sv_df$strand1 == '+', sv_df$brkpt1_upstream, 
                                sv_df$brkpt1_downstream)
    # Add right_label based on strand2
    sv_df$right_label = ifelse(sv_df$strand2 == '+', sv_df$brkpt2_upstream, 
                                sv_df$brkpt2_downstream)


    # --- Use csv_df to get full set of SVs ---
    csv_df$left_label = sv_df$left_label[match(csv_df$id, sv_df$SV_id)]
    csv_df$right_label = sv_df$right_label[match(csv_df$id, sv_df$SV_id)]
    csv_df$left_label[is.na(csv_df$left_label)] = ''
    csv_df$right_label[is.na(csv_df$right_label)] = ''


    # --- Add fusion junction motifs ---
    grep_str = ifelse(simulation_name == 'observed', 'obs', simulation_name)
    this_fusion_df = fusion_df[fusion_df$dataset_name == grep_str, ]
    # 
    csv_df$junction_motif = this_fusion_df$motif_alt_id[match(csv_df$id, this_fusion_df$SV_id)]
    csv_df$junction_motif[is.na(csv_df$junction_motif)] = ''
    csv_df$junction_motif_is_novel = mapply(function(x, y, z) !grepl(x, y) & !grepl(x, z),
                                            csv_df$junction_motif, csv_df$left_label, 
                                            csv_df$right_label)
    csv_df$junction_novel_motif_is_combo = csv_df$junction_motif_is_novel & (csv_df$left_label != '' | csv_df$right_label != '')
    cat('Novel junction motifs = ', sum(csv_df$junction_motif_is_novel), '\n')
    cat('Novel junction motifs that are combos = ', sum(csv_df$junction_novel_motif_is_combo), '\n')    
    # Save observed SVs of interest for gene annotation
    if (simulation_name == 'observed') {
        fusion_save_df = csv_df[csv_df$junction_novel_motif_is_combo, ]
        write.table(fusion_save_df, paste0(input_dir, '/SV/fusion_junction_of_interest.tsv'), 
                    sep = '\t', quote = FALSE, row.names = FALSE)
    }


    # --- Fusion labels ---
    sv_df$both_label = mapply(function(x, y) paste0(unique(c(unlist(strsplit(x, ',')), unlist(strsplit(y, ',')))), collapse = ','),
                                sv_df$left_label, sv_df$right_label)
    # Modify motif labels
    for (gene_name in c('AR', 'FOXA1', 'HOXB13')) {
        sv_df$both_label = gsub(paste0(gene_name, '_[\\-]?[0-9]+bp'), 
                                paste0(gene_name, '_motif'), sv_df$both_label)
    }
    # Break down brkpt_label into boolean columns for each binding site
    for (col_name in annotation_list) {
        sv_df[[paste0('both_fusion_', col_name)]] = sapply(sv_df$both_label, function(x) {
            annotations = unlist(strsplit(x, ','))
            col_name %in% annotations
        })
        this_save_df[[paste0('both_fusion_', col_name)]] = sum(sv_df[[paste0('both_fusion_', col_name)]])
    }


    # --- Screening ---
    svoi_df = sv_df
    # Filter svoi_df: AR on one side, FOXA1/HOXB13 on the other side
    # Left side has AR (and no FOXA1/HOXB13), right side has FOXA1/HOXB13 (and no AR)
    condition1 = grepl('AR_', svoi_df$left_label) & 
                !grepl('FOXA1|HOXB13', svoi_df$left_label) & 
                grepl('FOXA1|HOXB13', svoi_df$right_label) & 
                !grepl('AR_', svoi_df$right_label)
    # Right side has AR (and no FOXA1/HOXB13), left side has FOXA1/HOXB13 (and no AR)  
    condition2 = grepl('AR_', svoi_df$right_label) & 
                !grepl('FOXA1|HOXB13', svoi_df$right_label) & 
                grepl('FOXA1|HOXB13', svoi_df$left_label) & 
                !grepl('AR_', svoi_df$left_label)
    # Apply filter: keep rows meeting either condition
    svoi_df = svoi_df[condition1 | condition2, ]

    # Additional screening: check upstream vs downstream combinations
    # For brkpt1: upstream vs downstream
    brkpt1_condition1 = grepl('AR_', svoi_df$brkpt1_upstream) & 
                        !grepl('FOXA1|HOXB13', svoi_df$brkpt1_upstream) & 
                        grepl('FOXA1|HOXB13', svoi_df$brkpt1_downstream) & 
                        !grepl('AR_', svoi_df$brkpt1_downstream)

    brkpt1_condition2 = grepl('AR_', svoi_df$brkpt1_downstream) & 
                        !grepl('FOXA1|HOXB13', svoi_df$brkpt1_downstream) & 
                        grepl('FOXA1|HOXB13', svoi_df$brkpt1_upstream) & 
                        !grepl('AR_', svoi_df$brkpt1_upstream)
    # For brkpt2: upstream vs downstream  
    brkpt2_condition1 = grepl('AR_', svoi_df$brkpt2_upstream) & 
                        !grepl('FOXA1|HOXB13', svoi_df$brkpt2_upstream) & 
                        grepl('FOXA1|HOXB13', svoi_df$brkpt2_downstream) & 
                        !grepl('AR_', svoi_df$brkpt2_downstream)

    brkpt2_condition2 = grepl('AR_', svoi_df$brkpt2_downstream) & 
                        !grepl('FOXA1|HOXB13', svoi_df$brkpt2_downstream) & 
                        grepl('FOXA1|HOXB13', svoi_df$brkpt2_upstream) & 
                        !grepl('AR_', svoi_df$brkpt2_upstream)
    # Apply additional filter: keep rows meeting any of the upstream/downstream conditions
    svoi_df = svoi_df[!((brkpt1_condition1 | brkpt1_condition2) & (brkpt2_condition1 | brkpt2_condition2)), ]
    svoi_df$fusion_label = paste0(svoi_df$right_label, ' | ', svoi_df$left_label)
    # Create fusion_status based on FOXA1 and HOXB13 presence in fusion_label
    svoi_df$fusion_status = ifelse(grepl('FOXA1', svoi_df$fusion_label) & grepl('HOXB13', svoi_df$fusion_label), 'AR::FOXA1&HOXB13',
                            ifelse(grepl('FOXA1', svoi_df$fusion_label), 'AR::FOXA1',
                            ifelse(grepl('HOXB13', svoi_df$fusion_label), 'AR::HOXB13', 'None')))

    sv_df$fusion_status = svoi_df$fusion_status[match(sv_df$SV_id, svoi_df$SV_id)]
    sv_df$fusion_status[is.na(sv_df$fusion_status)] = 'None'
    cat('SVs of interest = ', nrow(svoi_df), '\n')

    # --- SV breakpoint motif overlap count --- 
    gene_counts = table(fimo_df$gene_name)
    gene_count_wide = data.frame(as.list(gene_counts))
    names(gene_count_wide) = paste0(names(gene_count_wide), '_motif')
    this_save_df = cbind(this_save_df, gene_count_wide)

    # --- Potential hybrid sites count ---
    fusion_count = table(sv_df$fusion_status)
    fusion_count_wide = data.frame(as.list(fusion_count))
    names(fusion_count_wide) = paste0(names(fusion_count_wide), '_fusion')
    this_save_df = cbind(this_save_df, fusion_count_wide)

    # --- Save SVs of interest for gene annotation ---
    if (simulation_name == 'observed') {
        write.table(svoi_df, paste0(input_dir, '/SV/obs_SVs_of_interest.tsv'), 
                    sep = '\t', quote = FALSE, row.names = FALSE)
    }

    # --- Data for Supp Fig 11c ---
    if (simulation_name == 'observed') {
        save_df = this_save_df
    } else {
        save_df = dplyr::full_join(save_df, this_save_df) 
    }
    pb$tick()
}
pb$terminate()
