#' Gene annotation around mutations with potential new TF binding combos
source('TARBS_RT/000_TARBS_RT_utils.R')
library(R.utils)


# Save paths
data_save_path = paste0(input_dir, '/SNV_fimo')
fimo1_folder = paste0(data_save_path, '/fimo_results')
fimo2_folder = paste0(data_save_path, '/fimo_score_check_results')


# --- Load mutations with potential new TF binding combos ---
new_combo_df = readRDS(paste0(data_save_path, '/muts_with_new_combos.rds'))
new_combo_gr = mut_df2gr(new_combo_df, add_col = TRUE, use_ref = TRUE)


# --- Load gene annotations ---
cat('Loading genome annotations...')
gene_gr = get_annotations(src = 'grch37')
gene_gr = gene_gr[gene_gr$type == 'gene'] # Select main transcript
mcols(gene_gr)[, 'gene_name'] = gsub('^gene-', '', gene_gr$site)
cat('Done\n')


# --- Genes overlapping left and right flanking regions ---
expand_size = 20 * 10^3
new_combo_gr_expanded = resize(new_combo_gr, width = width(new_combo_gr) + expand_size * 2, fix = 'center')
# Create match list with SNV IDs
matched_genes = findOverlaps(new_combo_gr_expanded, gene_gr)
gene_match_list = data.frame(
    mut_index = new_combo_gr$mut_index[queryHits(matched_genes)],
    gene_name = gene_gr$gene_name[subjectHits(matched_genes)],
    stringsAsFactors = FALSE
)


# --- Annotate PPCG driver genes ---
driver_file = paste0(input_dir, '/PPCG_driver_list.txt')
driver_df = read.table(driver_file, quote = '', sep = '\t', header = TRUE)
gene_match_list$is_prostate_cancer_gene = (gene_match_list$gene_name %in% driver_df$symbol)
gene_match_list$ppcg_gene_source = driver_df$gene_source[match(gene_match_list$gene_name, driver_df$symbol)]


# --- Calculate gene - SNV distance ---
# Get gene ranges for matched genes
gene_match_idx = match(gene_match_list$gene_name, gene_gr$gene_name)
matched_gene_gr = gene_gr[gene_match_idx]
matched_combo_gr = new_combo_gr[match(gene_match_list$mut_index, new_combo_gr$mut_index)]
# Distance between each gene and its corresponding SNVs
gene_match_list$distance_to_mut = distance(matched_gene_gr, matched_combo_gr)
gene_match_list$dist_to_mut_kb = round(gene_match_list$distance_to_mut / 1000, 1)


