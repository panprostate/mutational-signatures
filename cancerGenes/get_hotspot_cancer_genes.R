rm(list = ls())
library(biomaRt)

get_gene_list <- function(genes, metadata){
    
    
    # reformat data to fit with bedtools
    genes <- getBM(attributes = c("entrezgene_id","hgnc_symbol","external_gene_name", "chromosome_name", "start_position", "end_position"),
                       filters = "hgnc_symbol", values = genes, mart = metadata)
        
    genes <- genes[,c("chromosome_name", "start_position", "end_position", "hgnc_symbol")]
        
    # sort
    genes <- genes[order(genes$chromosome_name,genes$start_position),]
    
    
    return(genes)
}


grch37 <- useMart(biomart="ENSEMBL_MART_ENSEMBL", host="grch37.ensembl.org", path="/biomart/martservice", dataset="hsapiens_gene_ensembl")


cancerGenes <- get_gene_list(c("ELK4","FOXP1","CHD1","MYC","PTEN","CDKN1B","FOXA1","ETV4","BRCA1","TP53","TMPRSS2","ERG", "AR", "NKX3-1"),grch37)

# insert 'chr'
cancerGenes$chromosome_name <- paste0("chr",cancerGenes$chromosome_name)

write.table(cancerGenes, "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/cancerGenes/cancerGenes.txt", quote = FALSE, col.names = FALSE, row.names = FALSE, sep = "\t")
