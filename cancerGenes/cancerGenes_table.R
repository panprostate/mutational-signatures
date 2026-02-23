rm(list = ls())
library(tidyverse)
library(gridExtra)
library(grid)


# make data frame of where each cancer gene is obtained from
cancerGenes_table <- data.frame(cancer_gene = c("ELK4", "FOXP1", "CHD1", "NKX3-1", "MYC", "PTEN", "CDKN1B", "FOXA1", "TP53", "BRCA1", "ETV4", "ERG", "TMPRSS2", "AR"),
           obtained_from = c(replicate(4,"FishHook peak"), "Tandem duplication peak", replicate(8,"FishHook peak"), "Manual curation"),
           gene_list = c(replicate(2,"Gerhauser"),
                         replicate(2,"Gerhauser + Fraser"),
                         replicate(1,"Gerhauser + Fraser"),
                         replicate(1,"Gerhauser + Fraser"),
                         replicate(1,"Gerhauser"),
                         replicate(1,"Fraser"),
                         replicate(2,"Gerhauser + Fraser"),
                         replicate(1,"Fraser"),
                         replicate(1,"Gerhauser + Fraser"),
                         replicate(2,"Fraser")))


dev.off()

ggsave(grid.table(cancerGenes_table, rows=NULL), filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cancer_genes/cancerGenes_table.pdf")
