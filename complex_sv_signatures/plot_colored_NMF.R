rm(list = ls())
library(ggplot2)
library(tidyverse)
library(cowplot)
source("../aux_functions/label_cSVs.R")


#### load data
dir <- "/Users/gdn417/Documents/PhD/PPCG/cSV/results/nmf/prostateSpecific_replTiming/ppcg_primaries_optimal_sigs/n100_s13_final/seed_1234/"
exposures <- read.table(paste0(dir,"complex_sv_exposure.txt"), as.is = TRUE)
signatures <- read.table(paste0(dir,"complex_sv_sigs.txt"), as.is = TRUE)

# contribution-by-SV type matrix for each sample
contr_by_SV_type <- matrix(0L,nrow = nrow(signatures), ncol = ncol(signatures))
for(i in 1:ncol(exposures)){
    contr_by_SV_type <- contr_by_SV_type + sweep(signatures, MARGIN = 2, exposures[,i], `*`)
}

# normalize (Yilong mail explanation)
sigs <- as.data.frame(contr_by_SV_type / rowSums(contr_by_SV_type))

# check that all rows adds up to 1
#rowSums(contr_by_SV_type / rowSums(contr_by_SV_type))



sigs$class <- rownames(sigs)

# set plot labels for each class/subclass
sigs$class <- c("Del    <50kb early","Del    <50kb mid", "Del    <50kb late",
                "Del    <500kb early","Del    <500kb mid", "Del    <500kb late",
                "Del    <5Mb early","Del    <5Mb mid", "Del    <5Mb late",
                "Del    >5Mb","Del    At fragile site",
                "TD    <50kb early","TD    <50kb mid", "TD    <50kb late",
                "TD    <500kb early","TD    <500kb mid", "TD    <500kb late",
                "TD    <5Mb early","TD    <5Mb mid", "TD    <5Mb late",
                "TD    >5Mb","TD    At fragile site",
                "Trans    Unbalanced","Trans    Balanced",
                "Inv    Foldback","Inv    Unbalanced","Inv    <100kb balanced","Inv    >100kb balanced",
                "L2J    <100kb Dup-invDup","L2J    >100kb Dup-invDup","L2J    <100kb Loss-invDup","L2J    >100kb Loss-invDup","L2J    Dup-Trp-Dup",
                "Trans + fb", "Trans + ins", "Trans + dup",
                "TmpIns    <5kb ins bridge", "TmpIns    >5kb ins bridge", "TmpIns    <5kb ins cycle", "TmpIns    >5kb ins cycle", "TmpIns    <5kb ins chain", "TmpIns    >5kb ins chain",
                "Chrplxy    Cycle", "Chrplxy    Chain", "Chromothripsis", "SVs at ARBS tumour")


sigs$class <- fct_inorder(sigs$class, ordered = NA)

# get colors for each bar
cSV_colors <- get_cSV_colors()
cSV_colors <- c(cSV_colors, ARBS = "#000000")

# get overall cSV group label for coloring
sigs$SV_group <- NA
sigs[grepl("^del_",rownames(sigs)),"SV_group"] <- "Deletion"
sigs[grepl("^td_",rownames(sigs)),"SV_group"] <- "Tandem duplication"
sigs[grepl("^trans_unbalanced",rownames(sigs)),"SV_group"] <- "Unbalanced translocation"
sigs[grepl("^trans_reciprocal",rownames(sigs)),"SV_group"] <- "Balanced translocation"
sigs[grepl("^inv_foldback",rownames(sigs)),"SV_group"] <- "Foldback"
sigs[grepl("^inv_unbalanced",rownames(sigs)),"SV_group"] <- "Unbalanced inversion"
sigs[grepl("^inv_reci_",rownames(sigs)),"SV_group"] <- "Balanced inversion"
sigs[grepl("^l2j_",rownames(sigs)),"SV_group"] <- "Local 2-jumps"
sigs[grepl("^transP_",rownames(sigs)),"SV_group"] <- "Trans plus"
sigs[grepl("^tmpIns_",rownames(sigs)),"SV_group"] <- "Templated insertion"
sigs[grepl("^chromoplexy_",rownames(sigs)),"SV_group"] <- "Chromoplexy"
sigs[grepl("^chromothripsis",rownames(sigs)),"SV_group"] <- "Chromothripsis"
sigs[grepl("^SV_in_ARBS_",rownames(sigs)),"SV_group"] <- "ARBS"




# melt data for plotting
sigs_melt <- sigs %>% 
    gather(variable, value,-class,-SV_group)






# plot complex SV sigs
p <- ggplot(data=sigs_melt, aes(x=fct_rev(class), y=value, fill=SV_group)) + theme(axis.text.x = element_text(size = 3)) +
    facet_wrap(~ variable, nrow=1) + #place the factors in separate facets
    geom_bar(stat="identity") + 
    scale_fill_manual(values=cSV_colors) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(colour = "black"))
p + coord_flip()
ggsave(filename = paste0(dir,"colored_complex_sv_sigs_normalized.pdf"), width = 9, height = 6)




