rm(list = rm())
options(scipen=999)
source("../aux_functions/label_cSVs.R")
library(tidyverse)
library(ggplot2)
library(cowplot)
library(ggpubr)

# load data
cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", header = TRUE, as.is = TRUE, sep = "\t")

get_sv_size_density <- function(sv_class, x_lim)(
    p <- ggplot(cSVc %>% filter(cSV_labels == sv_class) %>% mutate(size = V12 - V11) %>% dplyr::select(V11,V12,size), aes(x=size)) + 
    geom_density(color="black", fill=get_cSV_colors()[sv_class]) + xlim(0, x_lim) + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    ggtitle(sv_class) + theme_classic()
)

# simple SV
p <- get_sv_size_density("Tandem duplication", 20000)
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/td.pdf", width = 5, height = 5)
p <- get_sv_size_density("Deletion", 20000)
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/del.pdf", width = 5, height = 5)
p <- get_sv_size_density("Balanced inversion", 10000000)
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/bal_inv.pdf", width = 5, height = 5)
p <- get_sv_size_density("Unbalanced inversion", 10000000)
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/unbal_inv.pdf", width = 5, height = 5)


#### get DEL, DUP, INV, TRANS counts for simple and complex SV
get_DUP_DEL_INV_TRANS_count <- function(SV_data){
    if(FALSE){ # testing
        SV_data <- simple_SV_DUP_DEL_INV_TRANS
    }
    
    # DUP
    SV_data_DUP <- SV_data %>% filter(V1 == V4 & V9 == "-" & V10 == "+") %>% dplyr::select(V1,V4,V7,V11,V12,V13)
    SV_data_DUP$type <- "DUP"
    
    # DEL
    SV_data_DEL <- SV_data %>% filter(V1 == V4 & V9 == "+" & V10 == "-") %>% dplyr::select(V1,V4,V7,V11,V12,V13)
    SV_data_DEL$type <- "DEL"
    
    # INV
    SV_data_INV <- SV_data %>% filter(V1 == V4 & ((V9 == "-" & V10 == "-") | (V9 == "+" & V10 == "+"))) %>% dplyr::select(V1,V4,V7,V11,V12,V13)
    SV_data_INV$type <- "INV"
    
    # TRANS
    SV_data_TRANS <- SV_data %>% filter(V1 != V4) %>% dplyr::select(V1,V4,V7,V11,V12,V13)
    SV_data_TRANS$type <- "TRANS"
    
    SV_data_DUP_DEL_INV_TRANS <- rbind(SV_data_DUP,SV_data_DEL,SV_data_INV,SV_data_TRANS)
    
    # count SV types
    return(SV_data_DUP_DEL_INV_TRANS %>% count(type))
}


cSVc <- label_big_cSV_categories(cSVc)

simple_SV_DUP_DEL_INV_TRANS <- cSVc %>%
    filter(cSV_labels_big_cat %in% c("Deletion", "Tandem duplication",
                                     "Unbalanced translocation", "Balanced translocation",
                                     "Unbalanced inversion", "Balanced inversion"))

complex_SV_DUP_DEL_INV_TRANS <- cSVc %>%
    filter(cSV_labels_big_cat %in% c("Foldback", "Trans plus", "Chromoplexy", "Templated insertion",
                                     "Local 2-jumps", "Chromothripsis"))


simple_SV_DUP_DEL_INV_TRANS_counts <- get_DUP_DEL_INV_TRANS_count(simple_SV_DUP_DEL_INV_TRANS)

complex_SV_DUP_DEL_INV_TRANS_counts <- get_DUP_DEL_INV_TRANS_count(complex_SV_DUP_DEL_INV_TRANS)

## fisher's exact test of proportions
get_fisher_p_value <- function(simple_SV_DUP_DEL_INV_TRANS_counts, complex_SV_DUP_DEL_INV_TRANS_counts, SV_type_of_interest){
    
    fisher.test(matrix(c(simple_SV_DUP_DEL_INV_TRANS_counts %>% filter(type == SV_type_of_interest) %>% pull(n),
           simple_SV_DUP_DEL_INV_TRANS_counts %>% filter(type != SV_type_of_interest) %>% pull(n) %>% sum(),
           complex_SV_DUP_DEL_INV_TRANS_counts %>% filter(type == SV_type_of_interest) %>% pull(n),
           complex_SV_DUP_DEL_INV_TRANS_counts %>% filter(type != SV_type_of_interest) %>% pull(n) %>% sum()), nrow = 2))
}

get_fisher_p_value(simple_SV_DUP_DEL_INV_TRANS_counts, complex_SV_DUP_DEL_INV_TRANS_counts, "DEL")
get_fisher_p_value(simple_SV_DUP_DEL_INV_TRANS_counts, complex_SV_DUP_DEL_INV_TRANS_counts, "DUP")
get_fisher_p_value(simple_SV_DUP_DEL_INV_TRANS_counts, complex_SV_DUP_DEL_INV_TRANS_counts, "INV")
get_fisher_p_value(simple_SV_DUP_DEL_INV_TRANS_counts, complex_SV_DUP_DEL_INV_TRANS_counts, "TRANS")



#### get DEL, DUP, INV size for simple and complex SV
get_DUP_DEL_INV_size_dist <- function(SV_data){
    
    # DUP
    SV_data_DUP_size <- SV_data %>% filter(V1 == V4 & V9 == "-" & V10 == "+") %>% mutate(size = V6 - V2) %>% dplyr::select(V11,V12,size)
    SV_data_DUP_size$type <- "DUP"
    
    # DEL
    SV_data_DEL_size <- SV_data %>% filter(V1 == V4 & V9 == "+" & V10 == "-") %>% mutate(size = V6 - V2) %>% dplyr::select(V11,V12,size)
    SV_data_DEL_size$type <- "DEL"
    
    # INV
    SV_data_INV_size <- SV_data %>% filter(V1 == V4 & ((V9 == "-" & V10 == "-") | (V9 == "+" & V10 == "+"))) %>% mutate(size = V6 - V2) %>% dplyr::select(V11,V12,size)
    SV_data_INV_size$type <- "INV"
    
    SV_data_DUP_DEL_INV_size <- rbind(SV_data_DUP_size,SV_data_DEL_size,SV_data_INV_size)
    
    return(SV_data_DUP_DEL_INV_size)
}

cSVc <- label_big_cSV_categories(cSVc)

simple_SV_DUP_DEL_INV <- cSVc %>%
    filter(cSV_labels_big_cat %in% c("Deletion", "Tandem duplication",
                                     "Unbalanced translocation", "Balanced translocation",
                                     "Unbalanced inversion", "Balanced inversion"))

complex_SV_DUP_DEL_INV <- cSVc %>%
    filter(cSV_labels_big_cat %in% c("Foldback", "Trans plus", "Chromoplexy", "Templated insertion",
                                     "Local 2-jumps", "Chromothripsis"))


simple_SV_DUP_DEL_INV_size <- get_DUP_DEL_INV_size_dist(simple_SV_DUP_DEL_INV)
simple_SV_DUP_DEL_INV_size$`SV category` <- "simple"

complex_SV_DUP_DEL_INV_size <- get_DUP_DEL_INV_size_dist(complex_SV_DUP_DEL_INV)
complex_SV_DUP_DEL_INV_size$`SV category` <- "complex"

## barplot: plot DUP, DEL, INV for simple and complex SV categories
SV_DUP_DEL_INV_size <- rbind(simple_SV_DUP_DEL_INV_size,complex_SV_DUP_DEL_INV_size) %>% dplyr::select(size,type,"SV category")
SV_DUP_DEL_INV_size$`SV category` <- factor(SV_DUP_DEL_INV_size$`SV category`, levels = c("simple", "complex"))

ggplot(data=SV_DUP_DEL_INV_size, aes(x=type, y=size, fill=`SV category`)) +
    geom_boxplot(outlier.shape = NA) + ylim(0,10000000) + xlab("SV type") + scale_fill_manual(values=c("grey76","grey34")) + theme_classic()

ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/SV_DUP_DEL_INV_size_dist.pdf", height = 5, width = 5)



# mean size differences
SV_DUP_DEL_INV_size %>% filter(type == "DEL" & `SV category` == "simple") %>% pull(size) %>% median()
SV_DUP_DEL_INV_size %>% filter(type == "DEL" & `SV category` == "complex") %>% pull(size) %>% median()

SV_DUP_DEL_INV_size %>% filter(type == "DUP" & `SV category` == "simple") %>% pull(size) %>% median()
SV_DUP_DEL_INV_size %>% filter(type == "DUP" & `SV category` == "complex") %>% pull(size) %>% median()

SV_DUP_DEL_INV_size %>% filter(type == "INV" & `SV category` == "simple") %>% pull(size) %>% median()
SV_DUP_DEL_INV_size %>% filter(type == "INV" & `SV category` == "complex") %>% pull(size) %>% median()




#### plot size density of DUP, DEL, INV for simple and complex categories
SV_DUP_DEL_INV_size %>% filter(`SV category` == "simple") %>% pull(size)
SV_DUP_DEL_INV_size %>% filter(`SV category` == "complex") %>% pull(size)


p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "simple") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey76") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 100000) +
    ggtitle("simple SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/simple_SV.pdf", width = 5, height = 5)

p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "complex") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey34") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 10000000) +
    ggtitle("complex SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/complex_SV.pdf", width = 5, height = 5)


#### plot size density of SEPARATED DUP, DEL, INV for simple and complex categories
p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "simple" & type == "DEL") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey76") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 100000) +
    ggtitle("DEL - simple SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/simple_DEL.pdf", width = 5, height = 5)

p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "simple" & type == "DUP") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey76") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 100000) +
    ggtitle("DUP - simple SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/simple_DUP.pdf", width = 5, height = 5)

p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "simple" & type == "INV") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey76") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 10000000) +
    ggtitle("INV - simple SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/simple_INV.pdf", width = 5, height = 5)



p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "complex" & type == "DEL") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey34") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 100000000) +
    ggtitle("DEL - complex SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/complex_DEL.pdf", width = 5, height = 5)

p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "complex" & type == "DUP") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey34") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 100000000) +
    ggtitle("DUP - complex SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/complex_DUP.pdf", width = 5, height = 5)

p <- ggplot(SV_DUP_DEL_INV_size %>% filter(`SV category` == "complex" & type == "INV") %>% dplyr::select(size), aes(x=size)) + 
    geom_density(color="black", fill="grey34") + theme(axis.text.x=element_text(angle = -90, hjust = 0)) +
    xlim(0, 100000000) +
    ggtitle("INV - complex SV") + theme_classic()
ggsave(plot = p, filename = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/SV_size_dist/complex_INV.pdf", width = 5, height = 5)





