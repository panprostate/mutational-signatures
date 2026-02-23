rm(list = ls())
source("../aux_functions/label_cSVs.R")
library(tidyverse)
library(ggplot2)
library(data.table)
library(qvalue)
library(gridExtra)


## command arguments
args <- commandArgs(trailingOnly = TRUE)

cSVc_path <- args[1]
featureType <- args[2]
feature_original_path <- args[3]
feature_shuffle_path <- args[4]
feature_shuffle_pattern <- args[5]
shuf_iter <- as.numeric(args[6])
outDir <- args[7]


#### TESTING args
if(FALSE){ # new setup: load merged shuf file (old data)
  cSVc_path <- "../data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size.bedpe"
  featureType <- "NARBS"
  feature_original_path <- "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/ARBS/ARBS_shuffled/results/original/cSV_NARBS_overlap.txt" 
  feature_shuffle_path <- "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/ARBS/ARBS_shuffled/results/shuffled/NARBS/merged_shuf_files/merged_NARBS_toy.txt"
  feature_shuffle_pattern <- "cSV_shuffled_NARBS_overlap_"
  shuf_iter <- 4000
  outDir <- "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_ARBS_overlap/test_mac/"
}



get_cSV_type_ARBS_overlap <- function(cSVc, cSV_type, bigCat = TRUE, ARBS_type){
    if(bigCat){
        clustID_list <- cSVc %>% 
            filter(cSV_labels_big_cat == cSV_type) %>% 
            dplyr::select(V7) %>% 
            pull()
    }else{
        clustID_list <- cSVc %>% 
            filter(cSV_labels == cSV_type) %>% 
            dplyr::select(V7) %>% 
            pull()
    }
    
    
    
    if(ARBS_type == "normal"){
        overlap_counts <- feature %>% 
            filter(id %in% clustID_list) %>% 
            count()
        return(overlap_counts)
    }
    
    if(ARBS_type == "shuffled"){
        overlap_counts <- feature_shuffled %>%
            group_by(file) %>% 
            filter(id %in% clustID_list) %>% 
            count()
        
        overlap_counts$type <- "shuffled"
        return(overlap_counts)
    }
}


#### load data
message("Load observed data overlap ...")
feature <- fread(feature_original_path, header = FALSE, stringsAsFactors = FALSE)
colnames(feature) <- c("chrom1", "start1", "end1", "chrom2","start2", "end2", "id", "score", "strand1", "strand2", "svtype", "svmethod", "scna", "event", "chrom", "start", "end", "name")
message("Done!")

message("Load shuffled data overlap ...")
feature_shuffled <- fread(feature_shuffle_path, header = FALSE, stringsAsFactors = FALSE)
colnames(feature_shuffled) <- c("id","name","file")
message("Done!")


# handle empty files (empty files will not be included in the merged data)
nonEmpty_file_ID_number <- str_split(unique(feature_shuffled$file), pattern = "_|\\.", simplify = TRUE)
nonEmpty_file_ID_number <- as.numeric(nonEmpty_file_ID_number[,ncol(nonEmpty_file_ID_number)-1])
all_file_ID_number <- 1:shuf_iter
empty_file_ID_number <- all_file_ID_number[!(all_file_ID_number %in% nonEmpty_file_ID_number)] 
if(length(empty_file_ID_number) > 0){
    empty_files <- paste0(feature_shuffle_pattern, empty_file_ID_number, ".txt")
}else{
    empty_files <- NULL
}



if(FALSE){ # for testing purposes: create empty files among the shuf files to test empty file 0 count settings
    for(i in 1:length(empty_file_ID_number)){
        file.create(paste0("../../genomicFeatures/ARBS/ARBS_shuffled/results/shuffled/NARBS/cSV_shuffled_NARBS_overlap_",empty_file_ID_number[i],"_test.txt"))
    }
}





# cSVc
message("Load cSVc data")
cSVc <- read.table(cSVc_path, sep = "\t", as.is = TRUE, header = TRUE)
cSVc <- label_big_cSV_categories(cSVc)
message("Done!")

sv_classes <- c("Deletion", "Tandem duplication",
                "Balanced inversion", "Unbalanced inversion",
                "Unbalanced translocation", "Balanced translocation",
                "Chromoplexy",  "Chromoplexy chain", "Chromoplexy cycle", "Foldback", "Chromothripsis",
                "Templated insertion", "Templated insertion cycle", "Templated insertion chain", "Templated insertion bridge",
                "Local 2-jumps",
                "l2j Dup-InvDup", "l2j Dup-Trp-Dup", "l2j Loss-InvDup", "Trans plus", "Trans + fb", "Trans + dup", "Trans + ins")


if(FALSE){ # sv_classes without big sv groups containing subgroups (i.e. Templated insertion, Chromoplexy, Local 2-jumps)
    sv_classes <- c("Deletion", "Tandem duplication",
                    "Balanced inversion", "Unbalanced inversion",
                    "Unbalanced translocation", "Balanced translocation",
                    "Chromoplexy chain", "Chromoplexy cycle", "Foldback", "Chromothripsis",
                    "Templated insertion cycle", "Templated insertion chain", "Templated insertion bridge",
                    "l2j Dup-InvDup", "l2j Dup-Trp-Dup", "l2j Loss-InvDup", "Trans + fb", "Trans + dup", "Trans + ins")
}


### get plot data for original feature & cSV overlap vs shuffled feature & cSV overlap
message("Preprocess data for plotting ...")
sv_classes_overlap_plot_data <- vector(mode = "list", length = length(sv_classes))
for(i in 1:length(sv_classes)){
    if(sv_classes[i] %in% c("Chromoplexy chain", "Chromoplexy cycle",
                            "l2j Dup-InvDup", "l2j Dup-Trp-Dup", "l2j Loss-InvDup",
                            "Templated insertion cycle", "Templated insertion chain", "Templated insertion bridge", "Trans + fb", "Trans + dup", "Trans + ins") ){
        bigCat <- FALSE
    }
    else{
        bigCat <- TRUE
    }
    feature_overlap <- get_cSV_type_ARBS_overlap(cSVc, cSV_type = sv_classes[i], bigCat = bigCat, ARBS_type = "normal")
    shuffled_feature_overlap <- get_cSV_type_ARBS_overlap(cSVc, cSV_type = sv_classes[i], bigCat = bigCat, ARBS_type = "shuffled")
    
    # get empty file(s) counts (0) if empty files exists:
    if(!is.null(empty_files)){
        for(j in 1:length(empty_files)){
            shuffled_feature_overlap <- rbind(as.data.frame(shuffled_feature_overlap), data.frame(file = empty_files[j], n = 0, type = "shuffled", stringsAsFactors = FALSE))
        }
    }
    
    
    overlap_plot_data <- rbind(data.frame(file = "feature_original", n = feature_overlap, type = "original", stringsAsFactors = FALSE), as.data.frame(shuffled_feature_overlap))
    
    sv_classes_overlap_plot_data[[i]] <- overlap_plot_data
    names(sv_classes_overlap_plot_data)[i] <- sv_classes[i]
}
message("Done!")



#### plotting shuffling & original feature overlap with cSV
# p-values
get_empirical_p_value <- function(data, shuf_iter){
    pval_tmp <- (sum(data %>%
             filter(type == "original") %>%
             dplyr::select(n) %>% 
             pull() <=
             data %>%
             filter(type == "shuffled") %>%
             dplyr::select(n) %>% 
             pull()) + 1) / shuf_iter
    
    pval <- pval_tmp
    
    if(FALSE){ # used for two-sided p-values
        if(pval_tmp < 0.5){
            pval <- pval_tmp
        }
        if(pval_tmp > 0.5){
            pval <- 1 - pval_tmp
        }
    }
    
    # set p-value = 1, if all shuffled counts > observed counts (Converts to 1, when shuf_iter -> Inf)
    if(pval > 1){
        pval <- 1
    }
    
    return(pval)
}

get_effect_size <- function(data){
    # get mean, sd from shuffled count distribution & observational count
    overlap_count_shuffled_mean <- mean(data %>% filter(type == "shuffled") %>% dplyr::select(n) %>% pull())
    overlap_count_shuffled_sd <- sd(data %>% filter(type == "shuffled") %>% dplyr::select(n) %>% pull())
    overlap_count_observation <- mean(data %>% filter(type == "original") %>% dplyr::select(n) %>% pull())
    
    # get effect size (observational z-score)
    effect_size <- (overlap_count_observation - overlap_count_shuffled_mean)/overlap_count_shuffled_sd
    
    return(effect_size)
}

plot_shuf_vs_ori_feature_w_cSV <- function(data, pvalues, title, shuf_iter, onlyDensityPlot){
    original_feature_x_pos <- data %>%
                                 filter(type == "original")%>%
                                 dplyr::select(n) %>%
                                 pull()
    
    shuffled_data <- data %>%
        filter(type == "shuffled")
    
    if(FALSE){
        pval <- get_empirical_p_value(data, shuf_iter)
    }
    pval <- pvalues[pvalues$sv_class == title,"p_value"]
    effect_size <- pvalues[pvalues$sv_class == title,"effect_size"]
    

    
    original_color <- "red"
    names(original_color) <- "Observed"
    
    if(onlyDensityPlot == FALSE){
        p <- ggplot(shuffled_data, aes(x=n)) +
            geom_histogram(aes(y=..density..), colour="black", fill="white", bins = 30) +
            geom_density() +
            geom_vline(aes(xintercept=original_feature_x_pos, color=names(original_color)),linetype="dashed") +
            geom_text(mapping = aes(x = Inf,
                                    y = Inf,
                                    label = paste0("p=", round(pval, digits = 5)),
                                    hjust = 1.1,
                                    vjust = 1.5)) +
            geom_text(mapping = aes(x = Inf,
                                    y = Inf,
                                    label = paste0("ES=", round(effect_size, digits = 5)),
                                    hjust = 1.1,
                                    vjust = 3.5)) +
            scale_color_manual(name = "", values = original_color) +
            ggtitle(title) + xlab(paste0("Breakpoint overlap with ",featureType)) + theme(panel.background = element_rect(linetype = "solid", fill = "white", colour = "black"))
    }
    if(onlyDensityPlot == TRUE){
        p <- ggplot(shuffled_data, aes(x=n)) +
            geom_density() +
            geom_vline(aes(xintercept=original_feature_x_pos, color=names(original_color)),linetype="dashed") +
            geom_text(mapping = aes(x = Inf,
                                    y = Inf,
                                    label = paste0("p=", round(pval, digits = 5)),
                                    hjust = 1.1,
                                    vjust = 1.5)) +
            geom_text(mapping = aes(x = Inf,
                                    y = Inf,
                                    label = paste0("ES=", round(effect_size, digits = 5)),
                                    hjust = 1.1,
                                    vjust = 3.5)) +
            scale_color_manual(name = "", values = original_color) +
            ggtitle(title) + xlab(paste0("Breakpoint overlap with ",featureType)) + theme(panel.background = element_rect(linetype = "solid", fill = "white", colour = "black"))
    }
    return(p)
    
}

#### get adjusted p-values 
get_adjusted_pvalues <- function(cSVc,sv_classes_overlap_plot_data, shuf_iter){
    p_values <- setNames(data.frame(matrix(ncol = 4, nrow = 0)), c("sv_class", "p_value","effect_size"))
    
    for(i in 1:length(sv_classes_overlap_plot_data)){
        p_values <- rbind(p_values, data.frame(sv_class = names(sv_classes_overlap_plot_data)[i],
                                               p_value = get_empirical_p_value(sv_classes_overlap_plot_data[[i]],shuf_iter),
                                               effect_size = get_effect_size(sv_classes_overlap_plot_data[[i]])))
    }
    
    # correct for multiple correction
    p_values$fdr <- p.adjust(p_values$p_value, method = "fdr")
    p_values$bh <- p.adjust(p_values$p_value, method = "BH")
    
    qval_obj <- qvalue(p_values$p_value,fdr.level=0.05, lambda=0, pi0.method="smoother")
    p_values$qvalue <- qval_obj$qvalue
    
    #options(repr.plot.width=6, repr.plot.height=5)
    #plot(qval_obj)
    
    
    return(p_values)
}

message("Get empirical p-values & effect sizes ...")
p_values <- get_adjusted_pvalues(cSVc,sv_classes_overlap_plot_data, shuf_iter)




message("save txt files & plot shuffle & observed overlap statistics ...")
write.table(p_values, paste0(outDir,"adj_p_values_cat.txt"), quote = FALSE, row.names = FALSE, sep = "\t")

#### plot shuffle & observed overlap counts
# plot individual plot (both with & and without bins)
for(i in 1:length(sv_classes_overlap_plot_data)){
    plot_shuf_vs_ori_feature_w_cSV(sv_classes_overlap_plot_data[[i]],p_values,names(sv_classes_overlap_plot_data)[i], length(files), onlyDensityPlot = TRUE)
    ggsave(paste0(outDir,names(sv_classes_overlap_plot_data)[i],"_",featureType,"_brkpt_overlap_shuf_vs_ori_onlyDensity.pdf"), height = 10, width = 7)
    plot_shuf_vs_ori_feature_w_cSV(sv_classes_overlap_plot_data[[i]],p_values,names(sv_classes_overlap_plot_data)[i], length(files), onlyDensityPlot = FALSE)
    ggsave(paste0(outDir,names(sv_classes_overlap_plot_data)[i],"_",featureType,"_brkpt_overlap_shuf_vs_ori.pdf"), height = 10, width = 7)
}


# plot 4 shuffle/original plots per page (density only plots)
p <- list()
for(i in 1:length(sv_classes_overlap_plot_data)){
    p[[i]] <- plot_shuf_vs_ori_feature_w_cSV(sv_classes_overlap_plot_data[[i]],p_values,names(sv_classes_overlap_plot_data)[i], length(files), onlyDensityPlot = TRUE)
}
plt <- marrangeGrob(grobs=p,nrow=2,ncol=2)
ggsave(paste0(outDir,"shuffle_original_counts.pdf"), plot = plt, height = 8, width = 7)


# check for normality in shuffled distribution
pdf(paste0(outDir,"qqplot.pdf"), height = 10, width = 10)
par(mfrow=c(5,5))
par(mar=c(1.8,1.8,1.8,1.8))
for(i in 1:length(sv_classes_overlap_plot_data)){
    qqnorm(sv_classes_overlap_plot_data[[i]] %>%
               filter(type == "shuffled") %>%
               dplyr::select(n) %>% pull(), main = names(sv_classes_overlap_plot_data)[i])
    qqline(sv_classes_overlap_plot_data[[i]] %>%
               filter(type == "shuffled") %>%
               dplyr::select(n) %>% pull(), col = "red")
}
dev.off()
message("Done!")





