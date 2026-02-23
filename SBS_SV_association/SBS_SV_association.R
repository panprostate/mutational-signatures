rm(list = ls())
library(boot)
library(tidyverse)
library(stringr)
source("../aux_functions/label_cSVs.R")


cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
cSVc <- cSVc %>% filter(cSV_labels_big_cat != "Other") # all SV classes



## select etiologies to be included
#etiology_classes_included <- "all"
etiology_classes_included <- "APOBEC"
#etiology_classes_included <- "clock_like"
#etiology_classes_included <- "MMRd"
#etiology_classes_included <- "HRD"

if(etiology_classes_included == "all"){
  closest_SV_by_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_SV_by_SBS.bed.gz", as.is = TRUE, header = FALSE, sep = "\t")
  cols_included <- 21 

}

if(etiology_classes_included != "all"){
  #closest_SV_by_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_SV_by_SBS.bed.gz", as.is = TRUE, header = FALSE, sep = "\t")
  cols_included <- 14
  
  if(etiology_classes_included == "APOBEC"){
    closest_SV_by_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_APOBEC_by_SV_for_each_sv_class.bed.gz", as.is = TRUE, header = FALSE, sep = "\t")
    
    
    # for control:
    #closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(V14 == "SBS2") # SBS 2 only
    #closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(V14 == "SBS13") # SBS 13 only
  }
  
  if(etiology_classes_included == "clock_like"){
    closest_SV_by_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_clock_like_by_SV_for_each_sv_class.bed.gz", as.is = TRUE, header = FALSE, sep = "\t")
    
  }
  
  if(etiology_classes_included == "MMRd"){
    closest_SV_by_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_MMRd_by_SV_for_each_sv_class.bed.gz", as.is = TRUE, header = FALSE, sep = "\t")
    
  }
  
  if(etiology_classes_included == "HRD"){
    closest_SV_by_SBS <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/SBS_SV_association/closest_HRD_by_SV_for_each_sv_class.bed.gz", as.is = TRUE, header = FALSE, sep = "\t")
    
  }
  
  
  
  # reorder columns to fit with SV by SBS standard order (when looking at each SV class per SBS etiology, we use the SBS by SV setup so we can normalise)
  closest_SV_by_SBS <- closest_SV_by_SBS %>% relocate(V6:V17, .before = V1)
  
  
}



# add colnames to data
colnames(closest_SV_by_SBS) <- c("SBS_chrom", "SBS_start", "SBS_end", "SBS_ref", "SBS_alt", "SBS_callers",
                                 "SBS_Sample_ID", "SBS_Mutation_Type", "SBS_Top_Signature",
                                 "SBS_Top_Signature_Probability", "SBS_Second_Signature", "SBS_Second_Signature_Probability",
                                 "SV_chrom", "SV_start", "SV_end", "SV_SVMERGE_ID", "cSV_labels_big_cat", "distance")


# only use etiologies of interest
if(etiology_classes_included == "APOBEC"){
  closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(SBS_Top_Signature == "SBS2" | SBS_Top_Signature == "SBS13")
}
if(etiology_classes_included == "clock_like"){
  closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(SBS_Top_Signature == "SBS1" | SBS_Top_Signature == "SBS5")
}
if(etiology_classes_included == "MMRd"){
  closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(SBS_Top_Signature == "SBS15" | SBS_Top_Signature == "SBS44" | SBS_Top_Signature == "SBS21")
}
if(etiology_classes_included == "HRD"){
  closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(SBS_Top_Signature == "SBS3")
}



# add SV class to closest SV data
closest_SV_by_SBS <- closest_SV_by_SBS %>% left_join(cSVc %>% dplyr::select(V7,cluster_size), by = c("SV_SVMERGE_ID" = "V7"))
closest_SV_by_SBS <- closest_SV_by_SBS[complete.cases(closest_SV_by_SBS),]



# remove rows with distance above 10Mb
closest_SV_by_SBS <- closest_SV_by_SBS %>% filter(distance < 1e6)



## get summary of distance span
boxplot(closest_SV_by_SBS$distance)

## initialize distance count data
breaks_n <- 1000
bins <- cut(seq(1,max(closest_SV_by_SBS$distance), breaks_n), breaks = seq(1,max(closest_SV_by_SBS$distance), breaks_n))[-1]
distance_counts <- data.frame(distance_bin = bins)


if(etiology_classes_included == "all"){
  # get distance bin counts per SBS signature
  SBS_sigs <- unique(closest_SV_by_SBS$SBS_Top_Signature)
  for(i in 1:length(SBS_sigs)){
    
    SBS_i <- cut(closest_SV_by_SBS[closest_SV_by_SBS$SBS_Top_Signature == SBS_sigs[i],"distance"], breaks = seq(1,max(closest_SV_by_SBS$distance),breaks_n))
    SBS_i <- as.data.frame(table(SBS_i))
    colnames(SBS_i) <- c("distance_bin", "counts")
    
    distance_counts <- distance_counts %>% left_join(SBS_i, by = "distance_bin")
    colnames(distance_counts)[i+1] <- SBS_sigs[i]
  }
}
if(etiology_classes_included != "all"){
  sv_classes <- unique(closest_SV_by_SBS$cSV_labels_big_cat)
  for(i in 1:length(sv_classes)){
    
    sv_class_i <- cut(closest_SV_by_SBS[closest_SV_by_SBS$cSV_labels_big_cat == sv_classes[i],"distance"], breaks = seq(1,max(closest_SV_by_SBS$distance),breaks_n))
    sv_class_i <- as.data.frame(table(sv_class_i))
    colnames(sv_class_i) <- c("distance_bin", "counts")
    
    distance_counts <- distance_counts %>% left_join(sv_class_i, by = "distance_bin")
    colnames(distance_counts)[i+1] <- sv_classes[i]
  }
}

if(etiology_classes_included == "all"){
  # merge SBS signatures with the same etiology
  colnames(distance_counts)
  distance_counts$APOBEC <- distance_counts[,"SBS2"]
  distance_counts$APOBEC <- distance_counts[,"APOBEC"] + distance_counts[,"SBS13"]
  distance_counts$clock_like <- distance_counts[,"SBS1"]
  distance_counts$clock_like <- distance_counts[,"clock_like"] + distance_counts[,"SBS5"]
  distance_counts$MMRd <- distance_counts[,"SBS15"]
  distance_counts$MMRd <- distance_counts[,"MMRd"] + distance_counts[,"SBS44"]
  distance_counts$MMRd <- distance_counts[,"MMRd"] + distance_counts[,"SBS21"]
  distance_counts$HRD <- distance_counts[,"SBS3"]
  
  
  
  closest_SV_by_SBS <- closest_SV_by_SBS %>% mutate(etiology = case_when(
    SBS_Top_Signature == "SBS2" | SBS_Top_Signature == "SBS13" ~ "APOBEC",
    SBS_Top_Signature == "SBS1" | SBS_Top_Signature == "SBS5" ~ "clock_like",
    SBS_Top_Signature == "SBS15" | SBS_Top_Signature == "SBS44" | SBS_Top_Signature == "SBS21" ~ "MMRd",
    SBS_Top_Signature == "SBS3" ~ "HRD",
  ))
}





# normalize counts
distance_counts_tmp <- mapply('/', distance_counts[,2:ncol(distance_counts)], colSums(distance_counts[,2:ncol(distance_counts)]))*100
distance_counts <- cbind.data.frame(1:nrow(distance_counts),distance_counts_tmp)
colnames(distance_counts)[1] <- "distance_bin"


# create control group by bootstrapping
distance_counts


fc <- function(d, i){
  return(mean(d[i]))
}
#turn off set.seed() if you want the results to vary
set.seed(626)
CI_low <- vector(length = nrow(distance_counts))
CI_high <- vector(length = nrow(distance_counts))
bootstrap_control <- vector(length = nrow(distance_counts))
for(i in 1:nrow(distance_counts)){
  
  if(sum(distance_counts[i,c(2:cols_included)]) == 0){
    CI_low[i] <- 0
    CI_high[i] <- 0
  }else{
    results <- boot(t(distance_counts[i,c(2:cols_included)]), fc, R=1000)
    
    # get bootstrap control
    bootstrap_control[i] <- results$t0
    
    # get 95% confidence interval
    CI_low[i] <- boot.ci(results, type="bca")$bca[,4]
    CI_high[i] <- boot.ci(results, type="bca")$bca[,5]
  }
  
}
distance_counts$control_mean_CI_low <- apply(as.matrix(distance_counts[,2:cols_included]), 1, function(x){mean(x)-1.96*sd(x)/sqrt(length(x))})
distance_counts$control_mean_CI_high <- apply(as.matrix(distance_counts[,2:cols_included]), 1, function(x){mean(x)+1.96*sd(x)/sqrt(length(x))})
distance_counts$bootstrap_CI_low <- CI_low
distance_counts$bootstrap_CI_high <- CI_high
distance_counts$bootstrap_control <- bootstrap_control


# view results
#plot(results)



# plot SBS distance to SV
#distance_counts_plot <- distance_counts[1:100,c(1:28,38)] %>% gather(-distance_bin,key=mut_sig, value = counts) # all individual signatures
if(etiology_classes_included == "all"){
  distance_counts_plot <- distance_counts[,c("distance_bin","APOBEC","clock_like","MMRd","HRD","bootstrap_control","bootstrap_CI_low","bootstrap_CI_high")] %>% gather(-distance_bin,-bootstrap_CI_low, -bootstrap_CI_high, key=mut_sig, value = counts) # for etiology based signatures
}
if(etiology_classes_included != "all"){
  distance_counts_plot <- distance_counts[,c("distance_bin","Deletion", "Complex unclassified", "Balanced translocation", 
                                             "Unbalanced translocation", "Local 2-jumps", "Balanced inversion", 
                                             "Tandem duplication", "Unbalanced inversion", "Trans plus", "Chromothripsis", 
                                             "Foldback", "Templated insertion", "Chromoplexy","bootstrap_control","bootstrap_CI_low","bootstrap_CI_high")] %>% gather(-distance_bin,-bootstrap_CI_low, -bootstrap_CI_high, key=sv_class, value = counts) # for etiology based signatures
}





if(etiology_classes_included == "all"){
  distance_counts_plot <- distance_counts_plot %>% group_by(mut_sig) %>% mutate(cumulative_sum_counts = cumsum(counts)) %>% ungroup()
  
  # only give CI for the control curve
  distance_counts_plot$bootstrap_CI_low <- ifelse(distance_counts_plot$mut_sig == "bootstrap_control", distance_counts_plot$bootstrap_CI_low, NA)
  distance_counts_plot$bootstrap_CI_high <- ifelse(distance_counts_plot$mut_sig == "bootstrap_control", distance_counts_plot$bootstrap_CI_high, NA)
}
if(etiology_classes_included != "all"){
  distance_counts_plot <- distance_counts_plot %>% group_by(sv_class) %>% mutate(cumulative_sum_counts = cumsum(counts)) %>% ungroup()
  
  distance_counts_plot$bootstrap_CI_low <- ifelse(distance_counts_plot$sv_class == "bootstrap_control", distance_counts_plot$bootstrap_CI_low, NA)
  distance_counts_plot$bootstrap_CI_high <- ifelse(distance_counts_plot$sv_class == "bootstrap_control", distance_counts_plot$bootstrap_CI_high, NA)
}


if(etiology_classes_included == "all"){
  ggplot(distance_counts_plot, aes(x=distance_bin, y=cumulative_sum_counts, color=as.factor(mut_sig))) +
    geom_ribbon(data=(distance_counts_plot %>% filter(!is.na(bootstrap_CI_low))), aes(ymin=cumulative_sum_counts-bootstrap_CI_low, ymax=cumulative_sum_counts+bootstrap_CI_high), alpha = 0.2, fill = "black") +
    geom_point() + geom_line() +
    scale_color_manual(values=c(APOBEC = "red", clock_like = "green", HRD = "purple", MMRd = "orange", bootstrap_control = "black")) +
    scale_x_continuous(trans='log10') + xlab("Distance between SBS and SV (kb)") + ylab("SBS proportion") +
    #geom_vline(xintercept=50, linetype="dashed", color = "red", size=1) +
    theme_classic() +
    theme(legend.position = "none") # turn off legend
  ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/SBS_SV_distance_etiology_curves.pdf", height = 7, width = 7) # all SV classes
}
if(etiology_classes_included != "all"){
  ggplot(distance_counts_plot, aes(x=distance_bin, y=cumulative_sum_counts, color=as.factor(sv_class))) +
    #geom_errorbar(aes(ymin=bootstrap_CI_low, ymax=bootstrap_CI_high), width=.1) +
    geom_ribbon(data=(distance_counts_plot %>% filter(!is.na(bootstrap_CI_low))), aes(ymin=cumulative_sum_counts-bootstrap_CI_low, ymax=cumulative_sum_counts+bootstrap_CI_high), alpha = 0.2, fill = "black") +
    geom_point() + geom_line() +
    scale_color_manual(values=c(get_cSV_colors(), `Complex unclassified` = "grey", bootstrap_control = "black")) +
    scale_x_continuous(trans='log10') + xlab("Distance between SBS and SV (kb)") + ylab("SV proportion") +
    #geom_vline(xintercept=50, linetype="dashed", color = "red", size=1) +
    theme_classic() +
    guides(color=guide_legend(override.aes=list(fill=NA)))
  ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/SBS_SV_association/",etiology_classes_included,"_SV_distance_etiology_curves.pdf"), height = 7, width = 7)
}

if(etiology_classes_included != "all"){
  distance_counts_plot <- distance_counts_plot %>% rename(mut_sig = sv_class)
  distance_counts_plot
}


### KS test: test if the distributions are different
# calculate the slope of the curves
distance_counts_plot <- distance_counts_plot %>% group_by(mut_sig) %>% mutate(slope = (cumulative_sum_counts - lag(cumulative_sum_counts))) %>% ungroup()
distance_counts_plot$slope <- ifelse(is.na(distance_counts_plot$slope),distance_counts_plot$cumulative_sum_counts,distance_counts_plot$slope)
distance_counts_plot$threshold_met <- FALSE
etiologies <- unique(distance_counts_plot$mut_sig)
threshold <- 0.1
for(i in 1:length(etiologies)){
  threshold_met <- FALSE
  j<-1

  while(!threshold_met){
    if(distance_counts_plot[distance_counts_plot$mut_sig == etiologies[i],"slope"][j,] < threshold){
      distance_counts_plot[distance_counts_plot$mut_sig == etiologies[i],"threshold_met"][j:sum(distance_counts_plot$mut_sig == etiologies[i]),] <- TRUE
      threshold_met <- TRUE
    }
    j <- j + 1
  }
  
}

points_included <- median((distance_counts_plot %>% group_by(mut_sig) %>% count(threshold_met))[c(1,3,5,7,9),] %>% pull(n)) # we use median to determine the number of points to be used
mean((distance_counts_plot %>% group_by(mut_sig) %>% count(threshold_met))[c(1,3,5,7,9),] %>% pull(n))



# etiology vs control
if(etiology_classes_included == "all"){
  etiology_type <- c("APOBEC","clock_like","HRD","MMRd")
  ks_res <- setNames(data.frame(matrix(ncol = 2, nrow = 4)), c("etiology", "p_value"))
}
if(etiology_classes_included == "APOBEC"){
  etiology_type <- distance_counts_plot %>% distinct(mut_sig) %>% pull()
  ks_res <- setNames(data.frame(matrix(ncol = 2, nrow = 14)), c("etiology", "p_value"))
}

for(i in 1:length(etiology_type)){
  p_value <- ks.test((distance_counts_plot %>% filter(mut_sig == "bootstrap_control") %>% dplyr::select(cumulative_sum_counts) %>% pull())[1:points_included],
          (distance_counts_plot %>% filter(mut_sig == etiology_type[i]) %>% dplyr::select(cumulative_sum_counts) %>% pull())[1:points_included],
          alternative = c("two.sided"))$p.value
  
  
  ks_res[i,] <- c(etiology_type[i], p_value) 
}

# multiple correction
options(scipen = 1)
ks_res$fdr <- p.adjust(ks_res$p_value, method = "fdr")













######################################################################
# contribution of the closest SV classes for each SBS signature
######################################################################


cSVc_classes_big <- unique(cSVc$cSV_labels_big_cat)
SV_class_contribution_per_SBS_sig <- closest_SV_by_SBS %>% group_by(SBS_Top_Signature) %>% count(cSV_labels_big_cat) # all signatures
#SV_class_contribution_per_SBS_sig <- closest_SV_by_SBS %>% group_by(etiology) %>% count(cSV_labels_big_cat) %>% rename(SBS_Top_Signature = etiology) # for etiology based signatures

cSV_big_cat_colors <- get_cSV_colors()

mut_count_per_sig <- (SV_class_contribution_per_SBS_sig %>% summarise(sum(n)))
mut_count_per_sig <- mut_count_per_sig[order(mut_count_per_sig$`sum(n)`, decreasing = TRUE),] 

SV_class_contribution_per_SBS_sig$SBS_signature <- factor(SV_class_contribution_per_SBS_sig$SBS_Top_Signature, levels = mut_count_per_sig$SBS_Top_Signature)

# plot stacked barplot
cSV_big_cat_colors <- c(cSV_big_cat_colors, `Complex unclassified` = "black")

ggplot(SV_class_contribution_per_SBS_sig, aes(fill=cSV_labels_big_cat, y=n, x=SBS_signature)) + 
  geom_bar(position="fill", stat="identity") + scale_fill_manual(values=cSV_big_cat_colors) + theme_classic()














