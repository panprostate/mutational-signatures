rm(list = ls())
source("../aux_functions/label_cSVs.R")
library(tidyverse)
library(googlesheets4)

dataType <- "PPCG_primary"


make_stacked_barplot_sample_level <- function(cSVc, level_type, TDP_samples, outDir, nrOfVisibleSamples = 100, simple_plot = FALSE){
  if(FALSE){ # for testing purposes
    level_type <- "SV"
    TDP_samples <- TDP_samples
    nrOfVisibleSamples <- 100
  }
  
  
  #### make overall cSV categories
  cSVc <- label_big_cSV_categories(cSVc)
  
  # remove unused cSV
  cSVc <- cSVc %>% filter(!(cSVc$cSV_labels_big_cat %in% c("Other", "Complex unclassified")))
  
  
  if(simple_plot){
    data_stackedBarplot <- cSVc %>%
      group_by(tumour) %>%
      count(simple_SV_cat) %>% ungroup() %>% spread(simple_SV_cat,n)
  }
  else{
    # SV level barplot
    if(level_type == "SV"){
      data_stackedBarplot <- cSVc %>%
        group_by(tumour) %>%
        count(cSV_labels_big_cat) %>% ungroup() %>% spread(cSV_labels_big_cat,n)
    }
    
    # event level barplot
    if(level_type == "event"){
      data_stackedBarplot <- cSVc %>%
        distinct(V13, .keep_all = TRUE) %>%
        group_by(tumour) %>%
        count(cSV_labels_big_cat) %>% ungroup() %>% spread(cSV_labels_big_cat,n)
    }
  }
  
  data_stackedBarplot <- as.data.frame(data_stackedBarplot)
  colnames(data_stackedBarplot)[1] <- "sample"
  rownames(data_stackedBarplot) <- data_stackedBarplot$sample 
  
  # convert NAs to 0
  data_stackedBarplot[is.na(data_stackedBarplot)] <- 0

  
  
  
  # count number of SV/cSV so that we can order the x-axis
  SV_contr_ordered_donors <- names(sort(rowSums(data_stackedBarplot %>% dplyr::select(-sample)), decreasing = TRUE))
  
  
  data_stackedBarplot$sample <- factor(data_stackedBarplot$sample, levels = SV_contr_ordered_donors)
  top_samples <- levels(data_stackedBarplot$sample)[1:nrOfVisibleSamples] # take topX samples & remove levels
  
  
  data_stackedBarplot <- data_stackedBarplot %>% filter(sample %in% top_samples) %>% gather("variable", "value", -sample)
  
  if(simple_plot){
    data_stackedBarplot$variable <- factor(data_stackedBarplot$variable, level = c("small_simple_SV", "small_complex_SV", "large_complex_SV"))
  }
  else{
    data_stackedBarplot$variable <- factor(data_stackedBarplot$variable, level = c("Deletion", "Tandem duplication",
                                                                                   "Unbalanced translocation", "Balanced translocation",
                                                                                   "Unbalanced inversion", "Balanced inversion",
                                                                                   "Foldback",
                                                                                   "Trans plus", "Chromoplexy", "Templated insertion",
                                                                                   "Local 2-jumps", "Chromothripsis", "sample"))
  }
  
  
  # format TDP samples to fit plot data
  data_stackedBarplot[data_stackedBarplot$sample %in% TDP_samples$sample,"TDP"] <- "*"
  data_stackedBarplot[is.na(data_stackedBarplot$TDP),"TDP"] <- ""
  
  
  
  
  
  # remove TDP duplicates (for each stacked bar col, only keep one for visual labelling)
  data_stackedBarplot[duplicated(data_stackedBarplot[,c("sample", "TDP")]),"TDP"] <- ""
  
  data_stackedBarplot %>% filter(TDP == "*")
  
  if(simple_plot){
    ggplot(data_stackedBarplot, aes(fill=variable, y=value, x=sample)) + 
      geom_bar(position="stack", stat="identity") + ylab("SV counts") + labs(fill = "SV / complex SV") +
      geom_text(aes(label = TDP, y=-20), size=8) +
      theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
      scale_fill_manual(values=c("grey80", "grey45", "black")) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black"))
    #theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    #      panel.background = element_blank(), axis.line = element_line(colour = "black"), legend.position = "none") # no legend
    ggsave(outDir, width = 20, height = 8)
  }
  else{
    if(level_type == "SV"){
      ggplot(data_stackedBarplot, aes(fill=variable, y=value, x=sample)) + 
        geom_bar(position="stack", stat="identity") + ylab("SV counts") + labs(fill = "SV / complex SV") +
        geom_text(aes(label = TDP, y=-20), size=8) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
        scale_fill_manual(values=get_cSV_colors()) +
        #theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        #      panel.background = element_blank(), axis.line = element_line(colour = "black"))
        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
              panel.background = element_blank(), axis.line = element_line(colour = "black"),
              axis.text.x = element_blank(),axis.ticks.x = element_blank(), axis.title = element_text(size = 22), axis.text = element_text(size = 18), legend.position = "none") # no legend
      ggsave(outDir, width = 20, height = 8)
    }
    if(level_type == "event"){
      ggplot(data_stackedBarplot, aes(fill=variable, y=value, x=sample)) + 
        geom_bar(position="stack", stat="identity") + ylab("Event counts") + labs(fill = "SV / complex SV") +
        geom_text(aes(label = TDP, y=-20), size=8) +
        theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
        scale_fill_manual(values=get_cSV_colors()) +
        theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
              panel.background = element_blank(), axis.line = element_line(colour = "black"))
      ggsave(outDir, width = 20, height = 8)
    }
  }
  
  
  return(data_stackedBarplot)
  
}




# load data
PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1E-zw1_-AQCX71ZKCRrGRE8WkpQ93f50Ax4KR4eUx3bc/edit#gid=0", sheet = "Current_20240410", na = c("NA", "nan"))
cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)
TDP_samples <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/TDPsamples.txt", header = TRUE, as.is = TRUE, sep = "\t")
DP_samples <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/TDP/DPsamples.txt", header = TRUE, as.is = TRUE, sep = "\t")

# preprocess data

# filter: include unique tumours only and samples with cSV complete
PPCG_feature_chart <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE & cSV == TRUE)

# get unique PPCG primary samples (including samples with 0 SVs)
PPCG_samples <- PPCG_feature_chart %>% pull(WGS_AssayID)

########################################################################################
# make stacked barplot with SV types for cSV figure
########################################################################################
### get statistics for manuscript: Number and percentages of SVs in topX samples attributed to
barplot_data <- make_stacked_barplot_sample_level(cSVc = cSVc, level_type = "SV", TDP_samples = TDP_samples, outDir = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/PPCG_primary_stackedBarplot_perSV_w_TDP.pdf", nrOfVisibleSamples = 150)
#barplot_data <- make_stacked_barplot_sample_level(cSVc = cSVc, level_type = "SV", TDP_samples = DP_samples, outDir = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_summaryStats/PPCG_primary/PPCG_primary_stackedBarplot_perSV_w_DP.pdf", nrOfVisibleSamples = 120)




##################################################
# SV & cSV jitterplot (sample count)
##################################################
library(scales)

plot_boxplots_event_count_per_sample <- function(cSV_data, SV_type, outDir, includeZeroCount = TRUE){
  if(FALSE){ # for testing
    cSV_data <- cSVc
    #SV_type <- "simpleSV"
    SV_type <- "cSV"
    includeZeroCount <- TRUE
  }
  
  cSV_colors <- get_cSV_colors()
  cSV_data <- label_big_cSV_categories(cSV_data)
  
  if(SV_type == "simpleSV"){
    SV_types <- c("Deletion", "Tandem duplication",
                  "Unbalanced inversion", "Balanced inversion",
                  "Unbalanced translocation", "Balanced translocation")
    
    
  }
  if(SV_type == "cSV"){
    SV_types <- c("Chromothripsis","Foldback",
                  "Templated insertion chain", "Templated insertion cycle", "Templated insertion bridge",
                  "Chromoplexy chain", "Chromoplexy cycle",
                  "l2j Dup-InvDup", "l2j Loss-InvDup", "l2j Dup-Trp-Dup",
                  "Trans + fb", "Trans + dup", "Trans + ins")
    
  }
  
  SV_boxplot_data_tmp <- cSV_data %>% filter(cSV_labels %in% SV_types) %>% 
    distinct(V13, .keep_all = TRUE) %>% 
    group_by(tumour,cSV_labels_big_cat) %>% 
    count(cSV_labels) %>% ungroup()
  
  if(includeZeroCount){ # make data that has all possible counts for each SV class (zero count included)
    samples <- unique(cSVc$tumour)
    
    # add samples that does not have any SVs (not included in the cSVc data)
    #samples <- c(samples, samples_w_0_SVs)
    samples <- PPCG_samples
    
    if(SV_type == "simpleSV"){
      SV_boxplot_data <- data.frame(tumour = as.vector(t(replicate(6, samples))),
                                    cSV_labels = SV_types,
                                    cSV_labels_big_cat = SV_types, stringsAsFactors = FALSE)
    }
    if(SV_type == "cSV"){
      SV_boxplot_data <- data.frame(tumour = as.vector(t(replicate(13, samples))),
                                    cSV_labels = SV_types,
                                    cSV_labels_big_cat = c("Chromothripsis","Foldback",
                                                           "Templated insertion", "Templated insertion", "Templated insertion",
                                                           "Chromoplexy", "Chromoplexy",
                                                           "Local 2-jumps", "Local 2-jumps", "Local 2-jumps",
                                                           "Trans plus", "Trans plus", "Trans plus"), stringsAsFactors = FALSE)
    }
    
    
    # merge SV_boxplot_data_tmp to SV_boxplot_data
    SV_boxplot_data <- SV_boxplot_data %>% left_join(SV_boxplot_data_tmp %>% dplyr::select(-cSV_labels_big_cat), c("tumour", "cSV_labels"))
    SV_boxplot_data[is.na(SV_boxplot_data$n),"n"] <- 0
    
  }else{ # make data that only contains samples with at least one count of 
    SV_boxplot_data <- SV_boxplot_data_tmp
  }
  
  
  
  
  
  SV_boxplot_data <- SV_boxplot_data %>% mutate(SV_types_for_coloring = cSV_labels_big_cat)
  if(FALSE){
    if(SV_type == "simpleSV"){
      SV_boxplot_data <- SV_boxplot_data %>% mutate(SV_types_for_coloring = cSV_labels)
    }
    if(SV_type == "cSV"){
      SV_boxplot_data <- SV_boxplot_data %>% mutate(SV_types_for_coloring = cSV_labels_big_cat)
    }
  }
  
  
  # templated insertion cycle outlier sample counts
  SV_boxplot_data %>% filter(cSV_labels == "Templated insertion cycle" & n > 10)
  
  # order categories
  if(SV_type == "simpleSV"){
    SV_boxplot_data[SV_boxplot_data$n == 0,"n"] <- 0.5 # change 0 -> 0.5 due to log scaling
    
    SV_boxplot_data$cSV_labels <- factor(SV_boxplot_data$cSV_labels , levels=SV_types)
    
    
    
    p <- ggplot(SV_boxplot_data, aes(x=cSV_labels, y=n, fill=SV_types_for_coloring, color=SV_types_for_coloring)) +
      geom_jitter(height = 0, size = 0.7) +
      #geom_boxplot(outlier.shape = NA, alpha = 0.1) + # FOR SOME REASON THIS DOESN'T WORK ANYMORE (DOESN'T GIVE VALUES ON THE Y-AXIS)
      #scale_y_log10(breaks = trans_breaks("log10", function(x) 10^x),
      #                               labels = trans_format("log10", math_format(10^.x))) +
      #annotation_logticks(sides = "l") +
      scale_y_continuous(trans='log10') +
      scale_fill_manual(values=get_cSV_colors()) + scale_color_manual(values=get_cSV_colors()) +
      theme_classic() + theme(axis.text.x = element_text(size=13,angle = 90, vjust = 0.5, hjust=1),
                         axis.text.y = element_text(size=13),
                         axis.title = element_text(size=15), legend.position="none") +
      xlab("Simple SVs") + ylab("Event count per sample")
    p 
    ggsave(outDir, width = 4, height = 6)
  }
  if(SV_type == "cSV"){
    SV_boxplot_data$cSV_labels <- factor(SV_boxplot_data$cSV_labels , levels=SV_types)
    
    p <- ggplot(SV_boxplot_data, aes(x=cSV_labels, y=n, fill=SV_types_for_coloring, color=SV_types_for_coloring)) +
      #geom_boxplot(outlier.shape = NA, alpha = 0.1) +
      scale_fill_manual(values=get_cSV_colors()) + scale_color_manual(values=get_cSV_colors()) +
      theme_classic() + theme(axis.text.x = element_text(size=13,angle = 90, vjust = 0.5, hjust=1),
                         axis.text.y = element_text(size=13),
                         axis.title = element_text(size=15), legend.position="none") +
      xlab("Complex SVs") + ylab("Event count per sample") + geom_jitter(height = 0, size = 0.7)
    p
    ggsave(outDir, width = 4, height = 6)
  }
  
  
}


#### simple SV
plot_boxplots_event_count_per_sample(cSVc, "simpleSV", paste0("../results/plots/cSV_summaryStats/",dataType,"/",dataType,"_boxplot_simpleSVs.pdf"))
  
#### cSV
plot_boxplots_event_count_per_sample(cSVc, "cSV", paste0("../results/plots/cSV_summaryStats/",dataType,"/",dataType,"_boxplot_cSVs.pdf"))



########################################################################################
# make oncoprint and colored barplot for oncoprint
########################################################################################

# make new column sample_w_cSV, that labels the presence of each type of SV/cSV for each sample (each row contains unique SV/cSV per sample)
samples_w_cSV <- cSVc %>% mutate(sample_w_cSV = paste0(V18,":",tumour)) %>% distinct(sample_w_cSV, .keep_all = TRUE)




# count total cSV events
event_level_summary_collapsed <- as.data.frame(table(samples_w_cSV$cSV_labels), stringsAsFactors = FALSE)



# remove simple SVs as well as complex unclassified and other weirdly defined complex SVs
event_level_summary_collapsed <- event_level_summary_collapsed[event_level_summary_collapsed$Var1 %in%
                                                                 c("Chromoplexy chain", "Chromoplexy cycle", "Chromothripsis",
                                                                   "l2j Dup-InvDup", "l2j Dup-Trp-Dup", "l2j Loss-InvDup",
                                                                   "Templated insertion bridge", "Templated insertion chain", "Templated insertion cycle",
                                                                   "Trans + dup", "Trans + fb", "Trans + ins", "Foldback"),]

# calculate relvative occurences
event_level_summary_collapsed$Percentage <- event_level_summary_collapsed$Freq / length(PPCG_samples)*100


# get overall cSV classes
event_level_summary_collapsed <- event_level_summary_collapsed %>% dplyr::rename(cSV_labels = Var1)
event_level_summary_collapsed <- label_big_cSV_categories(event_level_summary_collapsed)


# round percentage to fit with the oncoprint plot & order categories according to oncoprint
# NB: (remember to always look at the order when updating data)
event_level_summary_collapsed$Percentage <- round(event_level_summary_collapsed$Percentage)
event_level_summary_collapsed$cSV_labels <- factor(event_level_summary_collapsed$cSV_labels, levels = rev(c("Chromothripsis", "Foldback","Trans + ins",
                                                                                                            "Chromoplexy cycle", "l2j Loss-InvDup", "Templated insertion chain",
                                                                                                            "Templated insertion bridge",
                                                                                                            "Chromoplexy chain", "l2j Dup-InvDup",
                                                                                                            "Templated insertion cycle", "Trans + fb", "l2j Dup-Trp-Dup",
                                                                                                            "Trans + dup")))




if(TRUE){
  # ordered according percentage
  if(dataType == "PPCG_primary"){
    #p <- ggplot(data=event_level_summary_collapsed, aes(x=reorder(cSV_labels, Percentage), y=Percentage, fill = cSV_labels_big_cat)) +
    p <- ggplot(data=event_level_summary_collapsed, aes(x=cSV_labels, y=Freq, fill = cSV_labels_big_cat)) +
      geom_bar(stat="identity", width=.8) + coord_flip()+
      scale_fill_manual(values=get_cSV_colors()) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black"),
            axis.title.y=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks.y=element_blank())
      #ggtitle("PPCG primary patient samples with complex SV") + xlab("Complex SV")
    #theme_bw() + ggtitle("PPCG primary patient samples with complex SV") + xlab("Complex SV")
    p
    ggsave("../results/plots/cSV_summaryStats/PPCG_primary/PPCG_cSV_presence_per_sample.pdf", height = 7, width = 7)
  }
  if(dataType == "combimet_all"){
    p <- ggplot(data=chain_level_summary_collapsed, aes(x=reorder(cSV_labels, Percentage), y=Percentage, fill = cSV_labels_big_cat)) +
      geom_bar(stat="identity") + coord_flip()+
      scale_fill_manual(values=get_cSV_colors()) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(), axis.line = element_line(colour = "black")) +
      ggtitle("Combimet primary patient samples with complex SV") + xlab("Complex SV")
    #theme_bw() + ggtitle("Combimet primary patient samples with complex SV") + xlab("Complex SV")
    p
    ggsave("../results/plots/cSV_summaryStats/combimet/combimet_cSV_presence_per_sample.pdf", height = 7, width = 7)
  }
}

#### oncoprint
# ref: https://bioconductor.riken.jp/packages/3.4/bioc/vignettes/ComplexHeatmap/inst/doc/s8.oncoprint.html


# convert cSV into a matrix with samples as col and cSV as rows
data_oncoprint <- setNames(data.frame(matrix(ncol = length(PPCG_samples), nrow = nrow(event_level_summary_collapsed))), PPCG_samples)
rownames(data_oncoprint) <- event_level_summary_collapsed$cSV_labels
for(i in 1:nrow(event_level_summary_collapsed)){
  for(j in 1:ncol(data_oncoprint)){
    #i<-3
    #j<-874
    if(nrow(samples_w_cSV[samples_w_cSV$cSV_labels == rownames(data_oncoprint)[i] & samples_w_cSV$tumour == colnames(data_oncoprint)[j],]) > 0){
      data_oncoprint[i,j] <- "MUT;"
    }else{data_oncoprint[i,j] <- "  "}
  }
}





# plot oncoprint
library(ComplexHeatmap)
# correct R library: .libPaths(c(.libPaths(),"/Library/Frameworks/R.framework/Resources/library/"))


alter_fun = list(
  background = function(x, y, w, h) {
    grid.rect(x, y, w-unit(0.5, "mm"), h-unit(0.5, "mm"), gp = gpar(fill = "#CCCCCC", col = NA))
  },
  MUT = function(x, y, w, h) {
    grid.rect(x, y, w-unit(0.5, "mm"), h-unit(0.5, "mm"), gp = gpar(fill = c("red"), col = NA))
  }
)

col = c("MUT" = "red")

## plotting
if(dataType == "PPCG_primary"){
    outDir <- "../results/plots/cSV_summaryStats/PPCG_primary/PPCG_primary_cSV_oncoprint.pdf"
    column_title <- "PPCG primary patient samples with complex SVs"
}
if(dataType == "combimet"){
  outDir <- "../results/plots/cSV_summaryStats/combimet/combimet_cSV_oncoprint.pdf"
  column_title <- "Combimet patient samples with complex SVs"
}
pdf(outDir, width = 15, height = 5)
oncoPrint(data_oncoprint, get_type = function(x) strsplit(x, ";")[[1]],
          alter_fun = alter_fun, col = col,
          column_title = column_title,
          heatmap_legend_param = list(title = "Alternations", at = c("AMP", "HOMDEL", "MUT"), 
                                      labels = c("Amplification", "Deep deletion", "Mutation")))
dev.off()



###############################################################
# make simple_SV_class_count.txt andcomplex_SV_class_count.txt
# containing simple and complex SV count per sample
###############################################################
cSVc <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", sep = "\t", header = TRUE, as.is = TRUE)

# remove other
cSVc <- cSVc %>% filter(cSV_labels_big_cat != "Other")
cSVc %>% distinct(cSV_labels_big_cat) %>% pull() # show distinct SV classes

write.table(cSVc %>% filter(cSV_labels_big_cat %in% c("Balanced inversion", "Unbalanced translocation", "Deletion", "Tandem duplication", "Unbalanced inversion", "Balanced translocation")) %>% group_by(tumour,cSV_labels_big_cat) %>% summarise(count = n()) %>% spread(key = cSV_labels_big_cat, value = count) %>% ungroup(),
            "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/simple_SV_class_count.txt", quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")

write.table(cSVc %>% filter(cSV_labels_big_cat %in% c("Complex unclassified", "Local 2-jumps", "Chromothripsis", "Trans plus", "Chromoplexy", "Templated insertion", "Foldback")) %>% group_by(tumour,cSV_labels_big_cat) %>% summarise(count = n()) %>% spread(key = cSV_labels_big_cat, value = count) %>% ungroup(),
            "/Users/gdn417/Documents/PhD/PPCG/genomicFeatures/sampleStats/complex_SV_class_count.txt", quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")


