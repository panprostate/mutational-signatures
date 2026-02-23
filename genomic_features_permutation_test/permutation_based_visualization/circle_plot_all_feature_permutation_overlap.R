rm(list = ls())
source("../../aux_functions/label_cSVs.R")
library(tidyverse)
library(stringr)

load_features <- function(files, sv_colors, folder_name_w_chromHMM_folders){
    data <- setNames(data.frame(matrix(ncol = 6, nrow = 0)), c("sv_class","p_value","effect_size","fdr","bh","qvalue"))
    for(i in 1:length(files)){
        
        data_tmp <- read.table(files[i], sep = "\t", header = TRUE, stringsAsFactors = FALSE)
        
        data_tmp$feature <- str_split(dirname(files[i]), pattern = folder_name_w_chromHMM_folders, simplify = TRUE)[2]
        
        data <- rbind(data,data_tmp)
    }
    
    data <- data %>% dplyr::select(sv_class,p_value,qvalue,effect_size,feature)
    data <- data %>% rename(cSV_labels = sv_class)
    data <- label_big_cSV_categories(data)
    
    data$colors <- sv_colors[match(data$cSV_labels_big_cat, names(sv_colors))]
    
    
    return(data)
}

plot_circlePlot <- function(feature_data, sv_colors, xlabel, height, width, outFileName, adjust_dots_y_pos = .4){
    # plot (taken from correlations.R. Probably also implement clustering either inside or outside of function)
    ggplot(feature_data, aes(x=feature, y=cSV_labels)) +
        geom_point(shape= 16, aes(size=-log10(p_value), colour = effect_size)) +
        scale_color_gradient2(low="blue",high="red") +
        geom_text(aes(label = ifelse(qvalue < 0.05,".","")), size = 7, nudge_y = adjust_dots_y_pos) +
        theme(panel.background = element_blank()) +
        scale_fill_manual(values = sv_colors) +
        theme(axis.line = element_blank(),
              panel.grid.major.y = element_line(colour = "black", size = 0.05),
              axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
              axis.text.y = element_text(face="bold", color = sv_colors[rev(c(1,4,5,7,6,8,2,12,11,3,10,9))])) + # NB: color order has to be manually set (for big cat only plot) 
        xlab(xlabel) + ylab("SV class") +
    ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/all_features_visualization/", outFileName), height = height, width = width)
    
}


################################################################################
# genomic features (not included: chromHMM)
################################################################################


## load data
tarbs <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_ARBS_overlap/from_CR/TARBS/adj_p_values_cat.txt", sep = "\t", header = TRUE, as.is = TRUE)
fragileSites <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_fragileSites_overlap/from_CR/adj_p_values_cat.txt", sep = "\t", header = TRUE, as.is = TRUE)
replT_early <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_replTiming_overlap/from_CR/early/adj_p_values_cat.txt", sep = "\t", header = TRUE, as.is = TRUE)
replT_late <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_replTiming_overlap/from_CR/late/adj_p_values_cat.txt", sep = "\t", header = TRUE, as.is = TRUE)
highTranscribedGenes <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_transcription_overlap/from_CR/highTranscribedGenes/adj_p_values_cat.txt", sep = "\t", header = TRUE, as.is = TRUE)
PMD <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/cSV_PMD_overlap/from_CR/adj_p_values_cat.txt", sep = "\t", header = TRUE, as.is = TRUE)



# preprocess data
tarbs$feature <- "TARBS"
fragileSites$feature <- "fragileSites"
replT_early$feature <- "replT_early"
replT_late$feature <- "replT_late"
highTranscribedGenes$feature <- "highTranscribedGenes"
PMD$feature <- "PMD"



all_features <- rbind(tarbs,fragileSites,replT_early,replT_late,highTranscribedGenes,PMD)


all_features <- all_features %>% dplyr::select(sv_class,p_value,qvalue,effect_size,feature)
all_features <- all_features %>% dplyr::rename(cSV_labels = sv_class)
all_features <- label_big_cSV_categories(all_features)


# only use big SV categories
all_features <- all_features %>% filter(cSV_labels %in% c("Deletion", "Tandem duplication", "Balanced inversion",
                           "Unbalanced inversion", "Balanced translocation", "Unbalanced translocation",
                           "Chromoplexy", "Foldback", "Chromothripsis",
                           "Templated insertion", "Local 2-jumps", "Trans plus"))
  
# order SV classes according to two process types: cut-and-paste and copy-and-paste processes
all_features$cSV_labels <- factor(all_features$cSV_labels, levels = c("Templated insertion", "Local 2-jumps",
                                                                      "Trans plus",
                                                                      "Foldback", "Tandem duplication",
                                                                      "Chromothripsis", "Chromoplexy", "Balanced translocation",
                                                                      "Unbalanced translocation", "Balanced inversion",
                                                                      "Unbalanced inversion","Deletion"
                                                                      ))


sv_colors <- get_cSV_colors()

all_features$colors <- sv_colors[match(all_features$cSV_labels_big_cat, names(sv_colors))]


    
all_features$feature <- factor(all_features$feature, levels = c("TARBS", "fragileSites",
                                                                "highTranscribedGenes","replT_early", "replT_late",
                                                                "PMD"))



# save plot
plot_circlePlot(all_features, sv_colors, "Genomic feature", "circlePlot_allFeatures_big_SV_cat.pdf", height = 4.5, width = 4.7, adjust_dots_y_pos = .37)





################################################################################
# TAD chromHMM clusters (10 states)
################################################################################

#### 3 clusters

## load chromHMM data

# single chromHMM
files <- dir("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/tad_chromHMM/from_CR/permutation/all_10_states/3_clusters", recursive=TRUE, full.names=TRUE, pattern="adj_p_values_cat.txt")

sv_colors <- get_cSV_colors()

tad_chromHMM_clusters <- load_features(files, sv_colors, "3_clusters/")


# reformat feature label
tad_chromHMM_clusters$feature <- paste0("    ",str_split(tad_chromHMM_clusters$feature, pattern = "cluster", simplify = TRUE)[,2])

plot_circlePlot(tad_chromHMM_clusters, sv_colors,"TAD chromHMM cluster", "circlePlot_TAD_chromHMM_3_clusters_all_10_states.pdf", height = 9, width = 6, adjust_dots_y_pos = 0.22)


################################################################################
# TAD chromHMM clusters (prostate specific)
################################################################################

#### 3 clusters

## load chromHMM data

# single chromHMM
files <- dir("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/tad_chromHMM/from_CR/permutation/prostate_specific_states/3_clusters", recursive=TRUE, full.names=TRUE, pattern="adj_p_values_cat.txt")

sv_colors <- get_cSV_colors()

tad_chromHMM_clusters <- load_features(files, sv_colors, "3_clusters/")


# reformat feature label
tad_chromHMM_clusters$feature <- paste0("    ",str_split(tad_chromHMM_clusters$feature, pattern = "cluster", simplify = TRUE)[,2])

plot_circlePlot(tad_chromHMM_clusters, sv_colors,"TAD chromHMM cluster", "circlePlot_TAD_chromHMM_3_clusters_prostate_specific.pdf", height = 9, width = 6, adjust_dots_y_pos = 0.22)

tad_chromHMM_clusters %>% filter(feature == "    3")

#### 6 clusters

## load chromHMM data

# single chromHMM
files <- dir("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/tad_chromHMM/from_CR/permutation/prostate_specific_states/6_clusters", recursive=TRUE, full.names=TRUE, pattern="adj_p_values_cat.txt")

sv_colors <- get_cSV_colors()

tad_chromHMM_clusters <- load_features(files, sv_colors, "6_clusters/")


# reformat feature label
tad_chromHMM_clusters$feature <- paste0("    ",str_split(tad_chromHMM_clusters$feature, pattern = "cluster", simplify = TRUE)[,2])

plot_circlePlot(tad_chromHMM_clusters, sv_colors,"TAD chromHMM cluster", "circlePlot_TAD_chromHMM_6_clusters_prostate_specific.pdf", height = 9, width = 6, adjust_dots_y_pos = 0.22)


################################################################################
# TAD chromHMM clusters (non-prostate specific)
################################################################################

#### 3 clusters

## load chromHMM data

# single chromHMM
files <- dir("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/tad_chromHMM/from_CR/permutation/non_prostate_specific_states/3_clusters", recursive=TRUE, full.names=TRUE, pattern="adj_p_values_cat.txt")

sv_colors <- get_cSV_colors()

tad_chromHMM_clusters <- load_features(files, sv_colors, "3_clusters/")


# reformat feature label
tad_chromHMM_clusters$feature <- paste0("    ",str_split(tad_chromHMM_clusters$feature, pattern = "cluster", simplify = TRUE)[,2])

plot_circlePlot(tad_chromHMM_clusters, sv_colors,"TAD chromHMM cluster", "circlePlot_TAD_chromHMM_3_clusters_non_prostate_specific.pdf", height = 9, width = 6, adjust_dots_y_pos = 0.22)



#### 6 clusters

## load chromHMM data

# single chromHMM
files <- dir("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/cSV_overlap_analyses/permutation_based/tad_chromHMM/from_CR/permutation/non_prostate_specific_states/6_clusters", recursive=TRUE, full.names=TRUE, pattern="adj_p_values_cat.txt")

sv_colors <- get_cSV_colors()

tad_chromHMM_clusters <- load_features(files, sv_colors, "6_clusters/")


# reformat feature label
tad_chromHMM_clusters$feature <- paste0("    ",str_split(tad_chromHMM_clusters$feature, pattern = "cluster", simplify = TRUE)[,2])

plot_circlePlot(tad_chromHMM_clusters, sv_colors,"TAD chromHMM cluster", "circlePlot_TAD_chromHMM_6_clusters_non_prostate_specific.pdf", height = 9, width = 6, adjust_dots_y_pos = 0.22)



