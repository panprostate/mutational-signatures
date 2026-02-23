################################################################################
## This script documents the testing of mutational processes assignment
## to each PPCG sample 
## Started: 16/07/25
## Updated: 29/12/25
##
## I know which are the dominant IFM assigned to each sample. I am going to repeat the 
## process by removing one signature each time
################################################################################

### LIBRARIES
rm(list=ls(all=TRUE))

library(this.path)
library(data.table)
library(QDNAseq)
library(GenomicRanges)
library(foreach)
library(doMC)
library(YAPSA)
library(dplyr)
library(ggthemes)
library(ComplexHeatmap)
library(lemon)
library(ggpubr)
library(survival)
library(survminer)
library(ggrepel)
library(readr)
library(tidyr)
library(purrr)
library(tibble)
library(ggplot2)

### PATHS
BASE=dirname(this.path())
INPUT_DIR=file.path(dirname(BASE),"input_data")
# Create directories for outputs
OUTPUT_DIR=file.path(dirname(BASE),"outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(OUTPUT_DIR,"plots")
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)


### PLOTTING THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(linewidth = 0.5), 
             axis.ticks = element_line(linewidth = 0.5),
             axis.ticks.length = unit(.1, "cm"))


### LOAD FILES
# Main table with signature activities
PPCG.TABLE = read.table(file.path(INPUT_DIR,"ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
# Only samples included in clustering => these have all signature types extracted
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$CIN.cluster_id!="",] #521 samples

# Table with IMF assignments
CLUSTER.ASSIGN=readRDS(paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds"))


### TEST CLUSTER STABILITY AFTER REMOVING EACH SIGNATURE
signatures=colnames(PPCG.TABLE)[c(104:123,144:153,48:53,27:34)]

dfClustStability=as.data.frame(do.call(rbind,lapply(signatures,function(sig){
    print(sig)
    sigs=signatures[signatures!=sig]
    
    ## 1. Definitions of mutational processes
    dfDEFS = do.call(rbind,lapply(unique(PPCG.TABLE$CIN.cluster_id), function(thisClust){
        defs = PPCG.TABLE[PPCG.TABLE$CIN.cluster_id==thisClust,sigs]
        defs = colMeans(defs)
        names(defs) = gsub("_prop","",names(defs))
        return(defs)
    }))
    row.names(dfDEFS)=unique(PPCG.TABLE$CIN.cluster_id)
    
    ## 2. Activities of individual signatures 
    EXPS = as.matrix(PPCG.TABLE[,sigs])
    row.names(EXPS) = PPCG.TABLE$WGS_AssayID
    colnames(EXPS) = colnames(dfDEFS)
    
    ## 3. Quantify IMF activities
    set.seed(1234)
    V = t(as.matrix(EXPS))
    W = dfDEFS
    
    # Sanity check signature matrix
    if(nrow(W) < ncol(W)) W = t(W)
    
    # Check order of components and fix if necessary
    if(!identical(rownames(W), rownames(V))) {
        W = W[match(rownames(V), rownames(W)), ]
    }
    
    # YAPSA
    Hraw = as.matrix(LCD(in_mutation_catalogue_df = V, in_signatures_df = W, in_per_sample_cutoff = 0))
    H = t(apply(Hraw, 2, function(x) x/sum(x)))
    
    # Max activity
    dfIMF = as.data.frame(cbind(row.names(H),H))
    colnames(dfIMF)[1] = "WGS_AssayID"
    dfIMF[,2:9]=sapply(2:9, function(x) as.numeric(dfIMF[,x]))
    dfIMF$new.max.clust <- sapply(1:nrow(H), function(thisSamp) {
        vals <- H[thisSamp, ]
        max   <- names(which.max(vals))
        return(max)
    })

    ## 4. Concordance stats
    dfIMF=left_join(dfIMF,CLUSTER.ASSIGN[,c(1,10)],by="WGS_AssayID")

    dfIMF$Concordance=dfIMF$new.max.clust==dfIMF$max.clust
    dfIMF$Concordance=factor(dfIMF$Concordance,levels = c("FALSE","TRUE"))
    dfIMF$new.max.clust=factor(dfIMF$new.max.clust,
                               levels = c("IMF1","IMF2","IMF3","IMF4",
                                                              "IMF5","IMF6","IMF7","IMF8"),
                               labels = paste0("IMF",1:8))
    stats=dfIMF%>%group_by(Concordance,new.max.clust,.drop = F)%>%summarise(n=n())
    stats$freq=NA
    for(c in unique(stats$new.max.clust)){stats$freq[stats$new.max.clust==c]=stats$n[stats$new.max.clust==c]/sum(stats$n[stats$new.max.clust==c])}
    stats$Sig_excluded=gsub("_prop","",sig)
    return(stats)
})))


dfClustStability$Sig_excluded=factor(dfClustStability$Sig_excluded, levels = gsub("_prop","",signatures))
pdf(file=paste0(PLOTS_DIR, "/SuppFig31_BarPlot_Assignment_Stability_Clusters_cluster.pdf"), width = 180/25.4, height = 200/25.4)
p=ggplot(dfClustStability, aes(x = Sig_excluded, y = freq, fill = Concordance)) +
    geom_bar(stat = "identity") +
    facet_wrap(~new.max.clust, ncol = 2) +
    xlab("Mutational signature removed") + ylab("Frequency of samples (%)") +
    labs(title="",
         subtitle = "IMF assignment stability after removing a signature")+
    theme(text = element_text(size = 7),
          axis.text = element_text(size = 6),
          axis.line = element_line(size = 0.5),
          axis.ticks = element_line(size = 0.5),
          axis.ticks.length = unit(.1, "cm"),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
print(p)
dev.off()

#### END OF THE SCRIPT ! #######################################################