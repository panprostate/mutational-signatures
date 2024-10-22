################################################################################
## This script documents the assignment of mutational processes (clusters) 
## to each PPCG sample 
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

### PATHS
BASE=dirname(this.path())
# Create directories for outputs
OUTPUT_DIR=file.path(BASE,"outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(BASE,"plots")
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)


### FUNCTIONS
softmax <- function(par){
    n.par <- length(par)
    par1 <- sort(par, decreasing = TRUE)
    Lk <- par1[1]
    for (k in 1:(n.par-1)) {
        Lk <- max(par1[k+1], Lk) + log1p(exp(-abs(par1[k+1] - Lk))) 
    }
    val <- exp(par - Lk)
    return(val)
}

pair_manhattan<-function(x, y, id){
    manhattan=sum(abs(x - y),na.rm=TRUE)
    return(manhattan)
}

### PLOTTING THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(linewidth = 0.5), 
             axis.ticks = element_line(linewidth = 0.5),
             axis.ticks.length = unit(.1, "cm"))


### LOAD FILES
# Main table with signatures & clusters
PPCG.TABLE = read.table(file.path(BASE,"data","ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
# Only samples included in clustering => these have all signature types extracted
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$cluster_id),] #521 samples


################################################################################
#### 1. DEFINE MUTATIONAL PROCESSES ############################################

dfDEFS = do.call(rbind,lapply(unique(PPCG.TABLE$cluster_id), function(thisClust){
    sigs = PPCG.TABLE[PPCG.TABLE$cluster_id==thisClust,c(97:116,137:146,45:50,24:31)]
    sigs = colMeans(sigs)
    names(sigs) = gsub("_prop","",names(sigs))
    return(sigs)
}))
row.names(dfDEFS)=unique(PPCG.TABLE$cluster_id)

# Plot
DEFS=dfDEFS/rowSums(dfDEFS)
png(file=paste0(PLOTS_DIR, "/Heatmap_Definitions_MutProcesses.png"), width = 15, height = 6, units = "in", res = 300)
Heatmap(DEFS, column_title = "Mutational processes definitions", cluster_rows = TRUE, cluster_columns = FALSE,
        cell_fun = function(j, i, x, y, width, height, fill) {
            grid.text(sprintf("%.2f", DEFS[i, j]), x, y, gp = gpar(fontsize = 6))
        })
dev.off()


#### 2. ASSIGN MUTATIONAL PROCESSES ############################################

EXPS = as.matrix(PPCG.TABLE[,c(97:116,137:146,45:50,24:31)])
row.names(EXPS) = PPCG.TABLE$WGS_AssayID

## Manhattan distances
dists<-do.call(rbind,lapply(1:nrow(EXPS), function(thisSamp){
    lsa::cosine(EXPS[thisSamp,],t(dfDEFS))
}))
row.names(dists)<-row.names(EXPS)
colnames(dists)<-row.names(dfDEFS)

## Probabilities
probs<-do.call(rbind,lapply(1:nrow(dists), function(thisSamp){
    probs=softmax(dists[thisSamp,])
}))
row.names(probs)<-row.names(dists)
saveRDS(probs,paste0(OUTPUT_DIR,"/MutProcesses_Probabilities_Patients_PPCG.rds"))

# Plot
png(file=paste0(OUTPUT_DIR, "/Heatmap_Probabilities_MutProcesses.png"), width = 10, height = 10, units = "in", res = 300)
Heatmap(probs, column_title = "Probabilities with mutational processes", cluster_rows = TRUE, cluster_columns = FALSE,
        show_row_names = FALSE)
dev.off()

## Assignments
# run the permutation_test_cluster_assignments.py script
ASSIGN=fread(paste0(OUTPUT_DIR,"/binary_cluster_assignments_extended.csv"))

# Stats
table(ASSIGN$New_assignment[ASSIGN$Cluster_Count==1],ASSIGN$Cluster_ID[ASSIGN$Cluster_Count==1])

table(ASSIGN$New_assignment[ASSIGN$Cluster_Count==2],ASSIGN$Cluster_ID[ASSIGN$Cluster_Count==2])

table(ASSIGN$Cluster_ID[ASSIGN$Cluster_Count==0])

# Fix cluster 7
ASSIGN$New_assignment[ASSIGN$New_assignment=="Cluster-7,Cluster-8" & ASSIGN$Cluster_ID=="Cluster-7"]="Cluster-7"

# Add mix category
ASSIGN$New_assignment[ASSIGN$Cluster_Count!=1&ASSIGN$New_assignment!="Cluster-7"]="Mixed"

# Table 1
table(ASSIGN$New_assignment)
round((prop.table(table(ASSIGN$New_assignment))*100),1)

colnames(ASSIGN)[1]="WGS_AssayID"
saveRDS(ASSIGN,paste0(OUTPUT_DIR,"/MutProcesses_Assignment_Patients_PPCG.rds"))


