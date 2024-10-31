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


#### 2. ASSIGN DOMINANT MUTATIONAL PROCESSES ###################################

EXPS = as.matrix(PPCG.TABLE[,c(97:116,137:146,45:50,24:31)])
row.names(EXPS) = PPCG.TABLE$WGS_AssayID

## Cosine distances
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


#### 3. FREQUENCY SAMPLES WITH ACTIVE MUTATIONAL PROCESSES #####################

## Cosine similarities distributions
df=melt(dists)
df$Var2=factor(df$Var2,levels = paste0("Cluster-",1:8))
ggplot(df, aes(x = value, color = Var2)) + 
    geom_vline(xintercept = 0.8, color= "red", size = 0.6, linetype="dashed") +
    # geom_vline(xintercept = 0.85, color= "blue", size = 0.6, linetype="dashed") +
    geom_density(alpha = 0.8, adjust = 2) +
    xlab("Cosine similarities") + ylab("Density") + 
    labs(colour = "Clusters") +
    theme(text = element_text(size = 7),
          axis.text = element_text(size = 6),
          axis.line = element_line(size = 0.5), 
          axis.ticks = element_line(size = 0.5),
          axis.ticks.length = unit(.1, "cm"))

## Which processes are significantly contributing to genomic scars?
thresh=0.8
ACTIVE<-as.data.frame(do.call(cbind,lapply(1:ncol(dists),function(thisClust){
    id=colnames(dists)[thisClust]
    vals=dists[,thisClust]
    idx=which(vals>thresh)
    dom=ASSIGN$WGS_AssayID[ASSIGN$New_assignment==id]
    act=unique(c(names(vals[idx]),dom))
    
    vals=ifelse(names(vals)%in%act,TRUE,FALSE)
    return(vals)
})))
colnames(ACTIVE)=colnames(dists)
row.names(ACTIVE)=row.names(dists)

# Table 1
FREQS<-as.data.frame(do.call(rbind,lapply(1:ncol(ACTIVE),function(thisClust){
    act=ACTIVE[,thisClust]
    out=c(colnames(ACTIVE)[thisClust],length(act[act==TRUE]),length(act[act==TRUE])/nrow(ACTIVE))
    return(out)
})))
colnames(FREQS)=c("mutprocess","n","freq")
FREQS[,c(2:3)]=sapply(2:3,function(x)as.numeric(FREQS[,x]))
FREQS$freq=FREQS$freq*100
FREQS$mutprocess=factor(FREQS$mutprocess,levels = paste0("Cluster-",1:8))

# How many samples are HRD? Do they match to gene-based approach? => sanity test of the process
table(ACTIVE$`Cluster-7`,ACTIVE$`Cluster-8`)
hrd=PPCG.TABLE[,c(3,93)]
act=cbind(row.names(ACTIVE),ACTIVE)
colnames(act)[1]="WGS_AssayID"
hrd=left_join(act,hrd,by="WGS_AssayID")
hrd$mutproc=ifelse(hrd$`Cluster-7`==T | hrd$`Cluster-8`==T,TRUE,FALSE)
table(hrd$HRD,hrd$mutproc)


# Explaining "mixed" samples
ids=ASSIGN$WGS_AssayID[ASSIGN$New_assignment=="Mixed"]
mixed=ACTIVE[row.names(ACTIVE)%in%ids,]
mixed.frqs<-as.data.frame(do.call(rbind,lapply(1:ncol(mixed),function(thisClust){
    act=mixed[,thisClust]
    out=c(colnames(mixed)[thisClust],length(act[act==TRUE]),length(act[act==TRUE])/nrow(mixed))
    return(out)
})))
colnames(mixed.frqs)=c("mutprocess","n","freq")
mixed.frqs[,c(2:3)]=sapply(2:3,function(x)as.numeric(mixed.frqs[,x]))
mixed.frqs$freq=mixed.frqs$freq*100
mixed.frqs$mutprocess=factor(mixed.frqs$mutprocess,levels = paste0("Cluster-",1:8))

nmuts<-as.data.frame(do.call(rbind,lapply(1:nrow(mixed),function(thisSamp){
    act=mixed[thisSamp,]
    out=c(row.names(mixed)[thisSamp],length(act[act==TRUE]))
    return(out)
})))
colnames(nmuts)=c("sample","nactive")
nmuts$nactive=as.numeric(nmuts$nactive)
nmuts.freqs=nmuts%>%group_by(nactive)%>%summarise(n=n())
nmuts.freqs$freq=nmuts.freqs$n/nrow(mixed)

png(file=paste0(OUTPUT_DIR, "/SuppFig32_BarPlot_MutProcesses_Mixed.png"), width = 100, height = 100, units = "mm", res = 300)
p1=ggplot(FREQS, aes(x = mutprocess, y = freq)) + 
    geom_bar(stat = "identity") +
    xlab("Mutational process") + ylab("Frequency of samples (%)") + 
    labs(title="",
         subtitle = "Number of samples with genomic scars linked to each mutational processes")+
    theme(text = element_text(size = 7),
          axis.text = element_text(size = 6),
          axis.line = element_line(size = 0.5), 
          axis.ticks = element_line(size = 0.5),
          axis.ticks.length = unit(.1, "cm"))

p2=ggplot(nmuts.freqs, aes(x = as.character(nactive), y = freq)) + 
    geom_bar(stat = "identity") +
    xlab("Number of mutational process") + ylab("Frequency of samples (%)") + 
    labs(title="",
         subtitle = "Number of mutational processes shaping each sample")+
    theme(text = element_text(size = 7),
          axis.text = element_text(size = 6),
          axis.line = element_line(size = 0.5), 
          axis.ticks = element_line(size = 0.5),
          axis.ticks.length = unit(.1, "cm"))
print(ggarrange(p1,p2,hjust = T, ncol = 1))
dev.off()

# What's going on with mixed samples without any significant process?
# They look mainly linked to clock-like signatures or have a really altered genome
ids=nmuts$sample[nmuts$nactive==0]
cos=dists[row.names(dists)%in%ids,]

Heatmap(cos, column_title = "cosines in mixed", cluster_rows = TRUE, cluster_columns = FALSE,
        show_row_names = FALSE)

Heatmap(EXPS[row.names(EXPS)%in%ids,], column_title = "exposures in mixed", cluster_rows = TRUE, cluster_columns = FALSE,
        show_row_names = FALSE)

cos=melt(cos)
ggplot(cos, aes(x = value, color = Var2)) + 
    # geom_vline(xintercept = 0.8, color= "red", size = 0.6, linetype="dashed") +
    geom_density(alpha = 0.8, adjust = 2) +
    xlab("Cosine similarities") + ylab("Density") + 
    labs(colour = "Clusters") +
    theme(text = element_text(size = 7),
          axis.text = element_text(size = 6),
          axis.line = element_line(size = 0.5), 
          axis.ticks = element_line(size = 0.5),
          axis.ticks.length = unit(.1, "cm"))

