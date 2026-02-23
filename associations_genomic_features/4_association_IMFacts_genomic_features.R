################################################################################
## This script documents the correlation of IMF activities with other covariates, 
## including mutational signatures, kaetaegis, chromothripsis, tandem duplications, hypoxia, 
## cell cycle proliferation scores, TMB, AR activity, etc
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
library(ComplexHeatmap)
library(ggrepel)
library(lemon)
library(ggthemes)

### PATHS
BASE=dirname(this.path())
INPUT_DIR=file.path(dirname(BASE),"input_data")
# Create directories for outputs
OUTPUT_DIR=file.path(dirname(BASE),"outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(OUTPUT_DIR,"plots")
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)

### PLOT THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(size = 0.5), 
             axis.ticks = element_line(size = 0.5),
             axis.ticks.length = unit(.1, "cm"))

### LOAD FILES
# Main table with signatures
PPCG.TABLE = read.table(file.path(INPUT_DIR,"ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T) #raw data not available (data access required)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
cin.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)] #578
sv.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$no_cSV_sig_prop==0 & !is.na(PPCG.TABLE$no_cSV_sig_prop)] #824
sbs.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden)] #960
ids.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$ID_burden>=10 & !is.na(PPCG.TABLE$ID_burden)] #856
PPCG.TABLE.CIN = PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin.samps,]
PPCG.TABLE.CIN = PPCG.TABLE.CIN[PPCG.TABLE.CIN$WGS_AssayID%in%sv.samps,]
PPCG.TABLE.CIN = PPCG.TABLE.CIN[PPCG.TABLE.CIN$WGS_AssayID%in%ids.samps,]
PPCG.TABLE$CIN.cluster_id[PPCG.TABLE$CIN.cluster_id==""]=NA
PPCG.TABLE$nonCIN.cluster_id[PPCG.TABLE$nonCIN.cluster_id==""]=NA
PPCG.TABLE$Cluster_assign[PPCG.TABLE$Cluster_assign==""]=NA


## CIN clusters
CLUST=PPCG.TABLE[!is.na(PPCG.TABLE$CIN.cluster_id),] #521 samples
CLUST$CIN.cluster_id=factor(CLUST$CIN.cluster_id,levels=c("IMF1","IMF2","IMF3","IMF4","IMF5","IMF6","IMF7","IMF8"))

## MetaSigs activities
CLUSTER.ACTS=readRDS(file = paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds"))[,1:9]

dtExp=reshape2::melt(CLUSTER.ACTS)
colnames(dtExp)=c("sample","cluster","activity")
dtExp$cluster=gsub("CIN.","",dtExp$cluster)
dtExp$cluster=factor(dtExp$cluster, levels = paste0("IMF",1:8))


################################################################################
### KATAEGIES ##################################################################

# Kataegis calls
KAT=fread(paste0(INPUT_DIR,"/PPCG_Kataegis_Calls_02_June_2021.tsv")) #raw data not available (data access required)

# Map sample names
KAT=KAT[KAT$PPCG_Sample_ID%in%PPCG.TABLE$WGS_AssayID,] #550 events
# Count the number of kataegic events in samples => this file contain the high quality calls
dfKat = data.frame(table(KAT$PPCG_Sample_ID)) #220 samples

# Join with activities
dtClust=as.data.frame(CLUSTER.ACTS)
dtClust$KatNum = dfKat$Freq[match(dtClust$WGS_AssayID, dfKat$Var1)]
dtClust$KatNum[is.na(dtClust$KatNum)] = 0
dtClust$Kataegis = FALSE
dtClust$Kataegis[dtClust$KatNum>0] = TRUE
dtClust$Kataegis = factor(dtClust$Kataegis, levels=c(TRUE,FALSE))

# Correlation test
allClus = as.character(colnames(CLUSTER.ACTS)[2:9])
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    # dataset
    dtClust$thisClus=dtClust[,thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$Kataegis==FALSE])
    mean1 = mean(dtClust$thisClus[dtClust$Kataegis==TRUE])
    test = t.test(dtClust$thisClus[dtClust$Kataegis==TRUE], dtClust$thisClus[dtClust$Kataegis==FALSE], var.equal = FALSE, alternative = "two.sided")
    dtClust$Kataegis = factor(dtClust$Kataegis, levels=c(TRUE,FALSE))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ Kataegis, var.equal = FALSE)
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$KatNum, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Create output list to save at the end
lOut = list("NumKataegis" = dtTests[,c(1:3,10)],
            "Kataegis" = dtTests[,c(1,4:9,11)])



################################################################################
### WGD ########################################################################

# Get WGD & clusters
dtClust=CLUST[,c(3,73)]
dtClust=dtClust[!is.na(dtClust$WGD),] #521
dtClust$WGD = factor(dtClust$WGD, levels=c(TRUE,FALSE))

# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    # dataset
    dtClust$thisClus = CLUSTER.ACTS[match(dtClust$WGS_AssayID, row.names(CLUSTER.ACTS)),thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$WGD==FALSE])
    mean1 = mean(dtClust$thisClus[dtClust$WGD==TRUE])
    test = t.test(dtClust$thisClus[dtClust$WGD==TRUE], dtClust$thisClus[dtClust$WGD==FALSE], var.equal = FALSE, alternative = "two.sided")
    dtClust$WGD = factor(dtClust$WGD, levels=c(TRUE,FALSE))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ WGD, var.equal = FALSE)
    
    ## Prepare output
    out = c(thisClust,mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:6]=sapply(2:6, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["WGD"]] = dtTests


################################################################################
### WHOLE/ARM CHROMOSOME CNAs ##################################################
# Join activities & number of whole/arm alterations
dtClust=CLUST[,c(3,75)]
dtClust=dtClust[!is.na(dtClust$Whole.ArmCNA),]
dtClust$Whole = FALSE
dtClust$Whole[dtClust$Whole.ArmCNA>0] = TRUE
dtClust$Whole = factor(dtClust$Whole, levels=c(TRUE,FALSE))

# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    # dataset
    dtClust$thisClus = CLUSTER.ACTS[match(dtClust$WGS_AssayID, row.names(CLUSTER.ACTS)),thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$Whole==FALSE])
    mean1 = mean(dtClust$thisClus[dtClust$Whole==TRUE])
    test = t.test(dtClust$thisClus[dtClust$Whole==TRUE], dtClust$thisClus[dtClust$Whole==FALSE], var.equal = FALSE, alternative = "two.sided")
    dtClust$Whole = factor(dtClust$Whole, levels=c(TRUE,FALSE))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ Whole, var.equal = FALSE)
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$Whole.ArmCNA, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumWholeCNAs"]] = dtTests[,c(1:3,10)]
lOut[["WholeCNAs"]] = dtTests[,c(1,4:9,11)]


################################################################################
### FOCAL AMPLIFICATIONS #######################################################
# Join activities & number of focal amplifications
dtClust=CLUST[,c(3,76)]
dtClust=dtClust[!is.na(dtClust$focalAmp),]
dtClust$Amps = FALSE
dtClust$Amps[dtClust$focalAmp>0] = TRUE
dtClust$Amps = factor(dtClust$Amps, levels=c(TRUE,FALSE))

# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    # dataset
    dtClust$thisClus = CLUSTER.ACTS[match(dtClust$WGS_AssayID, row.names(CLUSTER.ACTS)),thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$Amps==FALSE])
    mean1 = mean(dtClust$thisClus[dtClust$Amps==TRUE])
    test = t.test(dtClust$thisClus[dtClust$Amps==TRUE], dtClust$thisClus[dtClust$Amps==FALSE], var.equal = FALSE, alternative = "two.sided")
    dtClust$Amps = factor(dtClust$Amps, levels=c(TRUE,FALSE))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ Amps, var.equal = FALSE)
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$focalAmp, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumAmps"]] = dtTests[,c(1:3,10)]
lOut[["Amps"]] = dtTests[,c(1,4:9,11)]


################################################################################
### CELL CYCLE PROLIFERATION SCORES ############################################
# CCP scores
CCPscores = fread(file.path(INPUT_DIR,"ppcg_RNAseq_CCP_scores.txt"))
CCPscores$CCP_score_group=ifelse(CCPscores$CCP_score>=median(CCPscores$CCP_score,na.rm=T),"High","Low")

# Map sample names
CCPscores=CCPscores[CCPscores$WGS_AssayID%in%PPCG.TABLE$WGS_AssayID,] #511

# Join cluster & CCP scores
dtClust=as.data.frame(CLUSTER.ACTS)
dtClust$WGS_AssayID=row.names(dtClust)
dtClust=left_join(dtClust,CCPscores[,c(2,5:6)],by="WGS_AssayID")
dtClust=dtClust[!is.na(dtClust$CCP_score),]
dtClust$CCP_score_group = factor(dtClust$CCP_score_group, levels=c("High","Low"))

# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    
    # dataset
    dtClust$thisClus=dtClust[,thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$CCP_score_group!="High"])
    mean1 = mean(dtClust$thisClus[dtClust$CCP_score_group=="High"])
    test = t.test(dtClust$thisClus[dtClust$CCP_score_group=="High"], dtClust$thisClus[dtClust$CCP_score_group!="High"], var.equal = FALSE, alternative = "two.sided")
    dtClust$CCP_score_group = factor(dtClust$CCP_score_group, levels=c("High","Low"))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ CCP_score_group, var.equal = FALSE)
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$CCP_score, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumCCP"]] = dtTests[,c(1:3,10)]
lOut[["CCPgroups"]] = dtTests[,c(1,4:9,11)]


################################################################################
### HYPOXIA SCORES #############################################################

## Hypoxia
HYPOXIA = fread(file.path(INPUT_DIR,"combined_PPCG_WGS_RNA_summary_data_v6.1_2024-10-15.txt"))
HYPOXIA = HYPOXIA[,c(1:3,193,196)]
colnames(HYPOXIA)[4:5]=c("Hypoxia_score","Hypoxia_quantiles")

# Map sample names
HYPOXIA=HYPOXIA[HYPOXIA$WGS_AssayID%in%PPCG.TABLE$WGS_AssayID,] #511

# Join cluster & Hypoxia scores
dtClust=as.data.frame(CLUSTER.ACTS)
dtClust$WGS_AssayID=row.names(dtClust)
dtClust=left_join(dtClust,HYPOXIA[,c(1,4:5)],by="WGS_AssayID")
dtClust=dtClust[!is.na(dtClust$Hypoxia_score),]

# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    
    # dataset
    dtClust$thisClus=dtClust[,thisClust]
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$Hypoxia_score, method = 'spearman', use = 'pairwise.complete.obs')
    
    # difference between high vs low
    dt=dtClust[dtClust$Hypoxia_quantiles%in%c("Q4","Q1"),]
    dt$Hypoxia_quantiles=factor(dt$Hypoxia_quantiles,levels=c("Q4","Q1"))
    mean2 = mean(dt$thisClus[dt$Hypoxia_quantiles=="Q1"])
    mean1 = mean(dt$thisClus[dt$Hypoxia_quantiles=="Q4"])
    test = t.test(dt$thisClus[dt$Hypoxia_quantiles=="Q4"], dt$thisClus[dt$Hypoxia_quantiles=="Q1"], var.equal = FALSE, alternative = "two.sided")
    cohens = dt%>%rstatix::cohens_d(thisClus ~ Hypoxia_quantiles, var.equal = FALSE)
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumHypoxia"]] = dtTests[,c(1:3,10)]
lOut[["Hypoxiagroups"]] = dtTests[,c(1,4:9,11)]



################################################################################
### TMB (SNVs + IDs) ###########################################################

dtClust=CLUST[,c(3,186,197)]
dtClust$TMB=dtClust$SBS_burden+dtClust$ID_burden
dtClust$TMB_class=ifelse(dtClust$TMB>mean(dtClust$TMB),"High","Low")
dtClust$TMB_class=factor(dtClust$TMB_class,levels=c("High","Low"))

# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    # dataset
    dtClust$thisClus = CLUSTER.ACTS[match(dtClust$WGS_AssayID, row.names(CLUSTER.ACTS)),thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$TMB_class=="Low"])
    mean1 = mean(dtClust$thisClus[dtClust$TMB_class=="High"])
    test = t.test(dtClust$thisClus[dtClust$TMB_class=="High"], dtClust$thisClus[dtClust$TMB_class=="Low"], var.equal = FALSE, alternative = "two.sided")
    dtClust$TMB_class = factor(dtClust$TMB_class, levels=c("High","Low"))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ TMB_class, var.equal = FALSE)
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$TMB, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumTMB"]] = dtTests[,c(1:3,10)]
lOut[["TMBgroups"]] = dtTests[,c(1,4:9,11)]


################################################################################
### AR PATHWAY ACTIVITY SCORES #################################################

dtClust=CLUST[,c(3,103)]
dtClust=dtClust[!is.na(dtClust$singscore_HALLMARK_ANDROGEN_RESPONSE),]
dtClust$ARactivity_class=ifelse(dtClust$singscore_HALLMARK_ANDROGEN_RESPONSE>mean(dtClust$singscore_HALLMARK_ANDROGEN_RESPONSE),"High","Low")
dtClust$ARactivity_class=factor(dtClust$ARactivity_class,levels=c("High","Low"))


# Correlation test
dtTests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
    # dataset
    dtClust$thisClus = CLUSTER.ACTS[match(dtClust$WGS_AssayID, row.names(CLUSTER.ACTS)),thisClust]
    
    # difference between high vs low
    mean2 = mean(dtClust$thisClus[dtClust$ARactivity_class=="Low"])
    mean1 = mean(dtClust$thisClus[dtClust$ARactivity_class=="High"])
    test = t.test(dtClust$thisClus[dtClust$ARactivity_class=="High"], dtClust$thisClus[dtClust$ARactivity_class=="Low"], var.equal = FALSE, alternative = "two.sided")
    dtClust$ARactivity_class = factor(dtClust$ARactivity_class, levels=c("High","Low"))
    cohens = dtClust%>%rstatix::cohens_d(thisClus ~ ARactivity_class, var.equal = FALSE)
    
    # continuous vars
    cor = cor.test(dtClust$thisClus, dtClust$singscore_HALLMARK_ANDROGEN_RESPONSE, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumAR"]] = dtTests[,c(1:3,10)]
lOut[["ARgroups"]] = dtTests[,c(1,4:9,11)]


################################################################################
### COMPLEX & SIMPLE SVs #######################################################

cSVs = read.table(file.path(INPUT_DIR,"complex_SV_class_count.txt"), sep = "\t", header = T)
sSVs = read.table(file.path(INPUT_DIR,"simple_SV_class_count.txt"), sep = "\t", header = T)
SVs = left_join(cSVs,sSVs,by="tumour")
SVs[is.na(SVs)]=0
colnames(SVs)[1]="WGS_AssayID"

# Join cluster & CCP scores
dtClust=as.data.frame(CLUSTER.ACTS)
dtClust$WGS_AssayID=row.names(dtClust)

# Correlation test
dtTests=c()
for(thisSV in 2:ncol(SVs)){
    
    data = left_join(dtClust,SVs[,c(1,thisSV)],by="WGS_AssayID")
    type.sv = colnames(SVs)[thisSV]
    colnames(data)[ncol(data)] = "thisSV"
    data = data[!is.na(data$thisSV),]
    data$SV = ifelse(data$thisSV>0,TRUE,FALSE)
    data$SV = factor(data$SV, levels=c("TRUE","FALSE"))
    
    tests = as.data.frame(do.call(rbind,lapply(allClus, function(thisClust) {
        # dataset
        data$thisClus=data[,thisClust]
        
        # difference between high vs low
        mean2 = mean(data$thisClus[data$SV=="FALSE"])
        mean1 = mean(data$thisClus[data$SV=="TRUE"])
        test = t.test(data$thisClus[data$SV=="TRUE"], data$thisClus[data$SV=="FALSE"], var.equal = FALSE, alternative = "two.sided")
        data$SV = factor(data$SV, levels=c("TRUE","FALSE"))
        cohens = data%>%rstatix::cohens_d(thisClus ~ SV, var.equal = FALSE)
        
        # continuous vars
        cor = cor.test(data$thisClus, data$thisSV, method = 'spearman', use = 'pairwise.complete.obs')
        
        ## Prepare output
        out = c(thisClust, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
        return(out)
        
    })))
    colnames(tests) = c("Cluster.id", "rho", "pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
    tests[,2:8]=sapply(2:8, function(x)as.numeric(tests[,x]))
    
    # Correct p.values
    tests$cor.padj = p.adjust(tests$pval,method = "BH")
    tests$diff.padj = p.adjust(tests$diff.pval,method = "BH")
    
    # Add in output list
    lOut[[paste0("Num",type.sv)]] = tests[,c(1:3,10)]
    lOut[[type.sv]] = tests[,c(1,4:9,11)]
    
    tests$SV=type.sv
    dtTests=rbind(dtTests,tests)
}

## save results for plotting figures
saveRDS(lOut, file.path(INPUT_DIR, "lCorrelations_IMFacts_Genomicdata_PPCG.rds"))

### PLOT CLUSTERS & GENOMIC DATA ###############################################
lOut = readRDS(file.path(INPUT_DIR, "lCorrelations_IMFacts_Genomicdata_PPCG.rds"))

### Heatmap with Spearman results
# Labels
CLASSLABELS = names(lOut)[grep("Num",names(lOut))]
rm=c("NumCCP","NumHypoxia","NumTMB","NumAR","NumComplex.unclassified")
CLASSLABELS = CLASSLABELS[!CLASSLABELS%in%rm]

# Data
dtOut = rbindlist(lOut[CLASSLABELS], idcol = T)

## Prepare data for plotting
# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
colnames(dtOut)[1]="variable"

dtOut$Cluster.id  = factor(dtOut$Cluster.id , levels = c("IMF1","IMF2","IMF3","IMF4","IMF5","IMF6","IMF7","IMF8"))
dtOut$variable = factor(dtOut$variable, levels = c("NumChromoplexy","NumChromothripsis","NumKataegis","NumLocal.2.jumps","NumTemplated.insertion",
                                                   "NumTrans.plus","NumFoldback","NumBalanced.inversion",
                                                   "NumUnbalanced.inversion","NumBalanced.translocation",
                                                   "NumUnbalanced.translocation","NumDeletion","NumTandem.duplication",
                                                   "NumWholeCNAs","NumAmps"))

# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$cor.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Plot
# dtOut = fread(paste0=c(INPUT_DIR,"/EXDFig6c_imf_genomicfeats.tsv))
# Remove non-significant results
dtOut.sig = dtOut[dtOut$qval=="<0.01",]

p = ggplot(dtOut, aes(x = Cluster.id, y = variable, fill = rho)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("CIN clusters") + ylab("Genomic features") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtOut.sig, aes(x = Cluster.id, y = variable, shape = qval), size = 1.5) +
    labs(subtitle="Spearman cor with IMF activities", fill = "rho", shape = "q-value")

pdf(file=paste0(PLOTS_DIR, "/EXDFig6c_CINClusters_activities_GenomicData_PPCG.pdf"), width = 4, height = 5)
print(p)
dev.off()


### Volcano's plots => EXDFig 6b

# CCPscores
dtOut = lOut[["WGD"]]
# dtOut = fread(paste0(INPUT_DIR,"/EXDFig6b_imf_genomicfeats_wgd.tsv"))
dtPlotVals = reshape2::melt(dtOut[,c(1,6)], id.vars = "Cluster.id")
dtPlotAdj = reshape2::melt(dtOut[,c(1,8)], id.vars = "Cluster.id")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Cluster.id")
colnames(dtPlot) = c("Cluster.id","cohens.d","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pWGD = ggplot(dtPlot, 
              aes(x = cohens.d, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = Cluster.id), size = 2, force = 15, max.overlaps = Inf) + 
    xlim(-0.3,max(dtPlot$cohens.d)+0.01) +
    # coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Cohens' d", y = "-log(q-value)", 
         title = "Whole genome duplication") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "WGD_clust_acts_PPCG.svg"), pWGD, width = 90/25.4, height = 90/25.4)


# CCPscores
dtOut = lOut[["NumCCP"]]
# dtOut = fread(paste0(INPUT_DIR,"/EXDFig6b_imf_genomicfeats.tsv"))
# dtOut = dtOut[dtOut$.id=="NumCCP",]
dtPlotVals = reshape2::melt(dtOut[,c(1,2)], id.vars = "Cluster.id")
dtPlotAdj = reshape2::melt(dtOut[,c(1,4)], id.vars = "Cluster.id")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Cluster.id")
colnames(dtPlot) = c("Cluster.id","rho","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pCCP = ggplot(dtPlot, 
              aes(x = rho, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = Cluster.id), size = 2, force = 15, max.overlaps = Inf) + 
    xlim(-0.3,max(dtPlot$rho)+0.01) +
    # coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's rho", y = "-log(q-value)", 
         title = "Cell cycle proliferation scores") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "CCPscores_clust_acts_PPCG.svg"), pCCP, width = 90/25.4, height = 90/25.4)


# Hypoxia scores
dtOut = lOut[["NumHypoxia"]]
# dtOut = fread(paste0(INPUT_DIR,"/EXDFig6b_imf_genomicfeats.tsv"))
# dtOut = dtOut[dtOut$.id=="NumHypoxia",]
dtPlotVals = reshape2::melt(dtOut[,c(1,2)], id.vars = "Cluster.id")
dtPlotAdj = reshape2::melt(dtOut[,c(1,4)], id.vars = "Cluster.id")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Cluster.id")
colnames(dtPlot) = c("Cluster.id","rho","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pHyp = ggplot(dtPlot, 
              aes(x = rho, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = Cluster.id), size = 2, force = 15, max.overlaps = Inf) + 
    xlim(-0.3,max(dtPlot$rho)+0.01) +
    # coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's rho", y = "-log(q-value)", 
         title = "Hypoxia scores") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "Hypoxia_scores_clust_acts_PPCG.svg"), pHyp, width = 90/25.4, height = 90/25.4)


# TMB
dtOut = lOut[["NumTMB"]]
# dtOut = fread(paste0(INPUT_DIR,"/EXDFig6b_imf_genomicfeats.tsv"))
# dtOut = dtOut[dtOut$.id=="NumTMB",]
dtPlotVals = reshape2::melt(dtOut[,c(1,2)], id.vars = "Cluster.id")
dtPlotAdj = reshape2::melt(dtOut[,c(1,4)], id.vars = "Cluster.id")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Cluster.id")
colnames(dtPlot) = c("Cluster.id","rho","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pTMB = ggplot(dtPlot, 
              aes(x = rho, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = Cluster.id), size = 2, force = 15, max.overlaps = Inf) + 
    xlim(-0.4,max(dtPlot$rho)+0.01) +
    # coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's rho", y = "-log(q-value)", 
         title = "TMB (SNVs + indels)") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "TMB_clust_acts_PPCG.svg"), pTMB, width = 90/25.4, height = 90/25.4)


# AR activity
dtOut = lOut[["NumAR"]]
# dtOut = fread(paste0(INPUT_DIR,"/EXDFig6b_imf_genomicfeats.tsv"))
# dtOut = dtOut[dtOut$.id=="NumAR",]
dtPlotVals = reshape2::melt(dtOut[,c(1,2)], id.vars = "Cluster.id")
dtPlotAdj = reshape2::melt(dtOut[,c(1,4)], id.vars = "Cluster.id")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Cluster.id")
colnames(dtPlot) = c("Cluster.id","rho","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pAR = ggplot(dtPlot, 
             aes(x = rho, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = Cluster.id), size = 2, force = 15, max.overlaps = Inf) + 
    xlim(-0.3,max(dtPlot$rho)+0.01) +
    # coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's rho", y = "-log(q-value)", 
         title = "AR pathway activity") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "AR_clust_acts_PPCG.svg"), pAR, width = 90/25.4, height = 90/25.4)



################################################################################
### CLUSTER ACTIVITIES WITH SIGNATURE ACTIVITIES ###############################

# Get clusters & activities
# Join with activities
EXPS=CLUST[,c(3,104:123,144:153,48:53,27:34,192)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)[2:3]=c("signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))

# Correlation test for each signature and cluster
allSigs = levels(dtExp$signature)
lClust=list()
for(thisClust in allClus){
    
    # dataset
    dtExp$thisClus = CLUSTER.ACTS[match(dtExp$WGS_AssayID, row.names(CLUSTER.ACTS)),thisClust]
    
    tests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
        thisExp = dtExp[dtExp$signature == thisSig, ]
        thisExp = thisExp[!is.na(thisExp$activity),]
        
        # continuous vars
        cor = cor.test(thisExp$thisClus, thisExp$activity, method = 'spearman', use = 'pairwise.complete.obs')
        
        ## Prepare output
        out = c(thisSig, cor$estimate, cor$p.value)
        return(out)
    })))
    colnames(tests) = c("signature", "rho", "pval")
    tests[,2:3]=sapply(2:3, function(x)as.numeric(tests[,x]))
    
    # Correct p.values
    tests$cor.padj = p.adjust(tests$pval,method = "BH")
    
    # Create output list to save at the end
    lClust[[thisClust]]=tests
}

## Plot differences
dtClust = rbindlist(lClust, idcol = T)

# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
colnames(dtClust)[1]="cluster_id"
dtClust$signature = factor(dtClust$signature, levels = unique(dtClust$signature))
dtClust$cluster_id = factor(dtClust$cluster_id, levels = c(paste0("IMF",c(1:8))))

#save for plotting EXDFig6a
write.table(x = dtClust,
            file = file.path(INPUT_DIR,
                             "Table_Ttest_MutSignatures_Cluster_activities_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# Values are already q-values (see lapply above)
dtClust = fread(file.path(INPUT_DIR,
                          "Table_Ttest_MutSignatures_Cluster_activities_PPCG.txt"))
dtClust$qval = cut(dtClust$cor.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                   labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtClust.sig = dtClust[dtClust$qval=="<0.01",]
dtClust.sig = dtClust.sig[dtClust.sig$rho>0.2 | dtClust.sig$rho< -0.2,]

# Plot
p = ggplot(dtClust, aes(x = signature, y = cluster_id, fill = rho)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtClust.sig, aes(x = signature, y = cluster_id, shape = qval), size = 1.5) +
    labs(subtitle="", fill = "Spearman's\nrho", shape = "q-value")
pdf(file=paste0(OUTPUT_DIR, "/EXDFig6a_MutSignatures_Clusters_acts_PPCG.pdf"), width = 150/25.4, height = 100/25.4)
print(p)
dev.off()
