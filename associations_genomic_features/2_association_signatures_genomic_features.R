################################################################################
## This script documents the correlation of signature exposures and clusters 
## with genomic features in the PPCG cohort (including mutational signatures, kaetaegis, 
## chromothripsis, tandem duplications, etc) and also to other counfounding covariates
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


################################################################################
### KATAEGIES ##################################################################

# Kataegis calls
KAT=fread(paste0(INPUT_DIR,"/PPCG_Kataegis_Calls_02_June_2021.tsv")) #raw data not available (data access required)

# Map sample names
KAT=KAT[KAT$PPCG_Sample_ID%in%PPCG.TABLE$WGS_AssayID,] #550 events
# Count the number of kataegic events in samples => this file contain the high quality calls
dfKat = data.frame(table(KAT$PPCG_Sample_ID)) #220 samples
# Join with activities
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,27:34)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID","signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp$KatNum = dfKat$Freq[match(dtExp$PPCG_Sample_ID, dfKat$Var1)]
dtExp$KatNum[is.na(dtExp$KatNum)] = 0
dtExp$Kataegis = FALSE
dtExp$Kataegis[dtExp$KatNum>0] = TRUE

# Correlation test
allSigs = levels(dtExp$signature)
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    
    # dataset
    thisExp = dtExp[dtExp$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
    
    # correlation
    cor = cor.test(thisExp$activity, thisExp$KatNum, method = 'spearman', use = 'pairwise.complete.obs')
    
    # difference between presence/absence
    mean2 = mean(thisExp$activity[thisExp$Kataegis==FALSE], na.rm=T)
    mean1 = mean(thisExp$activity[thisExp$Kataegis==TRUE], na.rm=T)
    test = t.test(thisExp$activity[thisExp$Kataegis], thisExp$activity[!thisExp$Kataegis], var.equal = FALSE, alternative = "two.sided")
    thisExp$Kataegis = factor(thisExp$Kataegis, levels=c(TRUE,FALSE))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ Kataegis, var.equal = FALSE)
    
    ## Prepare output
    out = c(thisSig, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Signature", "cor.rho", "cor.pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$cor.pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Create output list to save at the end
lOut = list("NumKataegis" = dtTests[,c(1:3,10)],
            "Kataegis" = dtTests[,c(1,4:9,11)])


################################################################################
### WGD ########################################################################

# Get WGD & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,27:34,73)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "WGD","signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp=dtExp[!is.na(dtExp$WGD),]

# Correlation test
allSigs = levels(dtExp$signature)

dtTests = as.data.frame(do.call(rbind, lapply(allSigs, function(thisSig) {
 
    # dataset
    thisExp = dtExp[dtExp$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
    
    ## Whole genome duplication
    if(length(thisExp$activity[thisExp$WGD & thisExp$activity != 0])>1 & length(thisExp$activity[(! thisExp$WGD) & thisExp$activity != 0 ])>1){
        # t-Test above zero exposures
        mean1 = mean(thisExp$activity[thisExp$WGD & thisExp$activity != 0], na.rm=T)
        mean2 = mean(thisExp$activity[(! thisExp$WGD) & thisExp$activity != 0 ], na.rm=T)
        test = t.test(thisExp$activity[thisExp$WGD & thisExp$activity != 0], 
                      thisExp$activity[(! thisExp$WGD) & thisExp$activity != 0 ], var.equal = FALSE, alternative = "two.sided")
        thisExp$WGD = factor(thisExp$WGD, levels=c(TRUE,FALSE))
        cohens = thisExp[thisExp$activity!=0,]%>%rstatix::cohens_d(activity ~ WGD, var.equal = FALSE)
        
        ## Prepare output
        out = c(thisSig, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude)) 
    } else {
        out = c(thisSig, rep(NA,6))
    }
    return(out)
})))
colnames(dtTests) = c("Signature", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:6]=sapply(2:6, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["WGD"]] = dtTests


################################################################################
### WHOLE/ARM CHROMOSOME CNAs ##################################################
# Join activities & number of whole/arm alterations
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,27:34)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp$NumWhole = PPCG.TABLE$Whole.ArmCNA[match(dtExp$PPCG_Sample_ID, PPCG.TABLE$WGS_AssayID)]
dtExp=dtExp[!is.na(dtExp$NumWhole),]
dtExp$Whole = FALSE
dtExp$Whole[dtExp$NumWhole>0] = TRUE


# Correlation test
allSigs = levels(dtExp$signature)
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    
    # dataset
    thisExp = dtExp[dtExp$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
    
    # correlation
    cor = cor.test(thisExp$activity, thisExp$NumWhole, method = 'spearman', use = 'pairwise.complete.obs')
    # difference between abscence/presence
    mean2 = mean(thisExp$activity[thisExp$Whole==FALSE], na.rm=T)
    mean1 = mean(thisExp$activity[thisExp$Whole==TRUE], na.rm=T)
    test = t.test(thisExp$activity[thisExp$Whole], thisExp$activity[!thisExp$Whole], var.equal = FALSE, alternative = "two.sided")
    thisExp$Whole = factor(thisExp$Whole, levels=c(TRUE,FALSE))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ Whole, var.equal = FALSE)
    
    ## Prepare output
    out = c(thisSig, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Signature", "cor.rho", "cor.pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$cor.pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Add in output list
lOut[["NumWholeCNAs"]] = dtTests[,c(1:3,10)]
lOut[["WholeCNAs"]] = dtTests[,c(1,4:9,11)]


################################################################################
### FOCAL AMPLIFICATIONS #######################################################
# Join activities & number of focal amplifications
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,27:34)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp$NumAmps = PPCG.TABLE$focalAmp[match(dtExp$PPCG_Sample_ID, PPCG.TABLE$WGS_AssayID)]
dtExp=dtExp[!is.na(dtExp$NumAmps),]
dtExp$Amps = FALSE
dtExp$Amps[dtExp$NumAmps>0] = TRUE

# Correlation test
allSigs = levels(dtExp$signature)
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    
    # dataset
    thisExp = dtExp[dtExp$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
    
    # correlations
    cor = cor.test(thisExp$activity, thisExp$NumAmps, method = 'spearman', use = 'pairwise.complete.obs')
    # difference between abscence/presence
    mean2 = mean(thisExp$activity[thisExp$Amps==FALSE], na.rm=T)
    mean1 = mean(thisExp$activity[thisExp$Amps==TRUE], na.rm=T)
    test = t.test(thisExp$activity[thisExp$Amps], thisExp$activity[!thisExp$Amps], var.equal = FALSE, alternative = "two.sided")
    thisExp$Amps = factor(thisExp$Amps, levels=c(TRUE,FALSE))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ Amps, var.equal = FALSE)
    
    ## Prepare output
    out = c(thisSig, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("Signature", "cor.rho", "cor.pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
dtTests[,2:8]=sapply(2:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$cor.padj = p.adjust(dtTests$cor.pval,method = "BH")
dtTests$diff.padj = p.adjust(dtTests$diff.pval,method = "BH")

# Create output list to save at the end
lOut[["NumAmps"]] = dtTests[,c(1:3,10)]
lOut[["Amps"]] = dtTests[,c(1,4:9,11)]


################################################################################
### COMPLEX & SIMPLE SVs #######################################################

cSVs = read.table(file.path(INPUT_DIR, "complex_SV_class_count.txt"), sep = "\t", header = T)
sSVs = read.table(file.path(INPUT_DIR, "simple_SV_class_count.txt"), sep = "\t", header = T)
SVs = left_join(cSVs,sSVs,by="tumour")
SVs[is.na(SVs)]=0
colnames(SVs)[1]="PPCG_Sample_ID"

# Join activities & number of SVs
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,27:34)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))

# Correlation test for each signature and SV
allSigs = levels(dtExp$signature)
for(thisSV in 2:ncol(SVs)){
    
    data = left_join(dtExp,SVs[,c(1,thisSV)],by="PPCG_Sample_ID")
    type.sv = colnames(data)[4]
    colnames(data)[4] = "thisSV"
    data = data[!is.na(data$thisSV),]
    data$SV = ifelse(data$thisSV>0,TRUE,FALSE)
    
    tests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
        
        # dataset
        thisExp = data[data$signature == thisSig, ]
        thisExp = thisExp[!is.na(thisExp$activity),]
        if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
        if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
        if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
        if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
        
        # correlations
        cor = cor.test(thisExp$activity, thisExp$thisSV, method = 'spearman', use = 'pairwise.complete.obs')
        # differences between presence/absence
        mean2 = mean(thisExp$activity[thisExp$SV==FALSE])
        mean1 = mean(thisExp$activity[thisExp$SV==TRUE])
        test = t.test(thisExp$activity[thisExp$SV], thisExp$activity[!thisExp$SV], var.equal = FALSE, alternative = "two.sided")
        thisExp$SV = factor(thisExp$SV, levels=c(TRUE,FALSE))
        cohens = thisExp%>%rstatix::cohens_d(activity ~ SV, var.equal = FALSE)
        
        ## Prepare output
        out = c(thisSig, cor$estimate, cor$p.value, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
        return(out)
    })))
    
    colnames(tests) = c("Signature", "cor.rho", "cor.pval", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
    tests[,2:8]=sapply(2:8, function(x)as.numeric(tests[,x]))
    
    # Correct p.values
    tests$cor.padj = p.adjust(tests$cor.pval,method = "BH")
    tests$diff.padj = p.adjust(tests$diff.pval,method = "BH")
    
    # Create output list to save at the end
    lOut[[paste0("Num",type.sv)]] = tests[,c(1:3,10)]
    lOut[[type.sv]] = tests[,c(1,4:9,11)]
}

# save results for plotting
saveRDS(lOut, file.path(INPUT_DIR, "lCorrelations_MutSignatures_Genomicdata_PPCG.rds"))

### PLOT SIGNATURES & GENOMIC DATA #############################################
lOut = readRDS(file.path(INPUT_DIR, "lCorrelations_MutSignatures_Genomicdata_PPCG.rds"))

### Correlations
# Labels
CLASSLABELS = names(lOut)[grep("Num",names(lOut))]
# rm=c("NumLocal.2.jumps","NumTemplated.insertion","NumTrans.plus","NumComplex.unclassified","NumFoldback","NumBalanced.inversion","NumBalanced.translocation","NumUnbalanced.inversion","NumUnbalanced.translocation")
rm="NumComplex.unclassified"
CLASSLABELS = CLASSLABELS[!CLASSLABELS%in%rm]

# Data
dtOut = rbindlist(lOut[CLASSLABELS], idcol = T)

## Prepare data for plotting
# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
colnames(dtOut)[1]="variable"

dtOut$Signature = factor(dtOut$Signature, levels = unique(dtOut$Signature))
dtOut$variable = factor(dtOut$variable, levels = c("NumWholeCNAs","NumAmps","NumKataegis","NumChromothripsis",
                                                   "NumChromoplexy","NumLocal.2.jumps","NumTemplated.insertion",
                                                   "NumTrans.plus","NumFoldback","NumBalanced.inversion",
                                                   "NumUnbalanced.inversion","NumBalanced.translocation",
                                                   "NumUnbalanced.translocation","NumDeletion",
                                                   "NumTandem.duplication"))

# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$cor.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))


# Plot
# dtOut = fread(paste0=c(INPUT_DIR,"/EXDFig4a_sigs_genomicfeats.tsv))
# Remove non-significant results
dtOut.sig = dtOut[dtOut$qval == "<0.01",]

p1 = ggplot(dtOut, aes(x = Signature, y = variable, fill = cor.rho)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Genomic features") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + 
    theme(axis.text.y = element_text(hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtOut.sig, aes(x = Signature, y = variable, shape = qval), size = 1.5) +
    labs(subtitle="Number of genomic events", fill = "Spearman rho", shape = "Spearman correlation\nq-value")


### Mean differences
# Labels
CLASSLABELS = names(lOut)[!names(lOut)%in%c(CLASSLABELS,rm)]
# rm=c("Local.2.jumps","Templated.insertion","Trans.plus","Complex.unclassified","Foldback","Balanced.inversion","Balanced.translocation","Unbalanced.inversion","Unbalanced.translocation")
CLASSLABELS = CLASSLABELS[!CLASSLABELS%in%rm]

# Data
dtOut = rbindlist(lOut[CLASSLABELS], idcol = T)

## Prepare data for plotting
# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
colnames(dtOut)[1]="variable"
dtOut$Signature = factor(dtOut$Signature, levels = unique(dtOut$Signature))
dtOut$variable = factor(dtOut$variable, levels = CLASSLABELS)

# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$diff.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))


# Plot
# dtOut = fread(paste0=c(INPUT_DIR,"/EXDFig4b_sigs_genomicfeats.tsv))
# Remove non-significant results
dtOut.sig = dtOut[dtOut$qval == "<0.01",]

p2 = ggplot(dtOut, aes(x = Signature, y = variable, fill = cohens.d)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Genomic features") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtOut.sig, aes(x = Signature, y = variable, shape = qval), size = 1.5) +
    labs(subtitle="Presence of genomic event", fill = "Cohen's d", shape = "Wilcoxon's test\nq-value")

# Extended data figure 4
# correlations for EXDFig4a
# mean differences for EXDFig4b
png(file=paste0(PLOTS_DIR, "/EXDFig4_MutSignatures_GenomicData_Filt_PPCG.png"), width = 8, height = 6, units = "in", res = 300)
print(ggpubr::ggarrange(p1,p2,ncol=1,nrow=2,align = "v"))
dev.off()


################################################################################
### CIN CLUSTERS ###############################################################

# run the "4_association_IMFacts_genomic_features.R" script


################################################################################
### Non-CIN CLUSTERS ###########################################################

# Get clusters & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,199)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "cluster_id","signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp=dtExp[dtExp$cluster_id!="",]

# Correlation test for each signature and cluster
allSigs = levels(dtExp$signature)
allClus = unique(dtExp$cluster_id)
lClust=list()
for(thisClust in allClus){
    
    dtExp$thisClus=ifelse(dtExp$cluster_id==thisClust,TRUE,FALSE)
    
    tests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
        
        # dataset
        thisExp = dtExp[dtExp$signature == thisSig, ]
        thisExp = thisExp[!is.na(thisExp$activity),]
        # if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
        if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
        if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
        if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
        
        # differences between presence/absence
        mean2 = mean(thisExp$activity[thisExp$thisClus==FALSE])
        mean1 = mean(thisExp$activity[thisExp$thisClus==TRUE])
        test = t.test(thisExp$activity[thisExp$thisClus], thisExp$activity[!thisExp$thisClus], var.equal = FALSE, alternative = "two.sided")
        thisExp$thisClus = factor(thisExp$thisClus, levels=c(TRUE,FALSE))
        cohens = thisExp%>%rstatix::cohens_d(activity ~ thisClus, var.equal = FALSE)
        
        ## Prepare output
        out = c(thisSig, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
        return(out)
    })))
    
    colnames(tests) = c("Signature", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
    tests[,2:6]=sapply(2:6, function(x)as.numeric(tests[,x]))
    
    # Correct p.values
    tests$diff.padj = p.adjust(tests$diff.pval,method = "BH")
    
    # Create output list to save at the end
    lClust[[thisClust]]=tests
}

## Plot differences
dtClust = rbindlist(lClust, idcol = T)

# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
colnames(dtClust)[1]="cluster_id"
dtClust$Signature = factor(dtClust$Signature, levels = unique(dtClust$Signature))
dtClust$cluster_id = factor(dtClust$cluster_id, levels = c(paste0("nonCIN.IMF",c(1:4))))

# save results --> for plotting SuppFig20a
write.table(x = dtClust,
            file = file.path(INPUT_DIR,
                             "Table_Ttest_MutSignatures_NonCIN_Clusters_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# Values are already q-values (see lapply above)
dtClust = fread(file = file.path(INPUT_DIR, "Table_Ttest_MutSignatures_NonCIN_Clusters_PPCG.txt"))
dtClust$qval = cut(dtClust$diff.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                   labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

dtClust$cohens.d[dtClust$cohens.d > 3]=3
dtClust$cohens.d[dtClust$cohens.d < -3]=-3

# Remove non-significant results
dtClust.sig = dtClust[dtClust$magnitud!="small" & dtClust$magnitud!="negligible",]
dtClust.sig = dtClust.sig[dtClust.sig$qval=="<0.05" | dtClust.sig$qval=="<0.01",]

# Plot
p = ggplot(dtClust, aes(x = Signature, y = cluster_id, fill = cohens.d)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtClust.sig, aes(x = Signature, y = cluster_id, shape = qval), size = 1.5) +
    labs(subtitle="", fill = "Cohen's d", shape = "Wilcoxon's test\nq-value")

pdf(file=paste0(OUTPUT_DIR, "/SuppFig20a_MutSignatures_NonCIN_Clusters_PPCG.pdf"), width = 150/25.4, height = 100/25.4)
print(p)
dev.off()


################################################################################
### COUNTRIES ##################################################################

# Get clusters & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,104:123,144:153,48:53,27:34,4)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "country","signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp=dtExp[!is.na(dtExp$country),]

# Correlation test for each signature and cluster
allSigs = levels(dtExp$signature)
allCont = unique(dtExp$country)
lCont=list()
for(thisCont in allCont){
    
    dtExp$thisCont=ifelse(dtExp$country==thisCont,TRUE,FALSE)
    
    tests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
        
        # dataset
        thisExp = dtExp[dtExp$signature == thisSig, ]
        thisExp = thisExp[!is.na(thisExp$activity),]
        if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
        if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sv.samps,]}
        if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%sbs.samps,]}
        if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%ids.samps,]}
        
        # differences between presence/absence
        mean2 = mean(thisExp$activity[thisExp$thisCont==FALSE])
        mean1 = mean(thisExp$activity[thisExp$thisCont==TRUE])
        test = t.test(thisExp$activity[thisExp$thisCont], thisExp$activity[!thisExp$thisCont], var.equal = FALSE, alternative = "two.sided")
        thisExp$thisCont = factor(thisExp$thisCont, levels=c(TRUE,FALSE))
        cohens = thisExp%>%rstatix::cohens_d(activity ~ thisCont, var.equal = FALSE)
        
        ## Prepare output
        out = c(thisSig, mean1, mean2, mean1-mean2, test$p.value, cohens$effsize, as.character(cohens$magnitude))
        return(out)
    })))
    
    colnames(tests) = c("Signature", "mean.yes", "mean.no", "mean.diff", "diff.pval", "cohens.d", "magnitud")
    tests[,2:6]=sapply(2:6, function(x)as.numeric(tests[,x]))
    
    # Correct p.values
    tests$diff.padj = p.adjust(tests$diff.pval,method = "BH")
    
    # Create output list to save at the end
    lCont[[thisCont]]=tests
}

## Plot differences
dtCont = rbindlist(lCont, idcol = T)

# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
colnames(dtCont)[1]="country"
dtCont$Signature = factor(dtCont$Signature, levels = unique(dtCont$Signature))
dtCont$country = as.factor(dtCont$country)

# save for plotting SuppFig30
write.table(x = dtCont,
            file = file.path(INPUT_DIR,
                             "Table_Ttest_MutSignatures_Country_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# Values are already q-values (see lapply above)
dtCont = fread(file = file.path(INPUT_DIR, "Table_Ttest_MutSignatures_Country_PPCG.txt"))
dtCont$qval = cut(dtCont$diff.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                   labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

dtCont$cohens.d[dtCont$cohens.d > 3]=3
dtCont$cohens.d[dtCont$cohens.d < -3]=-3

# Remove non-significant results
dtCont.sig = dtCont[dtCont$magnitud!="small" & dtCont$magnitud!="negligible",]
dtCont.sig = dtCont.sig[dtCont.sig$qval=="<0.05" | dtCont.sig$qval=="<0.01",]

# Plot
p = ggplot(dtCont, aes(x = Signature, y = country, fill = cohens.d)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Country") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtCont.sig, aes(x = Signature, y = country, shape = qval), size = 1.5) +
    labs(subtitle="", fill = "Cohen's d", shape = "Wilcoxon's test\nq-value")

pdf(file=paste0(PLOTS_DIR, "/SuppFig30_MutSignatures_Country_PPCG.pdf"), width = 150/25.4, height = 100/25.4)
print(p)
dev.off()
