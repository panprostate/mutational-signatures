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

# Create directories for outputs
OUTPUT_DIR=file.path(BASE,"outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(BASE,"plots")
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)

### PLOT THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(size = 0.5), 
             axis.ticks = element_line(size = 0.5),
             axis.ticks.length = unit(.1, "cm"))

### FUNCTIONS
twoMatCorr = function(MAT1, MAT2, OUTTAB, OUTFIG, AXISLABEL) {
    
    ## Adjust order
    # All samples for which we have sigs are in the SBS data
    if(sum(! rownames(MAT1) %in% rownames(MAT2)) == 0) {
        MAT2Filt = MAT2[ match(rownames(MAT1), rownames(MAT2)), ]
        identical(rownames(MAT1), rownames(MAT2Filt))
    } else { 
        warning("Rownames of matrix 1 not all present in matrix 2.")
        
        ## Filter both matrices to contain the same samples
        MAT2Filt = MAT2[ rownames(MAT2) %in% rownames(MAT1), ]
        MAT1 = MAT1[ rownames(MAT1) %in% rownames(MAT2), ]
        
        ## Order each according to one of the matrices
        MAT2Filt = MAT2Filt[ match(rownames(MAT1), rownames(MAT2Filt)), ]
        
        identical(rownames(MAT1), rownames(MAT2Filt))
    }
    
    # Calculate p-values for the correlations
    allSigs = colnames(MAT1)
    allSBS = colnames(MAT2Filt)
    lSpear2 = lapply(allSigs, function(thisCS) {
        
        lSBS = lapply(allSBS, function(thisSBS) {
            corTest = cor.test(MAT2Filt[, thisSBS], MAT1[, thisCS], method = "spearman", 
                               exact = FALSE)
            out = c(thisCS, thisSBS, signif(corTest$estimate, 4), signif(corTest$p.value, 4))
            return(out)
        })
        
        dtSBS = data.table(do.call(rbind, lSBS))
        colnames(dtSBS) = c("CSsig", "SBSsig", "Spearman", "pVal")
        dtSBS$Spearman = as.numeric(dtSBS$Spearman)
        dtSBS$pVal = as.numeric(dtSBS$pVal)
        dtSBS$pAdj = p.adjust(dtSBS$pVal, method = "BH")
        
        return(dtSBS)
        
    })
    
    dtSpear2 = rbindlist(lSpear2)
    
    # Save output and plot
    write.table(dtSpear2, OUTTAB, sep = "\t", 
                row.names = FALSE, col.names = TRUE, quote = FALSE)
    
    # Plot only significant relationships
    dtSpear2$Spearman[ dtSpear2$pAdj > 0.05 ] = NA
    dtSpear2$CSsig = factor(dtSpear2$CSsig, levels = allSigs)
    dtSpear2$SBSsig = factor(dtSpear2$SBSsig, levels = allSBS)
    pSBS2 = ggplot(dtSpear2, aes(x = SBSsig, y = CSsig, fill = Spearman)) + geom_tile() +
        scale_x_discrete(drop = FALSE, guide = guide_axis(angle = 90)) + scale_y_discrete(drop = FALSE) +
        theme(legend.position = "bottom", axis.text = element_text(size = 7), 
              aspect.ratio = ncol(MAT1)/ncol(MAT2Filt)) +
        scale_fill_gradient2(na.value = "white") + xlab(AXISLABEL) + ylab("CIN signatures") +
        labs(fill = "Spearman\ncorrelation") + coord_capped_cart(left = "both", bottom = "both")
    
    # cairo_pdf(paste0(OUTFIG, ".pdf"), width = 180/25.4, height = 2.5)
    # print(pSBS2); dev.off()
    # ggsave(paste0(OUTFIG, ".svg"), pSBS2, width = 180/25.4, height = 2.5)
    ggsave(paste0(OUTFIG, ".png"), pSBS2, width = 160, height = 80, units = "mm")
    
    return(pSBS2)
}

### LOAD FILES
# Main table with signatures
PPCG.TABLE = read.table(file.path(BASE,"data","ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
cin.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)] #578
sv.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$no_cSV_sig_prop==0 & !is.na(PPCG.TABLE$no_cSV_sig_prop)] #824
sbs.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden)] #960
ids.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$ID_burden>=10 & !is.na(PPCG.TABLE$ID_burden)] #856
PPCG.TABLE.CIN = PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin.samps,]
PPCG.TABLE.CIN = PPCG.TABLE.CIN[PPCG.TABLE.CIN$WGS_AssayID%in%sv.samps,]
PPCG.TABLE.CIN = PPCG.TABLE.CIN[PPCG.TABLE.CIN$WGS_AssayID%in%ids.samps,]

# Matrix with CIN exposures for downstream comparisons
CIN.EXPS=PPCG.TABLE.CIN[,24:31]
row.names(CIN.EXPS)=PPCG.TABLE.CIN$WGS_AssayID
colnames(CIN.EXPS)=sub("_prop","",colnames(CIN.EXPS))

################################################################################
### SBS SIGNATURES #############################################################
# Map sample names from both matrixes => retain only the name of the tumour sample
SBS=PPCG.TABLE.CIN[,97:116]
row.names(SBS)=PPCG.TABLE.CIN$WGS_AssayID
colnames(SBS)=sub("_prop","",colnames(SBS))


### ID SIGNATURES #############################################################
# Map sample names from both matrixes => retain only the name of the tumour sample
ID=PPCG.TABLE.CIN[,137:146]
row.names(ID)=PPCG.TABLE.CIN$WGS_AssayID
colnames(ID)=sub("_prop","",colnames(ID))

### SV SIGNATURES #############################################################
# Map sample names from both matrixes => retain only the name of the tumour sample
SV=PPCG.TABLE.CIN[,45:50]
row.names(SV)=PPCG.TABLE.CIN$WGS_AssayID
colnames(SV)=sub("_prop","",colnames(SV))


### CORRELATION ACROSS ALL SIGNATURES ##########################################
mSIGS=cbind(SBS,ID,SV,CIN.EXPS)
cSIGS=Hmisc::rcorr(as.matrix(mSIGS), type = "spearman")
cSIGS.cor=cSIGS$r
cSIGS.cor[is.nan(cSIGS.cor)]<-0
cSIGS.pval=cSIGS$P
cSIGS.pval[is.na(cSIGS.pval)]<-0

png(file=paste0(PLOTS_DIR, "/Fig4a_MutSignatures_Spearman_PPCG_dCIN.png"), width = 120/25.4, height = 120/25.4, units = "in", res = 300)
pSigs = corrplot::corrplot(cSIGS.cor, type="upper", method="color", order="original", 
                           p.mat = cSIGS.pval, sig.level = 0.001, insig = "blank",
                           tl.col="black", tl.srt=90, tl.cex=0.5)
dev.off()


################################################################################
### KATAEGIES ##################################################################

# Kataegis calls
KAT=file.path(BASE, "PPCG_data/Somatic_variants/Kataegis")
KAT=fread(paste0(KAT,"/PPCG_Kataegis_Calls_02_June_2021.tsv"))

# Map sample names
KAT=KAT[KAT$PPCG_Sample_ID%in%PPCG.TABLE$WGS_AssayID,] #550 events
# Count the number of kataegic events in samples => this file contain the high quality calls
dfKat = data.frame(table(KAT$PPCG_Sample_ID)) #220 samples
# Join with activities
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31)]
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

# Get table for plotting correlations
dtPlotVals = melt(dtTests[,1:2], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,10)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pKAT = ggplot(dtPlot, 
              aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's Rho", y = "-log(q-value)", title = "Number of kataegis") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/NumKataegies_PPCG.png"), pKAT, width = 90/25.4, height = 90/25.4)

# Get table for plotting mean differences between samples with and without kataegis
dtPlotVals = melt(dtTests[,c(1,6)], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,11)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pKAT = ggplot(dtPlot, 
              aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Cohen's d", y = "-log(q-value)", title = "Kataegis") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/Kataegies_PPCG.png"), pKAT, width = 90/25.4, height = 90/25.4)


################################################################################
### WGD ########################################################################

# Get WGD & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31,70)]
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

# Get table for plotting mean differences between samples with and without WGD
dtPlotVals = melt(dtTests[,c(1,6)], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,8)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pWGD = ggplot(dtPlot, 
              aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
    # xlim(-0.5,1.5) +
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Cohens' d", y = "-log(q-value)", 
         title = "Whole-genome duplication: T test for samples with activities above zero") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/WGD_PPCG.png"), pWGD, width = 90/25.4, height = 90/25.4)

# save for suppl figure
ggsave(file.path(PLOTS_DIR, "outputs/WGD_PPCG.svg"), pWGD, width = 90/25.4, height = 90/25.4)


################################################################################
### WHOLE/ARM CHROMOSOME CNAs ##################################################
# Join activities & number of whole/arm alterations
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31)]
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

# Get table for plotting correlations
dtPlotVals = melt(dtTests[,1:2], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,10)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pAN = ggplot(dtPlot, 
             aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf)+ 
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's Rho", y = "-log(q-value)", title = "Number of whole/arm-chromosome CNAs") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/NumWhole-chromosome_CNAs_PPCG.png"), pAN, width = 90/25.4, height = 90/25.4)


# Get table for plotting mean differences between samples with and without kataegis
dtPlotVals = melt(dtTests[,c(1,8)], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,11)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pAN2 = ggplot(dtPlot, 
              aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Cohens'd", y = "-log(q-value)", 
         title = "Presence of Whole/arm-chromosome CNAs") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/Whole-chromosome_CNAs_PPCG.png"), pAN2, width = 90/25.4, height = 90/25.4)

# save for suppl figure
ggsave(file.path(PLOTS_DIR, "outputs/Whole-chromosome_CNAs_PPCG.svg"), pAN2, width = 90/25.4, height = 90/25.4)


################################################################################
### FOCAL AMPLIFICATIONS #######################################################
# Join activities & number of focal amplifications
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31)]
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

# Get table for plotting correlations
dtPlotVals = melt(dtTests[,1:2], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,10)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pAmp = ggplot(dtPlot, 
              aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Spearman's Rho", y = "-log(q-value)", title = "Number of focal amplifications") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/NumFocalAmps_PPCG.png"), pAmp, width = 90/25.4, height = 90/25.4)


# Get table for plotting mean differences between samples with and without kataegis
dtPlotVals = melt(dtTests[,c(1,8)], id.vars = "Signature")
dtPlotAdj = melt(dtTests[,c(1,11)], id.vars = "Signature")
dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
colnames(dtPlot) = c("Signature","Correlation","PAdj")

dtPlot$PlotPadj = -log(dtPlot$PAdj)
dtPlot$Significant = dtPlot$PAdj < 0.05

pAmp2 = ggplot(dtPlot, 
               aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
    geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
    coord_capped_cart(left = "both", bottom = "both") +
    labs(x = "Cohens' d", y = "-log(q-value)", 
         title = "Presence of focal amplifications") + 
    geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
    # theme(legend.position = c(0.3, 0.8)) +
    scale_colour_manual(values = c("grey80", "black"))
ggsave(file.path(PLOTS_DIR, "outputs/FocalAmps_PPCG.png"), pAmp2, width = 90/25.4, height = 90/25.4)

# save for suppl figure
ggsave(file.path(PLOTS_DIR, "outputs/FocalAmps_PPCG.svg"), pAmp2, width = 90/25.4, height = 90/25.4)


################################################################################
### COMPLEX & SIMPLE SVs #######################################################

cSVs = read.table(file.path(BASE,"PPCG_data", "Somatic_variants/cSV", "complex_SV_class_count.txt"), sep = "\t", header = T)
sSVs = read.table(file.path(BASE,"PPCG_data", "Somatic_variants/cSV", "simple_SV_class_count.txt"), sep = "\t", header = T)
SVs = left_join(cSVs,sSVs,by="tumour")
SVs[is.na(SVs)]=0
colnames(SVs)[1]="PPCG_Sample_ID"

# Join activities & number of SVs
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31)]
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
    
    # Get table for plotting correlations
    dtPlotVals = melt(tests[,1:2], id.vars = "Signature")
    dtPlotAdj = melt(tests[,c(1,10)], id.vars = "Signature")
    dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
    colnames(dtPlot) = c("Signature","Correlation","PAdj")
    
    dtPlot$PlotPadj = -log(dtPlot$PAdj)
    dtPlot$Significant = dtPlot$PAdj < 0.05
    
    pSV = ggplot(dtPlot, 
                  aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
        geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
        coord_capped_cart(left = "both", bottom = "both") +
        labs(x = "Spearman's Rho", y = "-log(q-value)", title = paste0("Number of ",type.sv)) + 
        geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
        # theme(legend.position = c(0.3, 0.8)) +
        scale_colour_manual(values = c("grey80", "black"))
    ggsave(file.path(PLOTS_DIR, paste0("outputs/Num",type.sv,"_PPCG.png")), pSV, width = 90/25.4, height = 90/25.4)
    
    
    # Get table for plotting mean differences between samples with and without kataegis
    dtPlotVals = melt(tests[,c(1,8)], id.vars = "Signature")
    dtPlotAdj = melt(tests[,c(1,11)], id.vars = "Signature")
    dtPlot = left_join(dtPlotVals[,c(1,3)],dtPlotAdj[,c(1,3)],by="Signature")
    colnames(dtPlot) = c("Signature","Correlation","PAdj")
    
    dtPlot$PlotPadj = -log(dtPlot$PAdj)
    dtPlot$Significant = dtPlot$PAdj < 0.05
    
    pSV2 = ggplot(dtPlot, 
                   aes(x = Correlation, y = PlotPadj, colour = Significant)) + 
        geom_point() + geom_text_repel(aes(label = ifelse(PAdj < 0.05, Signature, "")), size = 2, force = 15, max.overlaps = Inf) + 
        coord_capped_cart(left = "both", bottom = "both") +
        labs(x = "Cohens' d", y = "-log(q-value)", 
             title = paste0("Presence of ",type.sv)) + 
        geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed") +
        # theme(legend.position = c(0.3, 0.8)) +
        scale_colour_manual(values = c("grey80", "black"))
    ggsave(file.path(PLOTS_DIR, paste0("outputs/",type.sv,"_PPCG.png")), pSV2, width = 90/25.4, height = 90/25.4)
}


#### PLOT SIGNATURES & GENOMIC DATA ###########################################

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
write.table(x = dtOut,
            file = file.path(OUTPUT_DIR,
                             "Table_Spearman_MutSignatures_Genomicdata_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$cor.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtOut.sig = dtOut[dtOut$qval == "<0.01",]


# Plot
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

# write.table(x = dtOut,
#             file = file.path(OUTPUT_DIR,
#                              "Table_Ttest_MutSignatures_Genomicdata_PPCG.txt"),
#             row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)



# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$diff.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
# dtOut.sig = dtOut[dtOut$qval != ">0.15" & dtOut$qval != "<0.15",]
# dtOut.sig = dtOut.sig[dtOut.sig$magnitud!="small" & dtOut.sig$magnitud!="negligible",]
dtOut.sig = dtOut[dtOut$qval == "<0.01",]


# Plot
p2 = ggplot(dtOut, aes(x = Signature, y = variable, fill = cohens.d)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Genomic features") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtOut.sig, aes(x = Signature, y = variable, shape = qval), size = 1.5) +
    labs(subtitle="Presence of genomic event", fill = "Cohen's d", shape = "Wilcoxon's test\nq-value")

png(file=paste0(PLOTS_DIR, "/SuppFig10_MutSignatures_GenomicData_Filt_PPCG.png"), width = 8, height = 6, units = "in", res = 300)
print(ggpubr::ggarrange(p1,p2,ncol=1,nrow=2,align = "v"))
dev.off()

# save for Supp Figure
pdf(file=paste0(PLOTS_DIR, "/SuppFig10_MutSignatures_GenomicData_PPCG.pdf"), width = 180/25.4, height = 150/25.4)
print(p1)
dev.off()


################################################################################
### CIN CLUSTERS ###############################################################

# Get clusters & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31,192)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "cluster_id","signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp=dtExp[!is.na(dtExp$cluster_id),]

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
        if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$PPCG_Sample_ID%in%cin.samps,]}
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
dtClust$cluster_id = factor(dtClust$cluster_id, levels = c(paste0("Cluster-",c(1:8))))
write.table(x = dtClust,
            file = file.path(OUTPUT_DIR,
                             "Table_Ttest_MutSignatures_Clusters_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# Values are already q-values (see lapply above)
dtClust$qval = cut(dtClust$diff.padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

dtClust$cohens.d[dtClust$cohens.d > 3]=3
dtClust$cohens.d[dtClust$cohens.d < -3]=-3

# Remove non-significant results
dtClust.sig = dtClust[dtClust$magnitud!="small" & dtClust$magnitud!="negligible",]
dtClust.sig = dtClust.sig[dtClust.sig$qval=="<0.05" | dtClust.sig$qval=="<0.01",]

# Plot
p1 = ggplot(dtClust, aes(x = Signature, y = cluster_id, fill = cohens.d)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Mutational signatures") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtClust.sig, aes(x = Signature, y = cluster_id, shape = qval), size = 1.5) +
    labs(subtitle="", fill = "Cohen's d", shape = "Wilcoxon's test\nq-value")

pdf(file=paste0(PLOTS_DIR, "/Fig4c_MutSignatures_Clusters_PPCG.pdf"), width = 150/25.4, height = 100/25.4)
print(p)
dev.off()


################################################################################
### Non-CIN CLUSTERS ###########################################################

# Get clusters & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,193)]
dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("PPCG_Sample_ID", "cluster_id","signature","activity")
dtExp$signature=sub("_prop","",dtExp$signature)
dtExp$signature=factor(as.character(dtExp$signature), levels = unique(as.character(dtExp$signature)))
dtExp=dtExp[!is.na(dtExp$cluster_id),]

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
dtClust$cluster_id = factor(dtClust$cluster_id, levels = c(paste0("nonCIN.Cluster-",c(1:4))))
write.table(x = dtClust,
            file = file.path(OUTPUT_DIR,
                             "Table_Ttest_MutSignatures_NonCIN_Clusters_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# Values are already q-values (see lapply above)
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

pdf(file=paste0(OUTPUT_DIR, "/SuppFig22_MutSignatures_NonCIN_Clusters_PPCG.pdf"), width = 150/25.4, height = 100/25.4)
print(p)
dev.off()


################################################################################
### COUNTRIES ##################################################################

# Get clusters & activities
# Join with activities
EXPS=PPCG.TABLE[,c(3,97:116,137:146,45:50,24:31,4)]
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
write.table(x = dtCont,
            file = file.path(OUTPUT_DIR,
                             "Table_Ttest_MutSignatures_Country_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


# Values are already q-values (see lapply above)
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

pdf(file=paste0(PLOTS_DIR, "/SuppFig29_MutSignatures_Country_PPCG.pdf"), width = 150/25.4, height = 100/25.4)
print(p)
dev.off()
