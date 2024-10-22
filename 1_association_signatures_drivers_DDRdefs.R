################################################################################
## This script documents the correlation of signature exposures with driver mutations 
## and deficiencies in DDR pathways in the PPCG cohort 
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

### LOAD FILES
# Main table with signatures
PPCG.TABLE = read.table(file.path(BASE,"data","ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden),] #960
cin.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)] #578
sv.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$no_cSV_sig_prop==0 & !is.na(PPCG.TABLE$no_cSV_sig_prop)] #824
sbs.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden)] #960
ids.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$ID_burden>=10 & !is.na(PPCG.TABLE$ID_burden)] #856

# Clinical data
CLINDAT=fread(paste0(BASE,"/data/PPCGBasicDataV212024_DATA_2024-09-19.csv"))
colnames(CLINDAT)[3]="PPCG_Donor_ID"
METADAT=fread(paste0(METADAT,"/data/Sample_Donor_Tissue_Origin_01_June_2020.csv"))

DATA=left_join(METADAT, CLINDAT, by="PPCG_Donor_ID")
DATA$Age = as.numeric(DATA$age_at_tumour_collection)
DATA$Age_group = ifelse(DATA$Age<=55,"<=55",">55")
colnames(DATA)[3]="WGS_AssayID"
PPCG.TABLE=left_join(PPCG.TABLE,DATA,by="WGS_AssayID")

# Mutations in key genes & select samples with cin
MUTS = readRDS(file=paste0(BASE,"/data/MutationHits_KeyCancerGenes_in_PPCG.rds"))
MUTS$PTEN[MUTS$PTEN=="NO, YES"]="NO"
# Add ETS info
ETS = PPCG.TABLE[,c(3,16)]
colnames(ETS)[1]="sample"
ETS$ETS[ETS$ETS=="FALSE"]="NO"
ETS$ETS[ETS$ETS=="TRUE"]="YES"
MUTS = left_join(MUTS,ETS,by="sample")

# Matrix with sig exposures for downstream comparisons
EXPS=PPCG.TABLE[,c(3,117:136,147:156,38:43,84:91)]
row.names(EXPS)=PPCG.TABLE$WGS_AssayID
colnames(EXPS)=sub("_scaled","",colnames(EXPS))

# Sigs order for plotting
SigOrder=c("SBS1","SBS5","ID5","CX1","CX4","SBS2","SBS13","SBS3","ID6","cSV6","CX3","SBS8","cSV5",
           "cSV4","CX2","CX5","cSV1","CX8","CX11","cSV3","SBS15","SBS21","SBS44","ID1","ID2",
           "SBS28","ID8","cSV2","SBS38","ID3","SBS17a","SBS17b","SBS18","SBS22b",
           "SBS34","SBS37","SBS40a","SBS40b","ID4","ID9","ID12","CX7","SBSD","ID83C")


################################################################################
### PREVALENCE OF DRIVER MUTATIONS #############################################
MUTS=MUTS[MUTS$sample%in%PPCG.TABLE$WGS_AssayID,]
dtPrev=c()
for(i in 2:ncol(MUTS)){
    
    tab=table(MUTS[,i])
    if(length(tab)>1){n=tab[2]}else{n=0}
    dtPrev=rbind(dtPrev,c(colnames(MUTS)[i],n,n/nrow(MUTS)))
}
dtPrev=as.data.frame(dtPrev)
colnames(dtPrev)=c("gene","n.samps","prevalence")
dtPrev[,2:3]=sapply(2:3, function(x) as.numeric(dtPrev[,x]))

muts=MUTS[MUTS$sample%in%cin.samps,]
dtPrev.cin=c()
for(i in 2:ncol(muts)){
    tab=table(muts[,i])
    if(length(tab)>1){n=tab[2]}else{n=0}
    dtPrev.cin=rbind(dtPrev.cin,c(colnames(muts)[i],n,n/nrow(muts)))
}
dtPrev.cin=as.data.frame(dtPrev.cin)
colnames(dtPrev.cin)=c("gene","n.samps","prevalence")
dtPrev.cin[,2:3]=sapply(2:3, function(x) as.numeric(dtPrev.cin[,x]))
dtPrev.cin=dtPrev.cin[order(-dtPrev.cin$n.samps),]
dtPrev.cin$gene=factor(dtPrev.cin$gene,levels = c(dtPrev.cin$gene))

muts=MUTS[!MUTS$sample%in%cin.samps,]
dtPrev.nocin=c()
for(i in 2:ncol(muts)){
    tab=table(muts[,i])
    if(length(tab)>1){n=tab[2]}else{n=0}
    dtPrev.nocin=rbind(dtPrev.nocin,c(colnames(muts)[i],n,n/nrow(muts)))
}
dtPrev.nocin=as.data.frame(dtPrev.nocin)
colnames(dtPrev.nocin)=c("gene","n.samps","prevalence")
dtPrev.nocin[,2:3]=sapply(2:3, function(x) as.numeric(dtPrev.nocin[,x]))
dtPrev.nocin=dtPrev.nocin[order(-dtPrev.nocin$n.samps),]
dtPrev.nocin$gene=factor(dtPrev.nocin$gene,levels = c(dtPrev.nocin$gene))


p1 = ggplot(dtPrev.cin, aes(x=gene, y=prevalence)) +
    geom_bar(stat = "identity") +
    scale_y_continuous(expand = c(0, 0), limits = c(0,0.6)) +
    theme(axis.text.x = element_text(vjust = 0.5, hjust=1, angle = 90)) +
    theme(axis.text.y = element_text(vjust = 0.5, hjust=1)) + 
    theme(panel.background = element_blank()) +
    labs(subtitle="Samples with CIN",y = "Prevalence (%)", x = "Driver genes")

p2 = ggplot(dtPrev.nocin, aes(x=gene, y=prevalence)) +
    geom_bar(stat = "identity") +
    scale_y_continuous(expand = c(0, 0), limits = c(0,0.6)) +
    theme(axis.text.x = element_text(vjust = 0.5, hjust=1, angle = 90)) +
    theme(axis.text.y = element_text(vjust = 0.5, hjust=1)) + 
    theme(panel.background = element_blank()) +
    labs(subtitle="Samples without CIN",y = "Prevalence (%)", x = "Driver genes")

p=ggpubr::ggarrange(p1,p2,ncol=1,nrow=2,align = "h")
ggsave(paste0(PLOTS_DIR, "/SuppFigXX_DriverMut_Prevalence.png"), p, width = 100, height = 120, units = "mm")

# Compare prevalence between cin and no cin samples
dtFisher=c()
for(i in 2:ncol(MUTS)){
    # cin samps
    muts=MUTS[MUTS$sample%in%cin.samps,]
    tab.cin=table(muts[,i])
    if(length(tab.cin)==1){tab.cin=c(tab.cin,0)}
    
    # no.cin samps
    muts=MUTS[!MUTS$sample%in%cin.samps,]
    tab.nocin=table(muts[,i])
    if(length(tab.nocin)==1){tab.nocin=c(tab.nocin,0)}
    
    # fisher
    ftest=fisher.test(rbind(tab.cin,tab.nocin))
    dtFisher=rbind(dtFisher,c(colnames(MUTS)[i],tab.cin[2]/sum(tab.cin),tab.nocin[2]/sum(tab.nocin),
                              ftest$estimate,ftest$p.value))
}
dtFisher=as.data.frame(dtFisher)
colnames(dtFisher)=c("gene","cin.yes.freq","nocin.yes.freq","OR","p.val")
dtFisher[,2:5]=sapply(2:5, function(x) as.numeric(dtFisher[,x]))
dtFisher$q.val=p.adjust(as.numeric(dtFisher$p.val), method = "BH")
dtFisher$significat=ifelse(dtFisher$q.val<0.5,"Yes","No")


################################################################################
### T-TEST SIGNATURE LEVELS IN DRIVERS #########################################
nocn.samps=PPCG.TABLE$WGS_AssayID[is.na(PPCG.TABLE$NoCIN_prop)] #60
EXPS=EXPS[!EXPS$WGS_AssayID%in%nocn.samps,] #900 samples => these are samples with sufficient purity (better quality for calling variants)

dtExp=reshape2::melt(EXPS)
colnames(dtExp)=c("sample","signature","activity")
dtExp$signature=gsub("_sig_","",dtExp$signature)
dtExp$signature=factor(dtExp$signature, levels = SigOrder)

dtMUTS = reshape2::melt(MUTS, id = "sample")
colnames(dtMUTS)=c("sample","gene","hit")

allDrivers = as.character(unique(dtMUTS$gene))
allSigs = levels(dtExp$signature)
allGroups = c("All","EO","LO")

lTests = lapply(allSigs, function(sig) {
    dtDriverTests = c()
    print(sig)
    
    thisSig = dtExp[dtExp$signature == sig, ]
    thisSig = thisSig[!is.na(thisSig$activity),]
    if(sig%in%c(paste0("CX",c(1:5,7,8,11)))){thisSig = thisSig[thisSig$sample%in%cin.samps,]} #>= 20CNAs
    if(sig%in%c(paste0("cSV",c(1:6)))){thisSig = thisSig[thisSig$sample%in%sv.samps,]} #>= 5 cSV
    if(sig%in%colnames(EXPS[,2:21])){thisSig = thisSig[thisSig$sample%in%sbs.samps,]} #>= 100 SNVs
    if(sig%in%colnames(EXPS[,22:31])){thisSig = thisSig[thisSig$sample%in%ids.samps,]} #>= 10 IDs
    
    
    for(group in allGroups){
        print(group)
        # dataset
        if(group=="All"){thisGroup = thisSig}
        if(group=="EO"){thisGroup = thisSig[thisSig$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group=="<=55" & !is.na(PPCG.TABLE$Age_group)],]}
        if(group=="LO"){thisGroup = thisSig[thisSig$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group==">55" & !is.na(PPCG.TABLE$Age_group)],]}
        
        
        ## For all normal drivers
        lAllDrivers = lapply(allDrivers, function(driver) {
            thisDriver=dtMUTS[dtMUTS$gene == driver,]
            
            # Join driver status & sig activity
            data=left_join(thisGroup,thisDriver,by="sample")
            mutatedSamples=data$sample[data$hit=="YES"]
            
            if(length(mutatedSamples)>0){
                # t-Test above zero exposures (mean because we use scaled activities)
                positive = data$activity[data$hit=="YES"]
                negative = data$activity[data$hit=="NO"]
                meanPos = ifelse(length(positive) > 0, signif(mean(positive), 4), 0)
                meanNeg = signif(mean(negative), 4)
                meanDiff = signif(meanPos-meanNeg, 4)
                if(length(positive) > 1  & meanDiff!=0) { 
                    ## T-test between groups
                    test = t.test(positive, negative, var.equal = FALSE)
                    testPval = signif(test$p.value, 4)
                } else {
                    testPval = 1
                }
                
                # cohens' d
                data$hit = factor(data$hit, levels=c("YES","NO"))
                cohens = data%>%rstatix::cohens_d(activity ~ hit, var.equal = FALSE)
                
                out = c(sig, driver, length(positive), length(negative), meanPos, 
                        meanNeg, meanDiff, testPval, cohens$effsize, as.character(cohens$magnitude))
            } else {
                out = c(sig, driver, 0, nrow(data), rep(NA,6))
            }
            return(out)
        })
        
        
        ### Two additional tests regarding BRCA1 whether it was rescued or not
        ## For BRCA1 without TB53BP1, RIF1 and MAD2L2 mutation
        brcaHit = as.character(unique(dtMUTS$sample[dtMUTS$gene == "BRCA1" & dtMUTS$hit == "YES"]))
        rescueHit = as.character(unique(dtMUTS$sample[dtMUTS$gene %in% c("TB53BP1", "RIF1", "MAD2L2") & dtMUTS$hit == "YES"]))
        
        data=thisGroup
        data$gene="BRCA-rescue"
        data$hit="NO"
        data$hit[data$sample%in%brcaHit & !(data$sample%in%rescueHit)]="YES"
        
        # t-Test above zero exposures
        positive = data$activity[data$hit=="YES"]
        negative = data$activity[data$hit=="NO"]
        meanPos = ifelse(length(positive) > 0, signif(mean(positive),4), 0)
        meanNeg = signif(mean(negative),4)
        meanDiff = signif(meanPos-meanNeg,4)
        if(length(positive) > 1 & meanDiff!=0) { 
            test = t.test(positive, negative, var.equal = FALSE) 
            testPval = signif(test$p.value,4)
        } else {
            testPval = 1
        }
        
        # cohens' d
        data$hit = factor(data$hit, levels=c("YES","NO"))
        cohens = data%>%rstatix::cohens_d(activity ~ hit, var.equal = FALSE)
        
        out = c(sig, "BRCA1_noRescue", length(positive), length(negative), meanPos, meanNeg, 
                signif(meanPos-meanNeg,4), testPval, cohens$effsize, as.character(cohens$magnitude))
        lAllDrivers[[length(lAllDrivers)+1]] = out
        
        ## For BRCA1 with TP53BP1, RIF1 or MAD2L2
        # Transfer mutation status
        thisGroup$driver = NULL
        thisGroup$driver = FALSE
        thisGroup$driver[thisGroup$Samples %in% brcaHit & thisGroup$Samples %in% rescueHit] = TRUE
        thisGroup$driver = as.logical(thisGroup$driver)
        
        # t-Test above zero exposures
        positive = thisGroup$Exposure[ thisGroup$driver ]
        negative = thisGroup$Exposure[ !thisGroup$driver ]
        meanPos = ifelse(length(positive) > 0, signif(mean(positive),4), 0)
        meanNeg = signif(mean(negative),4)
        meanDiff = signif(meanPos-meanNeg,4)
        if(length(positive) > 1  & meanDiff!=0) { 
            test = t.test(positive, negative, var.equal = FALSE) 
            testPval = signif(test$p.value,4)
        } else {
            testPval = 1
        }
        # cohens' d
        data$hit = factor(data$hit, levels=c("YES","NO"))
        cohens = data%>%rstatix::cohens_d(activity ~ hit, var.equal = FALSE)
        
        ## Note: too little data to call it.
        out = c(sig, "BRCA1_rescued", length(positive), length(negative), meanPos, meanNeg, 
                signif(meanPos-meanNeg,4), testPval, cohens$effsize, as.character(cohens$magnitude))
        lAllDrivers[[length(lAllDrivers)+1]] = out
        
        ## Wrap up
        tests = data.table(do.call(rbind, lAllDrivers))
        colnames(tests) = c("signature", "gene", "sampsMut", "sampsNonMut", 
                            "meanMut", "meanNonMut", "meanDiff", "pvalTTest", "cohens.d", "magnitud")
        tests$group = group
        tests$padjTTest = p.adjust(as.numeric(tests$pvalTTest), method = "BH")
        
        dtDriverTests = rbind(dtDriverTests, tests)
    }
    return(dtDriverTests)
})
dtDriverExps = as.data.frame(rbindlist(lTests))
dtDriverExps[,c(3:9,12)] = sapply(c(3:9,12), function(x) as.numeric(dtDriverExps[,x]))


## All positives significant 
dtOut = dtDriverExps[dtDriverExps$meanDiff > 0 & !is.na(dtDriverExps$meanDiff), ]
write.table(x = dtOut, 
            file = file.path(OUTPUT_DIR,
                             "Table_tTest_GoI_Enrichment_PPCG.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)



## Significant and at least 10 samples with the mutation
dtOutPrint = dtOut[dtOut$pvalTTest < 0.05 & !is.na(dtOut$pvalTTest),]
dtOutPrint = dtOutPrint[dtOutPrint$sampsMut >= 10, ] #21 hits!

# Heatmap 
dtSorted = dtOutPrint[order(dtOutPrint$signature, -dtOutPrint$cohens.d), ]
dtSorted$sampleCat = cut(dtSorted$sampsMut, breaks = c(10, 25, 50, max(dtSorted$sampsMut)), labels = c("<25", "<50", ">50"), include.lowest = TRUE)
dtSorted$cohens.d[dtSorted$cohens.d > 1 ] = 1.1
dtSorted$signature = factor(dtSorted$signature, levels = allSigs)
numGenes = length(unique(dtSorted$gene))
numCats = length(levels(dtSorted$signature))
ALPHA=0.1


## After special filtering
dtFilt = dtSorted[dtSorted$magnitud != "small" & dtSorted$magnitud != "negligible", ] #19 hits
# remove AR
dtFilt = dtFilt[dtFilt$gene!="AR",]
dtFilt = dtFilt[dtFilt$gene!="TP53",]
numGenes = length(unique(dtFilt$gene))
numCats = length(levels(dtFilt$signature))
ALPHA=0.1

png(file=paste0(PLOTS_DIR, "/Significant_GoIs_MutSigsExposures_Filt_PPCG.png"), width = 120/25.4, height = 120/25.4, units = "in", res = 300)
p=ggplot(dtFilt, aes(y = signature, x = gene, colour = cohens.d, shape = sampleCat)) + 
    facet_wrap(~group) +
    geom_blank() +
    annotate("rect", 
             xmin = (seq(1, numGenes, by = 2) - 0.5), 
             xmax = (seq(1, numGenes, by = 2) + 0.5), 
             ymin = 0.5, ymax = numCats + 0.5, alpha = ALPHA) + 
    annotate("rect", xmin = 0,xmax = numGenes + 0.5, 
             ymin = (seq(1, numCats, by = 2) - 0.5), 
             ymax = (seq(1, numCats, by = 2) + 0.5), alpha = ALPHA) +
    geom_point(size = 1.5) + scale_shape_manual(values = c(16,17,15,18)) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), axis.title.x = element_blank(), 
          axis.title.y = element_blank(), 
          plot.margin = margin( t = 5, r = 5, b = 5, l = 5, "pt")) +
    scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
    scale_colour_viridis_c(rescaler = function(x, to = c(0, 1), from = NULL) {
        ifelse(x<1, scales::rescale(x, to = to,from = c(min(x, na.rm = TRUE), 1)), 1)},
        breaks = seq(0,1, by = 0.1), labels = c(seq(0,0.9,by = 0.1), ">1")) +
    guides(fill = guide_colourbar(barwidth = 0.5, barheight = 15)) + coord_fixed(ratio = 0.8) + #coord_equal() + 
    labs(subtitle = "Cohen's d > 0.5 & P-val < 0.05 & N > 10", colour = "Cohen's d", shape = "Number of\nsamples", y = "Mutational signatures")
print(p)
dev.off()

# save for Supp figure
pdf(file.path(PLOTS_DIR, "Fig2d_SuppFig23_Significant_GoIs_MutSigsExposures_PPCG_TP53.pdf"), width = 120/25.4, height = 120/25.4)
print(p)
dev.off()

################################################################################
### T-TEST SIGNATURE LEVELS IN DDR GROUPS ######################################
dtDDR = as.data.frame(reshape2::melt(PPCG.TABLE[,c(3,92:96)], id = "WGS_AssayID"))
colnames(dtDDR)=c("sample","ddr","class")
dtDDR$ddr = as.character(dtDDR$ddr)

allDDRs = unique(dtDDR$ddr)
allSigs = levels(dtExp$signature)
allGroups = c("All","EO","LO")

lTests = lapply(allSigs, function(sig) {
    dtDDRTests=c()
    
    print(sig)
    
    thisSig = dtExp[dtExp$signature == sig, ]
    thisSig = thisSig[!is.na(thisSig$activity),]
    if(sig%in%c(paste0("CX",c(1:5,7,8,11)))){thisSig = thisSig[thisSig$sample%in%cin.samps,]} #>= 20CNAs
    if(sig%in%c(paste0("cSV",c(1:6)))){thisSig = thisSig[thisSig$sample%in%sv.samps,]} #>= 5 cSV
    if(sig%in%colnames(EXPS[,2:21])){thisSig = thisSig[thisSig$sample%in%sbs.samps,]} #>= 100 SNVs
    if(sig%in%colnames(EXPS[,22:31])){thisSig = thisSig[thisSig$sample%in%ids.samps,]} #>= 10 IDs
    
    for(group in allGroups){
        print(group)
        # dataset
        if(group=="All"){thisGroup = thisSig}
        if(group=="EO"){thisGroup = thisSig[thisSig$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group=="<=55" & !is.na(PPCG.TABLE$Age_group)],]}
        if(group=="LO"){thisGroup = thisSig[thisSig$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group==">55" & !is.na(PPCG.TABLE$Age_group)],]}
        
        
        ## For all DDR pathways
        lAllDDRs = lapply(allDDRs, function(ddr) { 
            
            thisDDR=dtDDR[dtDDR$ddr == ddr,]
            
            # Join sample status & sig activity
            data=left_join(thisGroup,thisDDR,by="sample")
            
            # t-Test above zero exposures (mean because we use scaled activities)
            positive = data$activity[data$class=="DEFICIENT"]
            negative = data$activity[data$class=="PROFICIENT"]
            meanPos = ifelse(length(positive) > 0, signif(mean(positive), 4), 0)
            meanNeg = signif(mean(negative), 4)
            meanDiff = signif(meanPos-meanNeg, 4)
            if(length(positive) > 1 & meanDiff!=0) { 
                ## T-test between groups
                test = t.test(positive, negative, var.equal = FALSE, alternative = "two.sided")
                testPval = signif(test$p.value, 4)
            } else {
                testPval = 1
            }
            
            # cohens' d
            data=data[data$class!="MAYBE.DEF",]
            data$class = factor(data$class, levels=c("DEFICIENT","PROFICIENT"))
            cohens = data%>%rstatix::cohens_d(activity ~ class, var.equal = FALSE)
            
            out = c(sig, ddr, length(positive), length(negative), meanPos, 
                    meanNeg, meanDiff, testPval, cohens$effsize, as.character(cohens$magnitude))
            return(out)
        })
        
        ## Wrap up
        tests = data.table(do.call(rbind, lAllDDRs))
        colnames(tests) = c("signature", "DDRpath", "sampsDef", "sampsProf", 
                            "meanDef", "meanProf", "meanDiff", "pvalTTest", "cohens.d", "magnitud")
        tests$group = group
        tests$padjTTest = p.adjust(as.numeric(tests$pvalTTest), method = "BH")
        
        dtDDRTests = rbind(dtDDRTests,tests)
    }
    
    return(dtDDRTests)
})
dtDDRExps = as.data.frame(rbindlist(lTests))
dtDDRExps[,c(3:9,12)] = sapply(c(3:9,12), function(x) as.numeric(dtDDRExps[,x]))
write.table(x = dtDDRExps, 
            file = file.path(OUTPUT_DIR,
                             "Table_tTest_DDR_PPCG.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


## All significant results
dtOut = dtDDRExps
dtOut$signature = factor(dtOut$signature, levels = SigOrder)
dtOut$DDRpath = factor(dtOut$DDRpath, levels = allDDRs)

# We are only interested in those that are linked to deficiency => positive meanDiff
# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
dtOut$cohens.d[dtOut$cohens.d<0 | dtOut$cohens.d=="NaN"]=0
dtOut$cohens.d[dtOut$cohens.d>1]=1

# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$padjTTest, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtOut.sig = dtOut[dtOut$qval != ">0.15" & dtOut$qval != "<0.15",]
dtOut.sig = dtOut.sig[dtOut.sig$cohens.d>0,]

# Plot
png(file=paste0(PLOTS_DIR, "/MutSigsExposures_DDRpaths_PPCG.png"), width = 80/25.4, height = 120/25.4, units = "in", res = 300)
p = ggplot(dtOut, aes(x = DDRpath, y = signature, fill = cohens.d)) + geom_tile() + 
    facet_wrap(~group) +
    scale_fill_gradientn(colors = c("white", "red"), limits = c(0, 1),
                         labels = c("0", "0.2", "0.4", "0.6", "0.8",">1"),
                         breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1)) + 
    ylab("Mutational signatures") + xlab("") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 0.8) + # coord_equal() + # 
    geom_point(data = dtOut.sig, aes(x = DDRpath, y = signature, shape = qval), size = 1.2) +
    labs(fill = "Cohens' d", shape = "T-test\nq-value")
print(p)
dev.off()

# save for Supp figure
pdf(file.path(PLOTS_DIR, "Fig2d_SuppFig24_DDRpaths_MutSigsExposures_PPCG.pdf"), width = 80/25.4, height = 120/25.4)
print(p)
dev.off()


################################################################################
###### CIN CLUSTERS ############################################################
cin.data=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin.samps,]
cin.data=cin.data[!is.na(cin.data$cluster_id),] #521

### FISHER TEST CLUSTERS IN DRIVERS
clusters=unique(cin.data$cluster_id[!is.na(cin.data$cluster_id)])

# Compare prevalence between clusters
dtFisher=c()
for(c in clusters){
    samps=cin.data$WGS_AssayID[cin.data$cluster_id==c]
    muts=MUTS[MUTS$sample%in%samps,]
    no.muts=MUTS[!MUTS$sample%in%samps,]
    fisher=as.data.frame(do.call(rbind,lapply(2:ncol(muts),function(i){
        # cluster
        ctab=table(muts[,i])
        if(length(ctab)==1 & names(ctab)=="YES"){
            ctab=c(0,ctab)
        } else if(length(ctab)==1 & names(ctab)=="NO"){
            ctab=c(ctab,0)
        } else {
            ctab=ctab
        }
        # no cluster
        ntab=table(no.muts[,i])
        if(length(ntab)==1 & names(ntab)=="YES"){
            ntab=c(0,ntab)
        } else if(length(ntab)==1 & names(ntab)=="NO"){
            ntab=c(ntab,0)
        } else {
            ntab=ntab
        }
        # fisher
        f=fisher.test(rbind(ntab,ctab))
        out=c(colnames(MUTS)[i],ctab[2],ctab[2]/sum(ctab),ntab[2],ntab[2]/sum(ntab),f$estimate,f$p.value)
        return(out)
    })))
    colnames(fisher)=c("gene","cluster.yes.n","cluster.yes.freq","nocluster.yes.n","nocluster.yes.freq","OR","p.val")
    fisher$cluster=c
    fisher$q.val=p.adjust(as.numeric(fisher$p.val), method = "BH")
    dtFisher=rbind(dtFisher,fisher)
}
dtFisher[,2:7]=sapply(2:7,function(x)as.numeric(dtFisher[,x]))
dtFisher$logOR=log(dtFisher$OR)

# Output
write.table(x = dtFisher, 
            file = file.path(OUTPUT_DIR,
                             "Table_FisherTest_GoI_Clusters_PPCG.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# Plotting
dtFisher=dtFisher[dtFisher$cluster.yes.n>=3 & dtFisher$nocluster.yes.n>=3,]
dtFisher$significat=ifelse(dtFisher$p.val<0.05,"Yes","No")

# Filter significant results & genes
dtFilt = dtFisher[dtFisher$gene!="AR",]
dtFilt = dtFilt[dtFilt$gene!="TP53",]
dtFilt = dtFilt[dtFilt$significat=="Yes",]
dtFilt$logOR[dtFilt$logOR=="Inf"]=max(dtFilt$logOR[dtFilt$logOR!="Inf"])

# Values are already q-values (see lapply above)
dtFilt$Qval = cut(dtFilt$q.val, breaks = c(0, 0.01, 0.05, 0.15, 1),
                   labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtFilt.sig = dtFilt[dtFilt$Qval != ">0.15" & dtFilt$Qval != "<0.15",]


# Plot
p1 = ggplot(dtFilt, aes(x = gene, y = cluster, fill = logOR)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Driver genes") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtFilt.sig, aes(x = gene, y = cluster, shape = Qval), size = 1.5) +
    labs(subtitle="", fill = "Log Odds Ratio", shape = "Fisher's test\nq-value")

pdf(file=paste0(PLOTS_DIR, "/Fig4d_Drivers_Clusters_PPCG.pdf"), width = 80/25.4, height = 80/25.4)
print(p1)
dev.off()


### FISHER TEST CLUSTERS IN DDR PATHS
# Compare prevalence between clusters
dtFisher=c()
for(c in clusters){
    samps=cin.data$WGS_AssayID[cin.data$cluster_id==c]
    ddr=cin.data[cin.data$WGS_AssayID%in%samps,]
    no.ddr=cin.data[!cin.data$WGS_AssayID%in%samps,]
    fisher=as.data.frame(do.call(rbind,lapply(92:96,function(i){
        # cluster
        ctab=table(ddr[,i])
        ctab=ctab[!names(ctab)=="MAYBE.DEF"]
        if(length(ctab)==1 & names(ctab)%in%"PROFICIENT"){
            ctab=c(0,ctab)
        } else if(length(ctab)==1 & names(ctab)%in%"DEFICIENT"){
            ctab=c(ctab,0)
        } else {
            ctab=ctab
        }
        
        # no cluster
        ntab=table(no.ddr[,i])
        ntab=ntab[!names(ntab)=="MAYBE.DEF"]
        if(length(ntab)==1 & names(ntab)%in%"PROFICIENT"){
            ntab=c(0,ntab)
        } else if(length(ntab)==1 & names(ntab)%in%"DEFICIENT"){
            ntab=c(ntab,0)
        } else {
            ntab=ntab
        }
        
        # fisher
        tab=rbind(ntab,ctab)
        
        f=fisher.test(cbind(tab[,2],tab[,1]))
        out=c(colnames(ddr)[i],ctab[1],ctab[1]/sum(ctab),ntab[1],ntab[1]/sum(ntab),f$estimate,f$p.value)
        return(out)
    })))
    colnames(fisher)=c("DDR","cluster.def.n","cluster.def.freq","nocluster.def.n","nocluster.def.freq","OR","p.val")
    fisher$cluster=c
    fisher$q.val=p.adjust(as.numeric(fisher$p.val), method = "BH")
    dtFisher=rbind(dtFisher,fisher)
}
dtFisher[,2:7]=sapply(2:7,function(x)as.numeric(dtFisher[,x]))
dtFisher$logOR=log(dtFisher$OR)

# Output
write.table(x = dtFisher, 
            file = file.path(OUTPUT_DIR,
                             "Table_FisherTest_DDR_Clusters_PPCG.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# Plotting
dtFisher=dtFisher[dtFisher$cluster.def.n>=3 & dtFisher$nocluster.def.n>=3,]
dtFisher$significat=ifelse(dtFisher$p.val<0.05,"Yes","No")

# Values are already q-values (see lapply above)
dtFisher$Qval = cut(dtFisher$q.val, breaks = c(0, 0.01, 0.05, 0.15, 1),
                    labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
dtFisher$logOR[dtFisher$logOR=="Inf"]=max(dtFisher$logOR[dtFisher$logOR!="Inf"])

# Remove non-significant results
dtFilt.sig = dtFisher[dtFisher$Qval != ">0.15" & dtFisher$Qval != "<0.15",]


# Plot
p = ggplot(dtFisher, aes(x = DDR, y = cluster, fill = logOR)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("DDR pathways") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1.5) + # coord_equal() + # coord_flip() +
    geom_point(data = dtFilt.sig, aes(x = DDR, y = cluster, shape = Qval), size = 1.5) +
    labs(subtitle="", fill = "Log Odds Ratio", shape = "Fisher's test\nq-value")

pdf(file=paste0(PLOTS_DIR, "/Fig4e_DDRpaths_Clusters_PPCG.pdf"), width = 70/25.4, height = 80/25.4)
print(p)
dev.off()



################################################################################
###### NON-CIN CLUSTERS ########################################################
non.cin.data=PPCG.TABLE[!PPCG.TABLE$WGS_AssayID%in%cin.samps,]
non.cin.data=non.cin.data[!is.na(non.cin.data$nonCIN.cluster_id),] #244

### FISHER TEST CLUSTERS IN DRIVERS
clusters=unique(non.cin.data$nonCIN.cluster_id[!is.na(non.cin.data$nonCIN.cluster_id)])

# Compare prevalence between clusters
dtFisher=c()
for(c in clusters){
    samps=non.cin.data$WGS_AssayID[non.cin.data$nonCIN.cluster_id==c]
    muts=MUTS[MUTS$sample%in%samps,]
    no.muts=MUTS[!MUTS$sample%in%samps,]
    fisher=as.data.frame(do.call(rbind,lapply(2:ncol(muts),function(i){
        # cluster
        ctab=table(muts[,i])
        if(length(ctab)==1 & names(ctab)=="YES"){
            ctab=c(0,ctab)
        } else if(length(ctab)==1 & names(ctab)=="NO"){
            ctab=c(ctab,0)
        } else {
            ctab=ctab
        }
        # no cluster
        ntab=table(no.muts[,i])
        if(length(ntab)==1 & names(ntab)=="YES"){
            ntab=c(0,ntab)
        } else if(length(ntab)==1 & names(ntab)=="NO"){
            ntab=c(ntab,0)
        } else {
            ntab=ntab
        }
        # fisher
        f=fisher.test(rbind(ntab,ctab))
        out=c(colnames(MUTS)[i],ctab[2],ctab[2]/sum(ctab),ntab[2],ntab[2]/sum(ntab),f$estimate,f$p.value)
        return(out)
    })))
    colnames(fisher)=c("gene","cluster.yes.n","cluster.yes.freq","nocluster.yes.n","nocluster.yes.freq","OR","p.val")
    fisher$cluster=c
    fisher$q.val=p.adjust(as.numeric(fisher$p.val), method = "BH")
    dtFisher=rbind(dtFisher,fisher)
}
dtFisher[,2:7]=sapply(2:7,function(x)as.numeric(dtFisher[,x]))
dtFisher$logOR=log(dtFisher$OR)

# Output
write.table(x = dtFisher, 
            file = file.path(OUTPUT_DIR,
                             "Table_FisherTest_GoI_NonCIN_Clusters_PPCG.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# Plotting
dtFisher=dtFisher[dtFisher$cluster.yes.n>=3 & dtFisher$nocluster.yes.n>=3,]
dtFisher$significat=ifelse(dtFisher$p.val<0.05,"Yes","No")

# Filter significant results & genes
dtFilt = dtFisher[dtFisher$gene!="POLE",]
dtFilt = dtFilt[dtFilt$gene!="TP53",]
# dtFilt = dtFilt[dtFilt$significat=="Yes",]
dtFilt$logOR[dtFilt$logOR=="Inf"]=max(dtFilt$logOR[dtFilt$logOR!="Inf"])

# Values are already q-values (see lapply above)
dtFilt$Qval = cut(dtFilt$q.val, breaks = c(0, 0.01, 0.05, 0.15, 1),
                  labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtFilt.sig = dtFilt[dtFilt$Qval != ">0.15" & dtFilt$Qval != "<0.15",]


# Plot
p = ggplot(dtFilt, aes(x = gene, y = cluster, fill = logOR)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("Driver genes") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1) + # coord_equal() + # coord_flip() +
    geom_point(data = dtFilt.sig, aes(x = gene, y = cluster, shape = Qval), size = 1.5) +
    labs(subtitle="", fill = "Log Odds Ratio", shape = "Fisher's test\nq-value")

pdf(file=paste0(PLOTS_DIR, "/FigSupp22_Drivers_NonCIN_Clusters_PPCG.pdf"), width = 80/25.4, height = 80/25.4)
print(p)
dev.off()


### FISHER TEST CLUSTERS IN DDR PATHS
# Compare prevalence between clusters
dtFisher=c()
for(c in clusters){
    samps=non.cin.data$WGS_AssayID[non.cin.data$nonCIN.cluster_id==c]
    ddr=non.cin.data[non.cin.data$WGS_AssayID%in%samps,]
    no.ddr=non.cin.data[!non.cin.data$WGS_AssayID%in%samps,]
    fisher=as.data.frame(do.call(rbind,lapply(92:96,function(i){
        # cluster
        ctab=table(ddr[,i])
        ctab=ctab[!names(ctab)=="MAYBE.DEF"]
        if(length(ctab)==1 & names(ctab)%in%"PROFICIENT"){
            ctab=c(0,ctab)
        } else if(length(ctab)==1 & names(ctab)%in%"DEFICIENT"){
            ctab=c(ctab,0)
        } else {
            ctab=ctab
        }
        
        # no cluster
        ntab=table(no.ddr[,i])
        ntab=ntab[!names(ntab)=="MAYBE.DEF"]
        if(length(ntab)==1 & names(ntab)%in%"PROFICIENT"){
            ntab=c(0,ntab)
        } else if(length(ntab)==1 & names(ntab)%in%"DEFICIENT"){
            ntab=c(ntab,0)
        } else {
            ntab=ntab
        }
        
        # fisher
        tab=rbind(ntab,ctab)
        
        f=fisher.test(cbind(tab[,2],tab[,1]))
        out=c(colnames(ddr)[i],ctab[1],ctab[1]/sum(ctab),ntab[1],ntab[1]/sum(ntab),f$estimate,f$p.value)
        return(out)
    })))
    colnames(fisher)=c("DDR","cluster.def.n","cluster.def.freq","nocluster.def.n","nocluster.def.freq","OR","p.val")
    fisher$cluster=c
    fisher$q.val=p.adjust(as.numeric(fisher$p.val), method = "BH")
    dtFisher=rbind(dtFisher,fisher)
}
dtFisher[,2:7]=sapply(2:7,function(x)as.numeric(dtFisher[,x]))
dtFisher$logOR=log(dtFisher$OR)

# Output
write.table(x = dtFisher, 
            file = file.path(OUTPUT_DIR,
                             "Table_FisherTest_DDR_NonCIN_Clusters_PPCG.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

# Plotting
# dtFisher=dtFisher[dtFisher$cluster.def.n>=3 & dtFisher$nocluster.def.n>=3,]
dtFisher$significat=ifelse(dtFisher$p.val<0.05,"Yes","No")

# Values are already q-values (see lapply above)
dtFisher$Qval = cut(dtFisher$q.val, breaks = c(0, 0.01, 0.05, 0.15, 1),
                    labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
dtFisher$logOR[dtFisher$logOR=="Inf"]=max(dtFisher$logOR[dtFisher$logOR!="Inf"])

# Remove non-significant results
dtFilt.sig = dtFisher[dtFisher$Qval != ">0.15" & dtFisher$Qval != "<0.15",]


# Plot
p = ggplot(dtFisher, aes(x = DDR, y = cluster, fill = logOR)) + geom_tile() + 
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    xlab("DDR pathways") + ylab("Clusters") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1) + # coord_equal() + # coord_flip() +
    geom_point(data = dtFilt.sig, aes(x = DDR, y = cluster, shape = Qval), size = 1.5) +
    labs(subtitle="", fill = "Log Odds Ratio", shape = "Fisher's test\nq-value")

pdf(file=paste0(PLOTS_DIR, "/FigSupp22_DDRpaths_NonCIN_Clusters_PPCG.pdf"), width = 70/25.4, height = 80/25.4)
print(p)
dev.off()

