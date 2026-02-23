################################################################################
## This script documents the correlation of mutational processes (IMFs) with clinical data 
## from the PPCG cohort 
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
INPUT_DIR=file.path(dirname(BASE),"input_data")
# Create directories for outputs
OUTPUT_DIR=file.path(dirname(BASE),"outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(OUTPUT_DIR,"plots")
dir.create(PLOTS_DIR, showWarnings = FALSE, recursive = TRUE)


### FUNCTIONS

ggforest_mod <- function(model, data = NULL,
                         main = "Hazard ratio", cpositions=c(0.02, 0.22, 0.4),
                         fontsize = 0.7, refLabel = "reference", noDigits=2) {
    conf.high <- conf.low <- estimate <- NULL
    stopifnot(inherits(model, "coxph"))
    
    # get data and variables/terms from cox model
    data  <- eval(model$call$data)
    terms <- attr(model$terms, "dataClasses")[-1]
    # removed as requested in #388
    # terms <- terms[intersect(names(terms), gsub(rownames(anova(model))[-1], pattern = "`", replacement = ""))]
    
    # use broom to get some required statistics
    coef <- as.data.frame(broom::tidy(model, conf.int = TRUE))
    gmodel <- broom::glance(model)
    
    # extract statistics for every variable
    allTerms <- lapply(seq_along(terms), function(i){
        var <- names(terms)[i]
        if (terms[i] %in% c("factor", "character")) {
            adf <- as.data.frame(table(data[, var]))
            cbind(var = var, adf, pos = 1:nrow(adf))
        }
        else if (terms[i] == "numeric") {
            data.frame(var = var, Var1 = "", Freq = nrow(data),
                       pos = 1)
        }
        else {
            vars = grep(paste0("^", var, "*."), coef$term, value=TRUE)
            data.frame(var = vars, Var1 = "", Freq = nrow(data),
                       pos = seq_along(vars))
        }
    })
    allTermsDF <- do.call(rbind, allTerms)
    colnames(allTermsDF) <- c("var", "level", "N", "pos")
    inds <- apply(allTermsDF[,1:2], 1, paste0, collapse="")
    
    # use broom again to get remaining required statistics
    rownames(coef) <- gsub(coef$term, pattern = "`", replacement = "")
    toShow <- cbind(allTermsDF, coef[inds,])[,c("var", "level", "N", "p.value", "estimate", "conf.low", "conf.high", "pos")]
    toShowExp <- toShow[,5:7]
    toShowExp[is.na(toShowExp)] <- 0
    toShowExp <- format(exp(toShowExp), digits=noDigits)
    toShowExpClean <- data.frame(toShow,
                                 pvalue = signif(toShow[,4],noDigits+1),
                                 toShowExp)
    toShowExpClean$stars <- paste0(round(toShowExpClean$p.value, noDigits+1), " ",
                                   ifelse(toShowExpClean$p.value < 0.05, "*",""),
                                   ifelse(toShowExpClean$p.value < 0.01, "*",""),
                                   ifelse(toShowExpClean$p.value < 0.001, "*",""))
    toShowExpClean$ci <- paste0("(",toShowExpClean[,"conf.low.1"]," - ",toShowExpClean[,"conf.high.1"],")")
    toShowExpClean$estimate.1[is.na(toShowExpClean$estimate)] = refLabel
    toShowExpClean$stars[which(toShowExpClean$p.value < 0.001)] = "<0.001 ***"
    toShowExpClean$stars[is.na(toShowExpClean$estimate)] = ""
    toShowExpClean$ci[is.na(toShowExpClean$estimate)] = ""
    toShowExpClean$estimate[is.na(toShowExpClean$estimate)] = 0
    toShowExpClean$var = as.character(toShowExpClean$var)
    toShowExpClean$var[duplicated(toShowExpClean$var)] = ""
    # make label strings:
    toShowExpClean$N <- paste0("(N=",toShowExpClean$N,")")
    
    #flip order
    toShowExpClean <- toShowExpClean[nrow(toShowExpClean):1, ]
    
    rangeb <- range(toShowExpClean$conf.low, toShowExpClean$conf.high, na.rm = TRUE)
    breaks <- axisTicks(rangeb/2, log = TRUE, nint = 7)
    rangeplot <- rangeb
    # make plot twice as wide as needed to create space for annotations
    rangeplot[1] <- rangeplot[1] - diff(rangeb)
    # increase white space on right for p-vals:
    rangeplot[2] <- rangeplot[2] + .15 * diff(rangeb)
    
    width <- diff(rangeplot)
    # y-coordinates for labels:
    y_variable <- rangeplot[1] +  cpositions[1] * width
    y_nlevel <- rangeplot[1]  +  cpositions[2] * width
    y_cistring <- rangeplot[1]  +  cpositions[3] * width
    y_stars <- rangeb[2]
    x_annotate <- seq_len(nrow(toShowExpClean))
    
    # geom_text fontsize is in mm (https://github.com/tidyverse/ggplot2/issues/1828)
    annot_size_mm <- fontsize *
        as.numeric(convertX(unit(theme_get()$text$size, "pt"), "mm"))
    
    p <- ggplot(toShowExpClean, aes(seq_along(var), exp(estimate))) +
        geom_rect(aes(xmin = seq_along(var) - .5, xmax = seq_along(var) + .5,
                      ymin = exp(rangeplot[1]), ymax = exp(rangeplot[2]),
                      fill = ordered(seq_along(var) %% 2 + 1))) +
        scale_fill_manual(values = c("#FFFFFF33", "#00000033"), guide = "none") +
        geom_point(pch = 16, size = 2) +
        geom_errorbar(aes(ymin = exp(conf.low), ymax = exp(conf.high)), width = 0.15) +
        geom_hline(yintercept = 1, linetype = 3) +
        coord_flip(ylim = exp(rangeplot)) +
        ggtitle(main) +
        scale_y_log10(
            name = "",
            labels = sprintf("%g", breaks),
            expand = c(0.02, 0.02),
            breaks = breaks) +
        theme_light() +
        theme(panel.grid.minor.y = element_blank(),
              panel.grid.minor.x = element_blank(),
              panel.grid.major.y = element_blank(),
              legend.position = "none",
              panel.border=element_blank(),
              axis.title.y=element_blank(),
              axis.text.y=element_blank(),
              axis.ticks.y=element_blank(),
              plot.title = element_text(hjust = 0.5)) +
        xlab("") +
        annotate(geom = "text", x = x_annotate, y = exp(y_variable),
                 label = toShowExpClean$var, fontface = "bold", hjust = 0,
                 size = annot_size_mm) +
        annotate(geom = "text", x = x_annotate, y = exp(y_nlevel), hjust = 0,
                 label = toShowExpClean$level, vjust = -0.1, size = annot_size_mm) +
        annotate(geom = "text", x = x_annotate, y = exp(y_nlevel),
                 label = toShowExpClean$N, fontface = "italic", hjust = 0,
                 vjust = ifelse(toShowExpClean$level == "", .5, 1.1),
                 size = annot_size_mm) +
        annotate(geom = "text", x = x_annotate, y = exp(y_cistring),
                 label = toShowExpClean$estimate.1, size = annot_size_mm,
                 vjust = ifelse(toShowExpClean$estimate.1 == "reference", .5, -0.1)) +
        annotate(geom = "text", x = x_annotate, y = exp(y_cistring),
                 label = toShowExpClean$ci, size = annot_size_mm,
                 vjust = 1.1,  fontface = "italic") +
        annotate(geom = "text", x = x_annotate, y = exp(y_stars),
                 label = toShowExpClean$stars, size = annot_size_mm,
                 hjust = -0.2,  fontface = "italic") +
        annotate(geom = "text", x = 0.5, y = exp(y_variable),
                 label = paste0("# Events: ", gmodel$nevent, "; Global p-value (Log-Rank): ",
                                format.pval(gmodel$p.value.log, eps = ".001"), " \nAIC: ", round(gmodel$AIC,2),
                                "; Concordance Index: ", round(gmodel$concordance,2)),
                 size = annot_size_mm, hjust = 0, vjust = 1.2,  fontface = "italic")
    # switch off clipping for p-vals, bottom annotation:
    gt <- ggplot_gtable(ggplot_build(p))
    gt$layout$clip[gt$layout$name == "panel"] <- "off"
    # grid.draw(gt)
    # invisible(p)
    ggpubr::as_ggplot(gt)
}


### PLOTTING THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(linewidth = 0.5), 
             axis.ticks = element_line(linewidth = 0.5),
             axis.ticks.length = unit(.1, "cm"))


### LOAD FILES
# Main table with signatures
PPCG.TABLE = read.table(file.path(INPUT_DIR,"ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T) #raw data not available (data access required)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden),] #960
cin.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)] #578
sv.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$no_cSV_sig_prop==0 & !is.na(PPCG.TABLE$no_cSV_sig_prop)] #824
sbs.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden)] #960
ids.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$ID_burden>=10 & !is.na(PPCG.TABLE$ID_burden)] #856
PPCG.TABLE$CIN.cluster_id[PPCG.TABLE$CIN.cluster_id==""]=NA
PPCG.TABLE$nonCIN.cluster_id[PPCG.TABLE$nonCIN.cluster_id==""]=NA
PPCG.TABLE$Cluster_assign[PPCG.TABLE$Cluster_assign==""]=NA

# Clinical data
CLINDAT=fread(paste0(INPUT_DIR,"/PPCGCoreDatav282024D_DATA_2024-12-10.csv")) #raw data not available (data access required)
colnames(CLINDAT)[1]="PPCG_Donor_ID"

# Metadata
METADAT=fread(paste0(INPUT_DIR,"/Sample_Donor_Tissue_Origin_01_June_2020.csv")) #raw data not available (data access required)

# IMF activities
CLUSTER.ACTS=readRDS(file = paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds"))[,1:9]

# Sigs order for plotting
SigOrder=c("SBS1","SBS5","ID5","CX1","CX4","SBS2","SBS13","SBS3","ID6","cSV6","CX3","SBS8","cSV5",
           "cSV4","CX2","CX5","cSV1","CX8","CX11","cSV3","SBS15","SBS21","SBS44","ID1","ID2",
           "SBS28","ID8","cSV2","SBS38","ID3","SBS17a","SBS17b","SBS18","SBS22b",
           "SBS34","SBS37","SBS40a","SBS40b","ID4","ID9","ID12","CX7","SBSD","ID83C")


################################################################################
#### 1. PROCESS CLINICAL DATA ##################################################

## 1) Join & process all covariates
DATA=left_join(METADAT, CLINDAT, by="PPCG_Donor_ID")
DATA=DATA[DATA$PPCG_Sample_ID%in%PPCG.TABLE$WGS_AssayID,] #947 with clinical data

# PSA
DATA$psa_at_tumour_collection=as.numeric(DATA$psa_at_tumour_collection)
DATA$log_psa=log(DATA$psa_at_tumour_collection)

# GLEASON SCORE
# GG1 to GG5 => GG1+GG2 low risk vs GG3+GG4+GG5 high risk
DATA$gleason=NA
DATA$gleason[DATA$gleason_grade_group<3]="GG1/GG2"
DATA$gleason[DATA$gleason_grade_group>=3]="GG3/GG4/GG5"
DATA$gleason=factor(DATA$gleason, levels=c("GG1/GG2","GG3/GG4/GG5"))

# TUMOUR STAGE
DATA$tstage=NA
DATA$tstage=ifelse(!is.na(DATA$path_t_stage),DATA$path_t_stage,DATA$clin_t_stage)
DATA$tstage[grep("T1",DATA$tstage)]="T1"
DATA$tstage[grep("T2",DATA$tstage)]="T2"
DATA$tstage[grep("T3",DATA$tstage)]="T3"
DATA$tstage[grep("t3",DATA$tstage)]="T3"
DATA$tstage[grep("T4",DATA$tstage)]="T4"
DATA$tstage[DATA$tstage=="T1"]="T2"
DATA$tstage=factor(DATA$tstage, levels=c("T2","T3","T4"))


# NEW METASTATIC BIOLOGY INDICATOR
DATA$new_metastatic_biology_indicator=factor(DATA$new_metastatic_biology_indicator,
                                             levels=c("no_mets_biol","mets_biol"),
                                             labels=c("No","Yes"))

# RELAPSE INDICATOR
DATA$relapse_ind[DATA$relapse_ind==""]<-NA
DATA$relapse_ind=factor(DATA$relapse_ind,
                        levels=c("no relapse","relapsed"),
                        labels=c("No","Yes"))

# METASTATIS INDICATOR
DATA$mets_ind[DATA$mets_ind==""]<-NA
DATA$mets_ind=factor(DATA$mets_ind,
                     levels=c("no mets","mets"),
                     labels=c("No","Yes"))

# AGE
DATA$Age = as.numeric(DATA$age_at_tumour_collection)
DATA$Age_group = ifelse(DATA$Age<=55,"<=55",">55")
AGEBRACKETS=quantile(DATA$Age, na.rm=T)
DATA$Age_4groups=cut(as.numeric(DATA$Age),AGEBRACKETS, labels = 1:(length(AGEBRACKETS)-1))

## DISTANCE METASTASIS-FREE SURVIVAL
DATA$donor_first_mets_interval_from_m0[DATA$donor_first_mets_interval_from_m0=="missing" | DATA$donor_first_mets_interval_from_m0=="not applicable"] = NA
DATA$donor_first_mets_interval_from_m0=as.numeric(DATA$donor_first_mets_interval_from_m0)
colnames(DATA)[3]="WGS_AssayID"


################################################################################
#### 2. METASTASIS SURVIVAL ANALYSIS BASED ON CIN (EXDFig 8a) ##################
nocn.samps=PPCG.TABLE$WGS_AssayID[is.na(PPCG.TABLE$NoCIN_prop)] #60
COXDATA=left_join(PPCG.TABLE,DATA[,3:37],by="WGS_AssayID")
COXDATA=COXDATA[!COXDATA$WGS_AssayID%in%nocn.samps,] #899 samples
# COXDATA$TMB=ifelse(COXDATA$SBS_burden<=median(COXDATA$SBS_burden),"Low","High")
COXDATA$TMB=ifelse(COXDATA$SBS_burden+COXDATA$ID_burden<=median(COXDATA$SBS_burden+COXDATA$ID_burden,na.rm=T),"Low","High")
COXDATA$TMB=factor(COXDATA$TMB, levels=c("Low","High"))

## 2.1. CIN vs noCIN
COXDATA$NoCIN_prop=factor(COXDATA$NoCIN_prop,levels=c(0,1))

dat=COXDATA
# dat=fread(paste0(INPUT_DIR,"/EXDFig8a_mfs_cin.tsv"))

# KM
cols=c("firebrick3","seagreen3")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NoCIN_prop, data = dat)
pdf(file.path(PLOTS_DIR, "EXDFig8a_KM_MFS_PPCG_dCIN.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = dat, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*10), break.time.by = 365.25, 
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5), 
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE, 
                 risk.table.y.text = FALSE, xscale = "d_y") + labs(x = "Years") 
print(pKM, newpage = FALSE)
dev.off()

# Cox model
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NoCIN_prop + Age_group + gleason + tstage + TMB, data=dat)
summary(cox)

pdf(file.path(PLOTS_DIR, "EXDFig8a_COX_MFS_PPCG_dCIN_SNV+ID.pdf"), width = 70/25.4, height = 60/25.4)
pCM=ggforest_mod(cox, data = dat, main = "Hazard ratio", fontsize = 0.6)
ggpar(pCM, font.tickslab = c(1), font.main = c(4))
dev.off()


## 2.2. Individual signatures in CIN and noCIN samples

## Individual signatures
# CIN signatures
logCXEXPS=as.data.frame(cbind(PPCG.TABLE[,3],apply(PPCG.TABLE[,27:34], 2, function(x) compositions::clr(x)))) #log activities - Cox models don't like compositional data
colnames(logCXEXPS)=c("WGS_AssayID","logCX1","logCX2","logCX3","logCX4","logCX5","logCX7","logCX8","logCX11")
logCXEXPS[,2:9]=sapply(2:9, function(x)as.numeric(logCXEXPS[,x]))
dat=COXDATA[COXDATA$NoCIN_prop!=1,]
dat=left_join(dat,logCXEXPS,by="WGS_AssayID")

# SV signatures
logSVEXPS=as.data.frame(cbind(PPCG.TABLE[,3],apply(PPCG.TABLE[,c(48:53)], 2, function(x) compositions::clr(x)))) #SV rare results using activities
colnames(logSVEXPS)=c("WGS_AssayID","logcSV1","logcSV2","logcSV3","logcSV4","logcSV5","logcSV6")
logSVEXPS[,2:7]=sapply(2:7, function(x)as.numeric(logSVEXPS[,x]))
dat=left_join(dat,logSVEXPS,by="WGS_AssayID")

allSigs=c(colnames(PPCG.TABLE[,c(164:182,185,187:196)]),colnames(logSVEXPS)[2:7],colnames(logCXEXPS)[2:9])

lCox=c()
for(thisSig in colnames(logCXEXPS)[2:9]){
    
    thisExp=dat
    if(thisSig%in%allSigs[2:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%allSigs[31:36]){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    val=thisExp[,thisSig]
    nact=length(val[val>min(val,na.rm=T)])
    if(nact>0){
        cox = coxph(reformulate(termlabels = paste(thisSig, "Country", "Age_group", "gleason", "tstage", sep = "+"), 
                                response = 'Surv(as.numeric(donor_first_mets_interval_from_m0), as.numeric(mets_ind))'), data = thisExp)
        cox = summary(cox)
        lCox=rbind(lCox,c(thisSig, "CIN", cox$nevent, nact, cox$conf.int[1,1], cox$conf.int[1,3], cox$conf.int[1,4], cox$coefficients[1,5]))
    }else{
        lCox=rbind(lCox,c(thisSig, "CIN", NA, nact, rep(NA,3), 1.00))
    }
}

for(thisSig in allSigs[1:36]){
    
    thisExp=dat
    if(thisSig%in%allSigs[2:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%allSigs[31:36]){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    val=thisExp[,thisSig]
    nact=length(val[val>min(val,na.rm=T)])
    if(nact>0){
        cox = coxph(reformulate(termlabels = paste(thisSig, "Country", "Age_group", "gleason", "tstage", "TMB", sep = "+"), 
                                response = 'Surv(as.numeric(donor_first_mets_interval_from_m0), as.numeric(mets_ind))'), data = thisExp)
        cox = summary(cox)
        lCox=rbind(lCox,c(thisSig, "CIN", cox$nevent, nact, cox$conf.int[1,1], cox$conf.int[1,3], cox$conf.int[1,4], cox$coefficients[1,5]))
    }else{
        lCox=rbind(lCox,c(thisSig, "CIN", NA, nact, rep(NA,3), 1.00))
    }
}


## No CIN samples
dat=COXDATA[COXDATA$NoCIN_prop!=0,]
dat=left_join(dat,logSVEXPS,by="WGS_AssayID")

for(thisSig in allSigs[1:36]){
    
    thisExp=dat
    if(thisSig%in%allSigs[2:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%allSigs[31:36]){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    val=thisExp[,thisSig]
    nact=length(val[val>min(val,na.rm=T)])
    if(nact>0){
        cox = coxph(reformulate(termlabels = paste(thisSig, "Country", "Age_group", "gleason", "tstage", sep = "+"), 
                                response = 'Surv(as.numeric(donor_first_mets_interval_from_m0), as.numeric(mets_ind))'), data = thisExp)
        cox = summary(cox)
        lCox=rbind(lCox,c(thisSig, "NoCIN", cox$nevent, nact, cox$conf.int[1,1], cox$conf.int[1,3], cox$conf.int[1,4], cox$coefficients[1,5]))
    }else{
        lCox=rbind(lCox,c(thisSig, "NoCIN", NA, nact, rep(NA,3), 1.00))
    }
}

## All samples
dat=left_join(COXDATA,logCXEXPS,by="WGS_AssayID")
dat=left_join(dat,logSVEXPS,by="WGS_AssayID")

for(thisSig in colnames(logCXEXPS)[2:9]){
    
    thisExp=dat
    if(thisSig%in%allSigs[2:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%allSigs[31:36]){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    if(thisSig%in%allSigs[37:44]){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    
    val=thisExp[,thisSig]
    nact=length(val[val>min(val,na.rm=T)])
    if(nact>0){
        cox = coxph(reformulate(termlabels = paste(thisSig, "Country", "Age_group", "gleason", "tstage", sep = "+"), 
                                response = 'Surv(as.numeric(donor_first_mets_interval_from_m0), as.numeric(mets_ind))'), data = thisExp)
        cox = summary(cox)
        lCox=rbind(lCox,c(thisSig, "All", cox$nevent, nact, cox$conf.int[1,1], cox$conf.int[1,3], cox$conf.int[1,4], cox$coefficients[1,5]))
    }else{
        lCox=rbind(lCox,c(thisSig, "All", NA, nact, rep(NA,3), 1.00))
    }
}

for(thisSig in allSigs[1:36]){
    
    thisExp=dat
    if(thisSig%in%allSigs[2:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%allSigs[31:36]){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    if(thisSig%in%allSigs[37:44]){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    
    val=thisExp[,thisSig]
    nact=length(val[val>min(val,na.rm=T)])
    if(nact>0){
        cox = coxph(reformulate(termlabels = paste(thisSig, "Country", "Age_group", "gleason", "tstage", sep = "+"), 
                                response = 'Surv(as.numeric(donor_first_mets_interval_from_m0), as.numeric(mets_ind))'), data = thisExp)
        cox = summary(cox)
        lCox=rbind(lCox,c(thisSig, "All", cox$nevent, nact, cox$conf.int[1,1], cox$conf.int[1,3], cox$conf.int[1,4], cox$coefficients[1,5]))
    }else{
        lCox=rbind(lCox,c(thisSig, "All", NA, nact, rep(NA,3), 1.00))
    }
}

lCox=as.data.frame(lCox)
colnames(lCox)=c("Signature","group","nevents","nsamps.activ","HR","ci.down","ci.up","pval")
lCox[,4:8]=sapply(4:8, function(x)as.numeric(lCox[,x]))
lCox$Signature = gsub("log","",lCox$Signature)

# Save output & plot all results for figure
write.table(lCox, paste0(INPUT_DIR,"/Results_COX_MFS_MutSignatures.txt"), sep = "\t", 
            row.names = FALSE, col.names = TRUE, quote = FALSE)

## Prepare data for plotting
lCox = fread(paste0(INPUT_DIR,"/Results_COX_MFS_MutSignatures.txt"))

# Two plots overlapping => One for heatmap (HR) and other for geom_point (p-value)
lCox$Signature = factor(lCox$Signature, levels = SigOrder)
lCox$group = factor(lCox$group , levels = c("All","NoCIN","CIN"))

# Values are already q-values (see lapply above)
lCox$Significant=ifelse(lCox$pval<0.05,TRUE,FALSE)
lCox$qval = cut(lCox$pval, breaks = c(0, 0.01, 0.05, 0.15, 1),
                labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
lCox$HR[lCox$nsamps.activ<5]=NA
lCox$pval[lCox$nsamps.activ<5]=NA

# Plot
p = ggplot(lCox, aes(y = Signature, x = group, color = HR)) + 
    geom_blank() +
    annotate("rect", 
             xmin = (seq(1, 3, by = 2) - 0.5), 
             xmax = (seq(1, 3, by = 2) + 0.5), 
             ymin = 0.5, ymax = length(allSigs) + 0.5, alpha = 0.05) + 
    annotate("rect", xmin = 0, xmax = 3 + 0.5, 
             ymin = (seq(1, length(allSigs), by = 2) - 0.5), 
             ymax = (seq(1, length(allSigs), by = 2) + 0.5), alpha = 0.05) +
    geom_point(aes(size = pval), shape = 16) +
    theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5), axis.title.x = element_blank(), 
          axis.title.y = element_blank(), 
          plot.margin = margin( t = 5, r = 5, b = 5, l = 5, "pt")) +
    scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
    scale_size(range=c(4,1), breaks = c(0.01, 0.05, 0.15, 1),
               labels = c("<0.01", "<0.05", "<0.15",">0.15")) +
    scale_color_gradient2(low = "blue", midpoint = 1, mid = "white", high = "red", na.value = "white", 
                          breaks=c(0,0.6,0.8,0.9,1,1.1,1.2,1.4,2), limits=c(0, 2))+
    guides(fill = guide_colourbar(barwidth = 0.5, barheight = 15)) + coord_fixed(ratio = 0.4) + #coord_equal() + 
    labs(subtitle = "", colour = "HR", shape = "P-value", y = "Mutational signatures")

# save for Supp Figure
pdf(file=paste0(PLOTS_DIR, "/SuppFig26_COX_MFS_MutSignatures.pdf"), width = 60/25.4, height = 150/25.4)
print(p)
dev.off()


################################################################################
#### 3. CLINICAL OUTCOMES BASED ON DOMINANT MUT PROCESSES (Fig 5b) #############
CLUST.ACTS=readRDS(file.path(INPUT_DIR,"Activities_IMF_Classification_PPCG_CIN.rds"))
dfMutPr=COXDATA
dfMutPr=left_join(dfMutPr,CLUST.ACTS[,c(1,10)],by="WGS_AssayID")
dfMutPr$max.clust=gsub("CIN.","",dfMutPr$max.clust)
dfMutPr$max.clust=factor(dfMutPr$max.clust,levels=c("IMF1","IMF2","IMF3","IMF4","IMF5","IMF6","IMF7","IMF8"))

df=dfMutPr[!is.na(dfMutPr$NoCIN_prop),]
df$max.clust=as.character(df$max.clust)
df$max.clust[df$NoCIN_prop==1]="NoCIN"
df=df[!is.na(df$max.clust),]
df$max.clust=factor(df$max.clust,levels=c("NoCIN","IMF1","IMF2","IMF3","IMF4","IMF5","IMF6","IMF7","IMF8"))

# add RT as covariate
RT=fread(paste0(INPUT_DIR,"/PPCG_RT_ratio.csv"))
colnames(RT)[1]="WGS_AssayID"
colnames(RT)[4]="RT_ratio"
df=left_join(df,RT[,c(1,4:5)],by="WGS_AssayID")


#### MFS ####
# df = fread(paste0(INPUT_DIR,"/Fig5b_mfs_imf.tsv))
# KM
cols=c("skyblue3","pink","green1","purple3","orange","blue3","green4","red2")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ max.clust, data = df[df$max.clust!="NoCIN",])
pdf(file.path(OUTPUT_DIR, "Fig5b_KM_MFS_PPCG_MutProcesses_maxact.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = df[df$max.clust!="NoCIN",], risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*10), break.time.by = 365.25,
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5),
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE,
                 risk.table.y.text = FALSE, xscale = "d_y") + labs(x = "Years")
print(pKM, newpage = FALSE)
dev.off()

#### MFS for GG2 ####
# KM
dat=dfMutPr[dfMutPr$gleason_grade_group==2,]
cols=c("pink","green1","purple3","orange","blue3","green4","red2")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ max.clust, data = dat)
pdf(file.path(OUTPUT_DIR, "SuppFig24c_KM_MFS_PPCG_MutProcesses_maxact_GG2.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = dat, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*10), break.time.by = 365.25,
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5),
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE,
                 risk.table.y.text = FALSE, xscale = "d_y") + labs(x = "Years")
print(pKM, newpage = FALSE)
dev.off()

#### MFS for GG3 ####
# KM
dat=dfMutPr[dfMutPr$gleason_grade_group==3,]
cols=c("pink","green1","purple3","orange","blue3","green4","red2")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ max.clust, data = dat)
pdf(file.path(OUTPUT_DIR, "SuppFig24d_KM_MFS_PPCG_MutProcesses_maxact_GG3.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = dat, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*10), break.time.by = 365.25,
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5),
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE,
                 risk.table.y.text = FALSE, xscale = "d_y") + labs(x = "Years")
print(pKM, newpage = FALSE)
dev.off()


## Cox model

# All samples
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ max.clust + Age_group + gleason + tstage + TMB + RT_ratio, data=df)
summary(cox)

pdf(file.path(OUTPUT_DIR, "Fi5b_Cox_MFS_PPCG_MutProcesses_maxact.pdf"), width = 70/25.4, height = 60/25.4)
pCM=ggforest_mod(cox, data = df, main = "Hazard ratio", fontsize = 0.6)
ggpar(pCM, font.tickslab = c(1), font.main = c(4))
dev.off()

# GG2 => HR & p-values for SuppFig24c
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ max.clust, data=df[df$gleason_grade_group==2,])
summary(cox)

# GG3 => HR & p-values for SuppFig24d
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ max.clust, data=df[df$gleason_grade_group==3,])
summary(cox)


################################################################################
#### 4. MUT SIGNATURES IN SAMPLES WITHOUT CIN (SuppFig27) ######################
nocin.samps=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==1 & !is.na(PPCG.TABLE$NoCIN_prop)]
PPCG.TABLE.NoCIN=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%nocin.samps,]

# 426/551 (78%) samples with dCIN have >55 years & 164/321 (51%) samples without dCIN have >55 years
table(COXDATA$NoCIN_prop,COXDATA$Age_group) 
fisher.test(table(COXDATA$NoCIN_prop,COXDATA$Age_group),alternative = "two.sided") #p-value = 8.536e-14


## Association of individual signatures with clinical data
scExp=PPCG.TABLE.NoCIN[,c(3,124:143,154:163,41:46)]
scExp=reshape2::melt(scExp)
colnames(scExp)=c("WGS_AssayID","signature","activity")
scExp$signature=sub("_scaled","",scExp$signature)
scExp$signature=factor(as.character(scExp$signature), levels = unique(as.character(scExp$signature)))
scExp=left_join(scExp,DATA,by="WGS_AssayID")

# Data format!
ZSCORES=TRUE
dfExp=scExp

lOut=list()

## 1) GLEASON SCORE
dat=dfExp[!is.na(dfExp$gleason),]
dat$gleason=as.character(dat$gleason)

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$gleason=="GG1/GG2"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$gleason=="GG3/GG4/GG5"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$gleason=="GG1/GG2"], 
                           thisExp$activity[thisExp$gleason=="GG3/GG4/GG5"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$gleason=factor(thisExp$gleason,levels=c("GG3/GG4/GG5","GG1/GG2"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ gleason, var.equal = FALSE)
    
    ## Prepare output
    out = c("No",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut[["Gleason"]] = dtTests


## 2) METASTASIS INDICATOR
dat=dfExp[!is.na(dfExp$new_metastatic_biology_indicator),]

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$new_metastatic_biology_indicator=="No"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$new_metastatic_biology_indicator=="Yes"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$new_metastatic_biology_indicator=="Yes"], 
                           thisExp$activity[thisExp$new_metastatic_biology_indicator=="No"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$new_metastatic_biology_indicator=factor(thisExp$new_metastatic_biology_indicator, levels=c("Yes","No"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ new_metastatic_biology_indicator, var.equal = FALSE)
    
    ## Prepare output
    out = c("No",thisSig, nsamps, mean1, mean2, mean1-mean2, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut[["Metastasis"]] = dtTests


## 3) AGE
dat=dfExp[!is.na(dfExp$Age),]

# Correlation test => numerical
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # correlation
    cor = cor.test(thisExp$activity, thisExp$Age, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c("No",thisSig, nsamps, cor$estimate, cor$p.value)
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "rho", "pval")
dtTests[,3:5]=sapply(3:5, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut[["Age"]] = dtTests


## 4) AGE GROUPS
dat=dfExp[!is.na(dfExp$Age_group),]

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$Age_group=="<=55"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$Age_group==">55"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$Age_group==">55"], 
                           thisExp$activity[thisExp$Age_group=="<=55"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$Age_group=factor(thisExp$Age_group,levels=c(">55","<=55"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ Age_group, var.equal = FALSE)
    
    ## Prepare output
    out = c("No",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN", "Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut[["AgeGroups"]] = dtTests


## SAVE OUTPUTS!
# Labels
CLASSLABELS = names(lOut)[names(lOut)!="Age"]

# Data
dtOut = rbindlist(lOut[CLASSLABELS], idcol = T)

## Prepare data for plotting
# Two plots overlapping => One for heatmap (mean diffs) and other for geom_point (p-value)
colnames(dtOut)[1]="variable"
dtOut$Signature = factor(dtOut$Signature, levels = unique(dtOut$Signature))
dtOut$variable = factor(dtOut$variable, levels = CLASSLABELS)

# Values are already q-values (see lapply above)
dtOut$qval = cut(dtOut$padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
dtOut$cohens.d[dtOut$nsamps<5]=NA

write.table(x = dtOut,
            file = file.path(INPUT_DIR,
                             "Table_Ttest_MutSignatures_ClinicalData_PPCG_noCIN.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


################################################################################
#### 5. MUT SIGNATURES IN SAMPLES WITH CIN ############################
cin.samps=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)]
PPCG.TABLE.CIN=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin.samps,]

# SIGNATURES
scExp=PPCG.TABLE[,c(3,124:143,154:163,41:46,87:94)]
scExp=reshape2::melt(scExp)
colnames(scExp)=c("WGS_AssayID","signature","activity")
scExp$signature=sub("_scaled","",scExp$signature)
scExp$signature=factor(as.character(scExp$signature), levels = unique(as.character(scExp$signature)))
scExp=left_join(scExp,DATA,by="WGS_AssayID")


# Data format!
ZSCORES=TRUE
dfExp=scExp


## 1) GLEASON SCORE
dat=dfExp[!is.na(dfExp$gleason),]
dat$gleason=as.character(dat$gleason)

lOut2=list()

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$gleason=="GG1/GG2"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$gleason=="GG3/GG4/GG5"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$gleason=="GG3/GG4/GG5"], 
                           thisExp$activity[thisExp$gleason=="GG1/GG2"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$gleason=factor(thisExp$gleason,levels=c("GG3/GG4/GG5","GG1/GG2"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ gleason, var.equal = FALSE)
    
    ## Prepare output
    out = c("Yes",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut2[["Gleason"]] = dtTests


## 2) METASTASIS INDICATOR
dat=dfExp[!is.na(dfExp$new_metastatic_biology_indicator),]
dat=dat[dat$signature!="NoCIN",]

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$new_metastatic_biology_indicator=="No"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$new_metastatic_biology_indicator=="Yes"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$new_metastatic_biology_indicator=="Yes"], 
                           thisExp$activity[thisExp$new_metastatic_biology_indicator=="No"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$new_metastatic_biology_indicator=factor(thisExp$new_metastatic_biology_indicator, levels=c("Yes","No"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ new_metastatic_biology_indicator, var.equal = FALSE)
    
    ## Prepare output
    out = c("Yes",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut2[["Metastasis"]] = dtTests


## 3) AGE
dat=dfExp[!is.na(dfExp$Age),]

# Correlation test => numerical
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # correlation
    cor = cor.test(thisExp$activity, thisExp$Age, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c("Yes",thisSig, nsamps, cor$estimate, cor$p.value)
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "rho", "pval")
dtTests[,3:5]=sapply(3:5, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut2[["Age"]] = dtTests


## 4) AGE GROUPS
dat=dfExp[!is.na(dfExp$Age_group),]

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$Age_group=="<=55"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$Age_group==">55"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$Age_group==">55"], 
                           thisExp$activity[thisExp$Age_group=="<=55"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$Age_group=factor(thisExp$Age_group,levels=c(">55","<=55"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ Age_group, var.equal = FALSE)
    
    ## Prepare output
    out = c("Yes",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut2[["AgeGroups"]] = dtTests


## SAVE OUTPUT!
# Labels
CLASSLABELS = names(lOut2)[names(lOut2)!="Age"]

# Data
dtOut2 = rbindlist(lOut2[CLASSLABELS], idcol = T)

## Prepare data for plotting
# Two plots overlapping => One for heatmap (mean diffs) and other for geom_point (p-value)
colnames(dtOut2)[1]="variable"
dtOut2$Signature = factor(dtOut2$Signature, levels = unique(dtOut2$Signature))
dtOut2$variable = factor(dtOut2$variable, levels = CLASSLABELS)

# Values are already q-values (see lapply above)
dtOut2$qval = cut(dtOut2$padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
dtOut2$cohens.d[dtOut2$nsamps<5]=NA
write.table(x = dtOut2,
            file = file.path(INPUT_DIR,
                             "Table_Ttest_MutSignatures_ClinicalData_PPCG_CIN.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


################################################################################
#### 7. MUT SIGNATURES IN ALL SAMPLES #############################################

## Association of individual signatures with clinical outcomes
scExp=PPCG.TABLE[,c(3,124:143,154:163,41:46,87:94)]
scExp=reshape2::melt(scExp)
colnames(scExp)=c("WGS_AssayID","signature","activity")
scExp$signature=sub("_scaled","",scExp$signature)
scExp$signature=factor(as.character(scExp$signature), levels = unique(as.character(scExp$signature)))
scExp=left_join(scExp,DATA,by="WGS_AssayID")

# Data format!
ZSCORES=TRUE
dfExp=scExp

lOut3=list()

## 1) GLEASON SCORE
dat=dfExp[!is.na(dfExp$gleason),]
dat$gleason=as.character(dat$gleason)

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$gleason=="GG1/GG2"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$gleason=="GG3/GG4/GG5"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$gleason=="GG3/GG4/GG5"], 
                           thisExp$activity[thisExp$gleason=="GG1/GG2"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$gleason=factor(thisExp$gleason,levels=c("GG3/GG4/GG5","GG1/GG2"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ gleason, var.equal = FALSE)
    
    ## Prepare output
    out = c("All",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut3[["Gleason"]] = dtTests


## 2) METASTASIS INDICATOR
dat=dfExp[!is.na(dfExp$new_metastatic_biology_indicator),]

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$new_metastatic_biology_indicator=="No"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$new_metastatic_biology_indicator=="Yes"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$new_metastatic_biology_indicator=="Yes"], 
                           thisExp$activity[thisExp$new_metastatic_biology_indicator=="No"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$new_metastatic_biology_indicator=factor(thisExp$new_metastatic_biology_indicator, levels=c("Yes","No"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ new_metastatic_biology_indicator, var.equal = FALSE)
    
    ## Prepare output
    out = c("All",thisSig, nsamps, mean1, mean2, mean1-mean2, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut3[["Metastasis"]] = dtTests


## 3) AGE
dat=dfExp[!is.na(dfExp$Age),]

# Correlation test => numerical
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%ids.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # correlation
    cor = cor.test(thisExp$activity, thisExp$Age, method = 'spearman', use = 'pairwise.complete.obs')
    
    ## Prepare output
    out = c("All",thisSig, nsamps, cor$estimate, cor$p.value)
    return(out)
})))
colnames(dtTests) = c("CIN","Signature", "nsamps", "rho", "pval")
dtTests[,3:5]=sapply(3:5, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut3[["Age"]] = dtTests


## 4) AGE GROUPS
dat=dfExp[!is.na(dfExp$Age_group),]

# Correlation test => categories
allSigs = as.character(unique(dat$signature))
dtTests = as.data.frame(do.call(rbind,lapply(allSigs, function(thisSig) {
    # dataset
    thisExp = dat[dat$signature == thisSig, ]
    thisExp = thisExp[!is.na(thisExp$activity),]
    if(thisSig%in%allSigs[1:20]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%allSigs[21:30]){thisExp = thisExp[thisExp$WGS_AssayID%in%sbs.samps,]}
    if(thisSig%in%c(paste0("CX",c(1:5,7,8,11)))){thisExp = thisExp[thisExp$WGS_AssayID%in%cin.samps,]}
    if(thisSig%in%c("cSV_sig_1","cSV_sig_2","cSV_sig_3","cSV_sig_4","cSV_sig_5","cSV_sig_6")){thisExp = thisExp[thisExp$WGS_AssayID%in%sv.samps,]}
    
    # nsamples with activity
    nsamps=length(thisExp$activity[thisExp$activity>min(thisExp$activity)])
    
    # difference between presence/absence
    mean2=mean(thisExp$activity[thisExp$Age_group=="<=55"],na.rm=T)
    mean1=mean(thisExp$activity[thisExp$Age_group==">55"],na.rm=T)
    meandiff=mean1-mean2
    if(meandiff!=0){
        test = wilcox.test(thisExp$activity[thisExp$Age_group==">55"], 
                           thisExp$activity[thisExp$Age_group=="<=55"], alternative = "two.sided")
        pval = test$p.value
    } else {
        pval = 1.00
    }
    
    # effect size
    thisExp$Age_group=factor(thisExp$Age_group,levels=c(">55","<=55"))
    cohens = thisExp%>%rstatix::cohens_d(activity ~ Age_group, var.equal = FALSE)
    
    ## Prepare output
    out = c("All",thisSig, nsamps, mean1, mean2, meandiff, pval, cohens$effsize, as.character(cohens$magnitude))
    return(out)
})))
colnames(dtTests) = c("CIN", "Signature", "nsamps", "mean.hrisk", "mean.lrisk", "mean.diff", "pval", "cohens.d", "magnitud")
dtTests[,3:8]=sapply(3:8, function(x)as.numeric(dtTests[,x]))

# Correct p.values
dtTests$padj = p.adjust(dtTests$pval,method = "BH")

# Create output list to save at the end
lOut3[["AgeGroups"]] = dtTests


## SAVE OUTPUT!
# Labels
CLASSLABELS = names(lOut3)[names(lOut3)!="Age"]

# Data
dtOut3 = rbindlist(lOut3[CLASSLABELS], idcol = T)

## Prepare data for plotting
# Two plots overlapping => One for heatmap (mean diffs) and other for geom_point (p-value)
colnames(dtOut3)[1]="variable"
dtOut3$Signature = factor(dtOut3$Signature, levels = unique(dtOut3$Signature))
dtOut3$variable = factor(dtOut3$variable, levels = CLASSLABELS)

# Values are already q-values (see lapply above)
dtOut3$qval = cut(dtOut3$padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
dtOut3$cohens.d[dtOut3$nsamps<5]=NA
write.table(x = dtOut3,
            file = file.path(INPUT_DIR,
                             "Table_Ttest_MutSignatures_ClinicalData_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

#### PLOT ####
## Plot All vs CIN vs noCIN
dtAOut=rbind(fread(file.path(INPUT_DIR,"Table_Ttest_MutSignatures_ClinicalData_PPCG.txt")),
             rbind(fread(file.path(INPUT_DIR,"Table_Ttest_MutSignatures_ClinicalData_PPCG_CIN.txt")),
                         fread(file.path(INPUT_DIR,"Table_Ttest_MutSignatures_ClinicalData_PPCG_noCIN.txt"))))
dtAOut$Signature=gsub("_sig_","",dtAOut$Signature)
dtAOut$Signature = factor(dtAOut$Signature, levels = SigOrder)
dtAOut$variable = factor(dtAOut$variable, levels = CLASSLABELS)
dtAOut$CIN = factor(dtAOut$CIN, levels = c("All","No","Yes"), labels = c("All samples","Samples with CIN", "Samples without CIN"))

# Values are already q-values (see lapply above)
dtAOut$qval = cut(dtAOut$padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                  labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtAOut.sig = dtAOut[dtAOut$qval != ">0.15" & dtAOut$qval != "<0.15" & dtAOut$magnitud != "negligible" & !is.na(dtAOut$cohens.d), ]

pdf(file=paste0(PLOTS_DIR, "/SuppFig27_MutSigsExposures_ClinicalData_PPCG_CIN_vs_noCIN.pdf"), width = 150/25.4, height = 150/25.4)
p3 = ggplot(dtAOut, aes(x = Signature, y = variable, fill = cohens.d)) + geom_tile() + 
    facet_wrap(~CIN) +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", na.value = "white") + 
    labs(subtitle="", x="Mutational signatures", y="Clinical variables",
         fill = "Cohen's d", shape = "Wilcoxon's test\nq-value") +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0.5)) + coord_flip() +
    theme(aspect.ratio = 3) +
    geom_point(data = dtAOut.sig, aes(x = Signature, y = variable, shape = qval), size = 1.5)
print(p3)
dev.off()

####### END OF SCRIPT!!! #######################################################
