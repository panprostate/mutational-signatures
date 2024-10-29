################################################################################
## This script documents the correlation of mutational processes with clinical data 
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

# Create directories for outputs
OUTPUT_DIR=file.path(BASE,"outputs")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
PLOTS_DIR=file.path(BASE,"plots")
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
PPCG.TABLE = read.table(file.path(BASE,"PPCG_data","ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden),] #960
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$WGS_AssayID!="PPCG0142a_DNA",] #all SNVs mapped to SBS52 & SBS54 #959
cin.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)] #578
sv.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$no_cSV_sig_prop==0 & !is.na(PPCG.TABLE$no_cSV_sig_prop)] #824
sbs.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden)] #959
ids.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$ID_burden>=10 & !is.na(PPCG.TABLE$ID_burden)] #856

# Clinical data
CLINDAT=file.path(BASE, "/PPCG_data/ClinicalData")
CLINDAT=fread(paste0(CLINDAT,"/PPCGBasicDataV212024_DATA_2024-09-19.csv"))
colnames(CLINDAT)[3]="PPCG_Donor_ID"

# Metadata
METADAT=file.path(BASE, "/PPCG_data/Metadata")
METADAT=fread(paste0(METADAT,"/Sample_Donor_Tissue_Origin_01_June_2020.csv"))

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

# NEW RISK CATEGORY
DATA$new_ppcg_risk_category=factor(DATA$new_ppcg_risk_category, levels=c("low","intermediate","high"))

# PSA
DATA$psa_at_tumour_collection=as.numeric(DATA$psa_at_tumour_collection)
DATA$log_psa=log(DATA$psa_at_tumour_collection)

# GLEASON SCORE
# GG1 to GG5 => GG1+GG2 low risk vs GG3+GG4+GG5 high risk
DATA$gleason_grade[DATA$path_gleason_sum==6]="GG1"
DATA$gleason_grade[DATA$path_gleason_sum==7 & DATA$gleason_predominantly==3]="GG2"
DATA$gleason_grade[DATA$path_gleason_sum==7 & DATA$gleason_predominantly==4]="GG3"
DATA$gleason_grade[DATA$path_gleason_sum==8]="GG4"
DATA$gleason_grade[DATA$path_gleason_sum>8]="GG5"
DATA$gleason=NA
DATA$gleason[DATA$gleason_grade=="GG2" | DATA$gleason_grade=="GG3"]="GG1/GG2"
DATA$gleason[DATA$gleason_grade=="GG3" | DATA$gleason_grade=="GG4" | DATA$gleason_grade=="GG5"]="GG3/GG4/GG5"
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
DATA$relapse_ind[DATA$relapse_ind=="not applicable"]<-NA
DATA$relapse_ind=factor(DATA$relapse_ind,
                        levels=c("no relapse","relapsed"),
                                labels=c("No","Yes"))

# METASTATIS INDICATOR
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
#### 2. METASTASIS SURVIVAL ANALYSIS BASED ON CIN (Fig 6a) #####################
nocn.samps=PPCG.TABLE$WGS_AssayID[is.na(PPCG.TABLE$NoCIN_prop)] #60
COXDATA=left_join(PPCG.TABLE,DATA[,3:38],by="WGS_AssayID")
COXDATA=COXDATA[!COXDATA$WGS_AssayID%in%nocn.samps,] #899 samples

## 2.1. CIN vs noCIN
COXDATA$NoCIN_prop=factor(COXDATA$NoCIN_prop,levels=c(0,1))

# KM
cols=c("firebrick3","seagreen3")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NoCIN_prop, data = COXDATA)
pdf(file.path(PLOTS_DIR, "Fig6a_KM_MFS_PPCG_dCIN.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = COXDATA, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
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
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NoCIN_prop + Age_group + gleason + tstage, data=COXDATA)
summary(cox)

pdf(file.path(PLOTS_DIR, "Fig6a_COX_BMFS_PPCG_dCIN.pdf"), width = 70/25.4, height = 60/25.4)
pCM=ggforest_mod(cox, data = dat, main = "Hazard ratio", fontsize = 0.6)
ggpar(pCM, font.tickslab = c(1), font.main = c(4))
dev.off()


## 2.2. Individual signatures in CIN and noCIN samples
# CIN signatures
logCXEXPS=as.data.frame(cbind(PPCG.TABLE[,3],apply(PPCG.TABLE[,24:31], 2, function(x) compositions::clr(x)))) #log activities - Cox models don't like compositional data
colnames(logCXEXPS)=c("WGS_AssayID","logCX1","logCX2","logCX3","logCX4","logCX5","logCX7","logCX8","logCX11")
logCXEXPS[,2:9]=sapply(2:9, function(x)as.numeric(logCXEXPS[,x]))
dat=COXDATA[COXDATA$NoCIN_prop!=1,]
dat=left_join(dat,logCXEXPS,by="WGS_AssayID")

# SV signatures
logSVEXPS=as.data.frame(cbind(PPCG.TABLE[,3],apply(PPCG.TABLE[,c(45:50)], 2, function(x) compositions::clr(x)))) #SV rare results using activities
colnames(logSVEXPS)=c("WGS_AssayID","logcSV1","logcSV2","logcSV3","logcSV4","logcSV5","logcSV6")
logSVEXPS[,2:7]=sapply(2:7, function(x)as.numeric(logSVEXPS[,x]))
dat=left_join(dat,logSVEXPS,by="WGS_AssayID")

allSigs=c(colnames(PPCG.TABLE[,c(157:175,178,180:189)]),colnames(logSVEXPS)[2:7],colnames(logCXEXPS)[2:9])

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
        cox = coxph(reformulate(termlabels = paste(thisSig, "Country", "Age_group", "gleason", "tstage", sep = "+"), 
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
write.table(lCox, paste0(OUTPUT_DIR,"/Results_COX_MFS_MutSignatures.txt"), sep = "\t", 
            row.names = FALSE, col.names = TRUE, quote = FALSE)

## Prepare data for plotting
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
pdf(file=paste0(PLOTS_DIR, "/SuppFig27_COX_MFS_MutSignatures.pdf"), width = 60/25.4, height = 150/25.4)
print(p)
dev.off()


################################################################################
#### 3. CLINICAL OUTCOMES BASED ON DOMINANT MUT PROCESSES (Fig 6c) #############

# MUT.PROCESS ASSIGNMENT
ASSIGN=readRDS(paste0(BASE,"/mutprocesses/MutProcesses_Assignment_Patients_PPCG.rds"))

# Only samples with all 4 signatures
dfMutPr=ASSIGN #521
dfMutPr=left_join(ASSIGN,DATA[,3:38],by="WGS_AssayID")
dfMutPr$New_assignment=factor(dfMutPr$New_assignment,levels=c("Cluster-1","Cluster-2","Cluster-3","Cluster-4","Cluster-5","Cluster-6","Cluster-7","Cluster-8","Mixed"))

#### MFS ####
# KM
cols=c("skyblue3","pink","green1","purple3","orange","blue3","green4","red2","black")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ New_assignment, data = dfMutPr)
pdf(file.path(PLOTS_DIR, "Fig6c_KM_MFS_PPCG_MutProcesses.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = dfMutPr, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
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

# Cox model with NoCIN samples as reference
df=PPCG.TABLE
df=left_join(df,DATA[,3:38],by="WGS_AssayID")
df$cluster_id[df$NoCIN_prop==1]="NoCIN"
df=df[!is.na(df$cluster_id),]
df=left_join(df[,c(3,23,193:227)],ASSIGN,by="WGS_AssayID")
df$New_assignment[is.na(df$New_assignment)]="NoCIN"
df$New_assignment=factor(df$New_assignment,levels=c("NoCIN","Cluster-1","Cluster-2","Cluster-3","Cluster-4","Cluster-5","Cluster-6","Cluster-7","Cluster-8","Mixed"))
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ New_assignment + Age_group + gleason + tstage, data=df)
summary(cox)

pdf(file.path(PLOTS_DIR, "Fig6c_COX_MFS_PPCG_MutProcesses.pdf"), width = 70/25.4, height = 70/25.4)
pCM=ggforest_mod(cox, data = df, main = "Hazard ratio", fontsize = 0.6)
ggpar(pCM, font.tickslab = c(1), font.main = c(4))
dev.off()


#### METS & GLEASON ####
# To save the outpus and plot together
lFisherMutPr=list()

# mets
mets=c()
for (thisMutPr in unique(dfMutPr$New_assignment)){
    dat=dfMutPr
    dat$mutpr=ifelse(dat$New_assignment==thisMutPr,"Yes","No")
    n=length(dat$mutpr[dat$mutpr=="Yes"])
    ny=length(dat$mutpr[dat$mutpr=="Yes" & dat$Age_group=="<=55"])
    no=length(dat$mutpr[dat$mutpr=="Yes" & dat$Age_group==">55"])
    
    if(n>1){
        fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$mutpr),alternative = "two.sided")
        mets = rbind(mets,
                     c(thisMutPr, "CIN", "Metastasis", as.numeric(table(dat$mutpr)[2]), as.numeric(table(dat$mutpr)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
    }
    if(ny>1){
        fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$mutpr[dat$Age_group=="<=55"]),alternative = "two.sided")
        mets = rbind(mets,
                     c(thisMutPr, "CIN+EO", "Metastasis", as.numeric(table(dat$mutpr[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$mutpr[dat$Age_group=="<=55"])[1]), 
                       as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)) 
    }
    if(no>1){
        fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$mutpr[dat$Age_group==">55"]),alternative = "two.sided")
        mets = rbind(mets,
                     c(thisMutPr, "CIN+LO", "Metastasis", as.numeric(table(dat$mutpr[dat$Age_group==">55"])[2]), as.numeric(table(dat$mutpr[dat$Age_group=="<=55"])[1]), 
                       as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
    }
}


# gleason
gleason=c()
for (thisMutPr in unique(dfMutPr$New_assignment)){
    dat=dfMutPr
    dat$mutpr=ifelse(dat$New_assignment==thisMutPr,"Yes","No")
    n=length(dat$mutpr[dat$mutpr=="Yes"])
    ny=length(dat$mutpr[dat$mutpr=="Yes" & dat$Age_group=="<=55"])
    no=length(dat$mutpr[dat$mutpr=="Yes" & dat$Age_group==">55"])
    
    if(n>1){
        fisher=fisher.test(table(dat$gleason,dat$mutpr),alternative = "two.sided")
        gleason = rbind(gleason,
                        c(thisMutPr, "CIN", "Gleason", as.numeric(table(dat$mutpr)[2]), as.numeric(table(dat$mutpr)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
    }
    if(ny>1){
        fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$mutpr[dat$Age_group=="<=55"]),alternative = "two.sided")
        gleason = rbind(gleason,
                        c(thisMutPr, "CIN+EO", "Gleason", as.numeric(table(dat$mutpr[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$mutpr[dat$Age_group=="<=55"])[1]), 
                          as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)) 
    }
    if(no>1){
        fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$mutpr[dat$Age_group==">55"]),alternative = "two.sided")
        gleason = rbind(gleason,
                        c(thisMutPr, "CIN+LO", "Gleason", as.numeric(table(dat$mutpr[dat$Age_group==">55"])[2]), as.numeric(table(dat$mutpr[dat$Age_group=="<=55"])[1]), 
                          as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
    }
}

lFisherMutPr[["MutProcess"]] = rbind(mets,gleason)

## Fisher
dfFisherMutPr=as.data.frame(do.call(rbind, lFisherMutPr))
colnames(dfFisherMutPr)=c("MutProcess","group", "variable", "n.yes","n.no","OR","ci.down","ci.up","pval")
dfFisherMutPr[,4:9]=sapply(4:9, function(x)as.numeric(dfFisherMutPr[,x]))
row.names(dfFisherMutPr)=1:nrow(dfFisherMutPr)

# Save output & plot all results for figure
write.table(dfFisherMutPr, paste0(OUTPUT_DIR,"/Results_Fisher_ClinicalOutcomes_MutProcess.txt"), sep = "\t", 
            row.names = FALSE, col.names = TRUE, quote = FALSE)


################################################################################
#### 4. METASTASIS SURVIVAL ANALYSIS BASED ON RT (Fig 6b) ######################
RT=fread(paste0(BASE,"/covariates/sample_RT_groups.csv"))
colnames(RT)[1]="WGS_AssayID"
dfRT=left_join(df,RT[,c(1,4)],by="WGS_AssayID")
dfRT$RT_quartiles=factor(dfRT$RT_quartiles,levels = c("RT_grp_4","RT_grp_3","RT_grp_2","RT_grp_1"))

# KM
cols=c("#FABC3F","#E85C0D","#C7253E","#821131")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ RT_quartiles, data = dfRT)
pdf(file.path(PLOTS_DIR, "Fig6b_KM_MFS_PPCG_RT.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = dfRT, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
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
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ RT_quartiles + Age_group + gleason + tstage, data=dfRT)
summary(cox)

pdf(file.path(PLOTS_DIR, "Fig6b_COX_MFS_PPCG_RT.pdf"), width = 70/25.4, height = 60/25.4)
pCM=ggforest_mod(cox, data = dfRT, main = "Hazard ratio", fontsize = 0.6)
ggpar(pCM, font.tickslab = c(1), font.main = c(4))
dev.off()


################################################################################
#### 4. CLINICAL OUTCOMES BASED ON DDR #########################################

#### DDR deficient vs proficient based on gene list ####
COXDATA$DDR=NA
COXDATA$DDR[COXDATA$HRD=="PROFICIENT" & COXDATA$MMRD=="PROFICIENT" & COXDATA$BER=="PROFICIENT" & COXDATA$NER=="PROFICIENT" & COXDATA$NEHJ=="PROFICIENT"]=FALSE
COXDATA$DDR[COXDATA$HRD=="DEFIFICENT" | COXDATA$MMRD=="DEFICIENT" | COXDATA$BER=="DEFICIENT" | COXDATA$NER=="DEFICIENT" | COXDATA$NEHJ=="DEFICIENT"]=TRUE
dat=COXDATA[!is.na(COXDATA$DDR),]
prof.samps=dat$WGS_AssayID[dat$DDR==FALSE]

# To save the outpus and plot together
lFisherDDR=list()
lCoxDDR=list()

# All deficiencies vs proficient
# mets
fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$DDR),alternative = "two.sided") 
mets = c("DDR", "All", "Metastasis", as.numeric(table(dat$DDR)[2]), as.numeric(table(dat$DDR)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "CIN", "Metastasis", as.numeric(table(dat$DDR[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$DDR[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[!dat$WGS_AssayID%in%cin.samps],dat$DDR[!dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
mets = rbind(mets,
             c("DDR", "NoCIN", "Metastasis", as.numeric(table(dat$DDR[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$DDR[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$DDR[dat$Age_group=="<=55"]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "EarlyOnset", "Metastasis", as.numeric(table(dat$DDR[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$DDR[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$DDR[dat$Age_group==">55"]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "LateOnset", "Metastasis", as.numeric(table(dat$DDR[dat$Age_group==">55"])[2]), as.numeric(table(dat$DDR[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "CIN+EO", "Metastasis", as.numeric(table(dat$DDR[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "NoCIN+EO", "Metastasis", as.numeric(table(dat$DDR[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "CIN+LO", "Metastasis", as.numeric(table(dat$DDR[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("DDR", "NoCIN+LO", "Metastasis", as.numeric(table(dat$DDR[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))

# gleason
fisher=fisher.test(table(dat$gleason,dat$DDR),alternative = "two.sided") 
gleason = c("DDR", "All", "Gleason", as.numeric(table(dat$DDR)[2]), as.numeric(table(dat$DDR)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$gleason[dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
gleason = rbind(gleason,
             c("DDR", "CIN", "Gleason", as.numeric(table(dat$DDR[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$DDR[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[!(dat$WGS_AssayID%in%cin.samps)],dat$DDR[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "NoCIN", "Gleason", as.numeric(table(dat$DDR[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$DDR[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$DDR[dat$Age_group=="<=55"]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "EarlyOnset", "Gleason", as.numeric(table(dat$DDR[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$DDR[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$DDR[dat$Age_group==">55"]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "LateOnset", "Gleason", as.numeric(table(dat$DDR[dat$Age_group==">55"])[2]), as.numeric(table(dat$DDR[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "CIN+EO", "Gleason", as.numeric(table(dat$DDR[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "NoCIN+EO", "Gleason", as.numeric(table(dat$DDR[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "CIN+LO", "Gleason", as.numeric(table(dat$DDR[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$DDR[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
             c("DDR", "NoCIN+LO", "Gleason", as.numeric(table(dat$DDR[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$DDR[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
lFisherDDR[["DDR"]] = rbind(mets,gleason)

# cox
cols=c("magenta3","gray60")
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ DDR, data = dat)
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ DDR + Age_group + log_psa + gleason + tstage, data=dat)
out = c("All",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
       summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5])

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ DDR, data = dat[dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ DDR + Age_group + log_psa + gleason + tstage, data=dat[dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("CIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
       summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ DDR, data = dat[!dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ DDR + Age_group + log_psa + gleason + tstage, data=dat[!dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("NoCIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

lCoxDDR[["DDR"]]=as.data.frame(out)


#### HRD vs noHRD ####
cols=c("gray60","magenta3")
dat=COXDATA[COXDATA$HRD!="MAYBE.DEF",]
dat=dat[dat$HRD=="DEFICIENT" | dat$WGS_AssayID%in%prof.samps,]
dat$HRD=factor(dat$HRD,levels=c("PROFICIENT","DEFICIENT"))

# mets
fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$HRD),alternative = "two.sided") 
mets = c("HRD", "All", "Metastasis", as.numeric(table(dat$HRD)[2]), as.numeric(table(dat$HRD)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
mets = rbind(mets,
             c("HRD", "CIN", "Metastasis", as.numeric(table(dat$HRD[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$HRD[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[!(dat$WGS_AssayID%in%cin.samps)],dat$HRD[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "NoCIN", "Metastasis", as.numeric(table(dat$HRD[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$HRD[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$HRD[dat$Age_group=="<=55"]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "EarlyOnset", "Metastasis", as.numeric(table(dat$HRD[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$HRD[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$HRD[dat$Age_group==">55"]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "LateOnset", "Metastasis", as.numeric(table(dat$HRD[dat$Age_group==">55"])[2]), as.numeric(table(dat$HRD[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "CIN+EO", "Metastasis", as.numeric(table(dat$HRD[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$HRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "NoCIN+EO", "Metastasis", as.numeric(table(dat$HRD[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$HRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "CIN+LO", "Metastasis", as.numeric(table(dat$HRD[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$HRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("HRD", "NoCIN+LO", "Metastasis", as.numeric(table(dat$HRD[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$HRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))

# gleason
fisher=fisher.test(table(dat$gleason,dat$HRD),alternative = "two.sided") 
gleason = c("HRD", "All", "Gleason", as.numeric(table(dat$HRD)[2]), as.numeric(table(dat$HRD)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$gleason[dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
gleason = rbind(gleason,
                c("HRD", "CIN", "Gleason", as.numeric(table(dat$HRD[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$HRD[dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[!(dat$WGS_AssayID%in%cin.samps)],dat$HRD[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "NoCIN", "Gleason", as.numeric(table(dat$HRD[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$HRD[!dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$HRD[dat$Age_group=="<=55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "EarlyOnset", "Gleason", as.numeric(table(dat$HRD[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$HRD[dat$Age_group=="<=55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$HRD[dat$Age_group==">55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "LateOnset", "Gleason", as.numeric(table(dat$HRD[dat$Age_group==">55"])[2]), as.numeric(table(dat$HRD[dat$Age_group==">55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "CIN+EO", "Gleason", as.numeric(table(dat$HRD[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$HRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "NoCIN+EO", "Gleason", as.numeric(table(dat$HRD[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$HRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "CIN+LO", "Gleason", as.numeric(table(dat$HRD[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$HRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$HRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("HRD", "NoCIN+LO", "Gleason", as.numeric(table(dat$HRD[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$HRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
lFisherDDR[["HRD"]] = rbind(mets,gleason)

# cox
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ HRD, data = dat)
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ HRD + Age_group + log_psa + gleason + tstage, data=dat)
out = c("All",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
        summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5])

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ HRD, data = dat[dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ HRD + Age_group + log_psa + gleason + tstage, data=dat[dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("CIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ HRD, data = dat[!dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ HRD + Age_group + log_psa + gleason + tstage, data=dat[!dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("NoCIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

lCoxDDR[["HRD"]]=as.data.frame(out)


#### MMRD vs noMMRD ####
dat=COXDATA[COXDATA$MMRD!="MAYBE.DEF",]
dat=dat[dat$MMRD=="DEFICIENT" | dat$WGS_AssayID%in%prof.samps,]
dat$MMRD=factor(dat$MMRD,levels=c("PROFICIENT","DEFICIENT"))

# mets
fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$MMRD),alternative = "two.sided") 
mets = c("MMRD", "All", "Metastasis", as.numeric(table(dat$MMRD)[2]), as.numeric(table(dat$MMRD)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
mets = rbind(mets,
             c("MMRD", "CIN", "Metastasis", as.numeric(table(dat$MMRD[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$MMRD[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[!(dat$WGS_AssayID%in%cin.samps)],dat$MMRD[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "NoCIN", "Metastasis", as.numeric(table(dat$MMRD[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$MMRD[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$MMRD[dat$Age_group=="<=55"]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "EarlyOnset", "Metastasis", as.numeric(table(dat$MMRD[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$MMRD[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$MMRD[dat$Age_group==">55"]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "LateOnset", "Metastasis", as.numeric(table(dat$MMRD[dat$Age_group==">55"])[2]), as.numeric(table(dat$MMRD[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "CIN+EO", "Metastasis", as.numeric(table(dat$MMRD[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$MMRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "NoCIN+EO", "Metastasis", as.numeric(table(dat$MMRD[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$MMRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "CIN+LO", "Metastasis", as.numeric(table(dat$MMRD[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$MMRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("MMRD", "NoCIN+LO", "Metastasis", as.numeric(table(dat$MMRD[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$MMRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))

# gleason
fisher=fisher.test(table(dat$gleason,dat$MMRD),alternative = "two.sided") 
gleason = c("MMRD", "All", "Gleason", as.numeric(table(dat$MMRD)[2]), as.numeric(table(dat$MMRD)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$gleason[dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
gleason = rbind(gleason,
                c("MMRD", "CIN", "Gleason", as.numeric(table(dat$MMRD[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$MMRD[dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[!(dat$WGS_AssayID%in%cin.samps)],dat$MMRD[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "NoCIN", "Gleason", as.numeric(table(dat$MMRD[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$MMRD[!dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$MMRD[dat$Age_group=="<=55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "EarlyOnset", "Gleason", as.numeric(table(dat$MMRD[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$MMRD[dat$Age_group=="<=55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$MMRD[dat$Age_group==">55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "LateOnset", "Gleason", as.numeric(table(dat$MMRD[dat$Age_group==">55"])[2]), as.numeric(table(dat$MMRD[dat$Age_group==">55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "CIN+EO", "Gleason", as.numeric(table(dat$MMRD[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$MMRD[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "NoCIN+EO", "Gleason", as.numeric(table(dat$MMRD[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$MMRD[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "CIN+LO", "Gleason", as.numeric(table(dat$MMRD[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$MMRD[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$MMRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("MMRD", "NoCIN+LO", "Gleason", as.numeric(table(dat$MMRD[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$MMRD[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
lFisherDDR[["MMRD"]] = rbind(mets,gleason)

# cox
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ MMRD, data = dat)
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ MMRD + Age_group + log_psa + gleason + tstage, data=dat)
out = c("All",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
        summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5])

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ MMRD, data = dat[dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ MMRD + Age_group + log_psa + gleason + tstage, data=dat[dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("CIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ MMRD, data = dat[!dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ MMRD + Age_group + log_psa + gleason + tstage, data=dat[!dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("NoCIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

lCoxDDR[["MMRD"]]=as.data.frame(out)



#### NHEJd vs NHEJp ####
dat=COXDATA[COXDATA$NEHJ!="MAYBE.DEF",]
dat=dat[dat$NEHJ=="DEFICIENT" | dat$WGS_AssayID%in%prof.samps,]
dat$NEHJ=factor(dat$NEHJ,levels=c("PROFICIENT","DEFICIENT"))

# mets
fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$NEHJ),alternative = "two.sided") 
mets = c("NEHJ", "All", "Metastasis", as.numeric(table(dat$NEHJ)[2]), as.numeric(table(dat$NEHJ)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
mets = rbind(mets,
             c("NEHJ", "CIN", "Metastasis", as.numeric(table(dat$NEHJ[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NEHJ[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[!(dat$WGS_AssayID%in%cin.samps)],dat$NEHJ[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "NoCIN", "Metastasis", as.numeric(table(dat$NEHJ[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NEHJ[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$NEHJ[dat$Age_group=="<=55"]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "EarlyOnset", "Metastasis", as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$NEHJ[dat$Age_group==">55"]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "LateOnset", "Metastasis", as.numeric(table(dat$NEHJ[dat$Age_group==">55"])[2]), as.numeric(table(dat$NEHJ[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "CIN+EO", "Metastasis", as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NEHJ[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "NoCIN+EO", "Metastasis", as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NEHJ[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "CIN+LO", "Metastasis", as.numeric(table(dat$NEHJ[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NEHJ[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NEHJ", "NoCIN+LO", "Metastasis", as.numeric(table(dat$NEHJ[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NEHJ[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))

# gleason
fisher=fisher.test(table(dat$gleason,dat$NEHJ),alternative = "two.sided") 
gleason = c("NEHJ", "All", "Gleason", as.numeric(table(dat$NEHJ)[2]), as.numeric(table(dat$NEHJ)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$gleason[dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
gleason = rbind(gleason,
                c("NEHJ", "CIN", "Gleason", as.numeric(table(dat$NEHJ[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NEHJ[dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[!(dat$WGS_AssayID%in%cin.samps)],dat$NEHJ[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "NoCIN", "Gleason", as.numeric(table(dat$NEHJ[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NEHJ[!dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$NEHJ[dat$Age_group=="<=55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "EarlyOnset", "Gleason", as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$NEHJ[dat$Age_group==">55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "LateOnset", "Gleason", as.numeric(table(dat$NEHJ[dat$Age_group==">55"])[2]), as.numeric(table(dat$NEHJ[dat$Age_group==">55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "CIN+EO", "Gleason", as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NEHJ[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "NoCIN+EO", "Gleason", as.numeric(table(dat$NEHJ[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NEHJ[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "CIN+LO", "Gleason", as.numeric(table(dat$NEHJ[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NEHJ[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$NEHJ[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NEHJ", "NoCIN+LO", "Gleason", as.numeric(table(dat$NEHJ[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NEHJ[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
lFisherDDR[["NHEJ"]] = rbind(mets,gleason)


km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NEHJ, data = dat)
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NEHJ + Age_group + log_psa + gleason + tstage, data=dat)
out = c("All",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
        summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5])

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NEHJ, data = dat[dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NEHJ + Age_group + log_psa + gleason + tstage, data=dat[dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("CIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NEHJ, data = dat[!dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NEHJ + Age_group + log_psa + gleason + tstage, data=dat[!dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("NoCIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

lCoxDDR[["NHEJ"]]=as.data.frame(out)


#### NERd vs NERp ####
dat=COXDATA[COXDATA$NER!="MAYBE.DEF",]
dat=dat[dat$NER=="DEFICIENT" | dat$WGS_AssayID%in%prof.samps,]
dat$NER=factor(dat$NER,levels=c("PROFICIENT","DEFICIENT"))

# mets
fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$NER),alternative = "two.sided") 
mets = c("NER", "All", "Metastasis", as.numeric(table(dat$NER)[2]), as.numeric(table(dat$NER)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$WGS_AssayID%in%cin.samps],dat$NER[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
mets = rbind(mets,
             c("NER", "CIN", "Metastasis", as.numeric(table(dat$NER[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NER[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[!(dat$WGS_AssayID%in%cin.samps)],dat$NER[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "NoCIN", "Metastasis", as.numeric(table(dat$NER[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NER[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$NER[dat$Age_group=="<=55"]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "EarlyOnset", "Metastasis", as.numeric(table(dat$NER[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$NER[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$NER[dat$Age_group==">55"]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "LateOnset", "Metastasis", as.numeric(table(dat$NER[dat$Age_group==">55"])[2]), as.numeric(table(dat$NER[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "CIN+EO", "Metastasis", as.numeric(table(dat$NER[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "NoCIN+EO", "Metastasis", as.numeric(table(dat$NER[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "CIN+LO", "Metastasis", as.numeric(table(dat$NER[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("NER", "NoCIN+LO", "Metastasis", as.numeric(table(dat$NER[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$NER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))

# gleason
fisher=fisher.test(table(dat$gleason,dat$NER),alternative = "two.sided") 
gleason = c("NER", "All", "Gleason", as.numeric(table(dat$NER)[2]), as.numeric(table(dat$NER)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$gleason[dat$WGS_AssayID%in%cin.samps],dat$NER[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
gleason = rbind(gleason,
                c("NER", "CIN", "Gleason", as.numeric(table(dat$NER[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NER[dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[!(dat$WGS_AssayID%in%cin.samps)],dat$NER[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "NoCIN", "Gleason", as.numeric(table(dat$NER[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$NER[!dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$NER[dat$Age_group=="<=55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "EarlyOnset", "Gleason", as.numeric(table(dat$NER[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$NER[dat$Age_group=="<=55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$NER[dat$Age_group==">55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "LateOnset", "Gleason", as.numeric(table(dat$NER[dat$Age_group==">55"])[2]), as.numeric(table(dat$NER[dat$Age_group==">55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "CIN+EO", "Gleason", as.numeric(table(dat$NER[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "NoCIN+EO", "Gleason", as.numeric(table(dat$NER[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "CIN+LO", "Gleason", as.numeric(table(dat$NER[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$NER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("NER", "NoCIN+LO", "Gleason", as.numeric(table(dat$NER[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$NER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
lFisherDDR[["NER"]] = rbind(mets,gleason)

#cox
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NER, data = dat)
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NER + Age_group + log_psa + gleason + tstage, data=dat)
out = c("All",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
        summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5])

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NER, data = dat[dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NER + Age_group + log_psa + gleason + tstage, data=dat[dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("CIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NER, data = dat[!dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ NER + Age_group + log_psa + gleason + tstage, data=dat[!dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("NoCIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

lCoxDDR[["NER"]]=as.data.frame(out)


#### BERd vs BERp ####
dat=COXDATA[COXDATA$BER!="MAYBE.DEF",]
dat=dat[dat$BER=="DEFICIENT" | dat$WGS_AssayID%in%prof.samps,]
dat$BER=factor(dat$BER,levels=c("PROFICIENT","DEFICIENT"))

# mets
fisher=fisher.test(table(dat$new_metastatic_biology_indicator,dat$BER),alternative = "two.sided") 
mets = c("BER", "All", "Metastasis", as.numeric(table(dat$BER)[2]), as.numeric(table(dat$BER)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$WGS_AssayID%in%cin.samps],dat$BER[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
mets = rbind(mets,
             c("BER", "NoCIN", "Metastasis", as.numeric(table(dat$BER[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$BER[dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[!(dat$WGS_AssayID%in%cin.samps)],dat$BER[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "CIN", "Metastasis", as.numeric(table(dat$BER[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$BER[!dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55"],dat$BER[dat$Age_group=="<=55"]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "EarlyOnset", "Metastasis", as.numeric(table(dat$BER[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$BER[dat$Age_group=="<=55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55"],dat$BER[dat$Age_group==">55"]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "LateOnset", "Metastasis", as.numeric(table(dat$BER[dat$Age_group==">55"])[2]), as.numeric(table(dat$BER[dat$Age_group==">55"])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "CIN+EO", "Metastasis", as.numeric(table(dat$BER[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$BER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "NoCIN+EO", "Metastasis", as.numeric(table(dat$BER[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$BER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "CIN+LO", "Metastasis", as.numeric(table(dat$BER[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$BER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$new_metastatic_biology_indicator[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
mets = rbind(mets,
             c("BER", "NoCIN+LO", "Metastasis", as.numeric(table(dat$BER[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
               as.numeric(table(dat$BER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
               as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))

# gleason
fisher=fisher.test(table(dat$gleason,dat$BER),alternative = "two.sided") 
gleason = c("BER", "All", "Gleason", as.numeric(table(dat$BER)[2]), as.numeric(table(dat$BER)[1]), as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value)
fisher=fisher.test(table(dat$gleason[dat$WGS_AssayID%in%cin.samps],dat$BER[dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided") 
gleason = rbind(gleason,
                c("BER", "CIN", "Gleason", as.numeric(table(dat$BER[dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$BER[dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[!(dat$WGS_AssayID%in%cin.samps)],dat$BER[!(dat$WGS_AssayID%in%cin.samps)]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "NoCIN", "Gleason", as.numeric(table(dat$BER[!dat$WGS_AssayID%in%cin.samps])[2]), as.numeric(table(dat$BER[!dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55"],dat$BER[dat$Age_group=="<=55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "EarlyOnset", "Gleason", as.numeric(table(dat$BER[dat$Age_group=="<=55"])[2]), as.numeric(table(dat$BER[dat$Age_group=="<=55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55"],dat$BER[dat$Age_group==">55"]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "LateOnset", "Gleason", as.numeric(table(dat$BER[dat$Age_group==">55"])[2]), as.numeric(table(dat$BER[dat$Age_group==">55"])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "CIN+EO", "Gleason", as.numeric(table(dat$BER[dat$Age_group=="<=55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$BER[dat$Age_group=="<=55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "NoCIN+EO", "Gleason", as.numeric(table(dat$BER[dat$Age_group=="<=55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$BER[dat$Age_group=="<=55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "CIN+LO", "Gleason", as.numeric(table(dat$BER[dat$Age_group==">55"& dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$BER[dat$Age_group==">55" & dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
fisher=fisher.test(table(dat$gleason[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps],dat$BER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps]),alternative = "two.sided")
gleason = rbind(gleason,
                c("BER", "NoCIN+LO", "Gleason", as.numeric(table(dat$BER[dat$Age_group==">55"& !dat$WGS_AssayID%in%cin.samps])[2]), 
                  as.numeric(table(dat$BER[dat$Age_group==">55" & !dat$WGS_AssayID%in%cin.samps])[1]), 
                  as.numeric(fisher$estimate), fisher$conf.int[1], fisher$conf.int[2], fisher$p.value))
lFisherDDR[["BER"]] = rbind(mets,gleason)

#cox
km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ BER, data = dat)
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ BER + Age_group + log_psa + gleason + tstage, data=dat)
out = c("All",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
        summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5])

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ BER, data = dat[dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ BER + Age_group + log_psa + gleason + tstage, data=dat[dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("CIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

km = survfit(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ BER, data = dat[!dat$WGS_AssayID%in%cin.samps,])
cox = coxph(Surv(donor_first_mets_interval_from_m0, as.numeric(mets_ind)) ~ BER + Age_group + log_psa + gleason + tstage, data=dat[!dat$WGS_AssayID%in%cin.samps,])
out = rbind(out,c("NoCIN",km$n[1],km$n[2],surv_median(km)$median[1],surv_median(km)$median[2],surv_pvalue(km)$pval,
                  summary(cox)$conf.int[1,1],summary(cox)$conf.int[1,3],summary(cox)$conf.int[1,4],summary(cox)$coefficients[1,5]))

lCoxDDR[["BER"]]=as.data.frame(out)


#### Plot & Save ####

## Cox
dfCoxDDR=as.data.frame(rbindlist(lCoxDDR, idcol = T))
colnames(dfCoxDDR)=c("MutProcess","group","n.prof","n.def","median.prof","median.def","logrank.pval","HR","ci.down","ci.up","pval")
dfCoxDDR[,3:11]=sapply(3:11, function(x)as.numeric(dfCoxDDR[,x]))

# Save output & plot all results for figure
write.table(dfCoxDDR, paste0(OUTPUT_DIR,"/Results_COX_MFS_DDRpaths.txt"), sep = "\t", 
            row.names = FALSE, col.names = TRUE, quote = FALSE)

dfCoxDDR$Significant=ifelse(dfCoxDDR$pval<0.05,TRUE,FALSE)
dfCoxDDR$group=factor(dfCoxDDR$group,levels = c("All","NoCIN","CIN"))
dfCoxDDR$MutProcess=factor(dfCoxDDR$MutProcess,levels = c("DDR","HRD","MMRD","BER","NER","NHEJ"))


## Fisher
dfFisherDDR=as.data.frame(do.call(rbind, lFisherDDR))
colnames(dfFisherDDR)=c("MutProcess","group", "variable", "n.yes","n.no","OR","ci.down","ci.up","pval")
dfFisherDDR[,4:9]=sapply(4:9, function(x)as.numeric(dfFisherDDR[,x]))
row.names(dfFisherDDR)=1:nrow(dfFisherDDR)

# Save output & plot all results for figure
write.table(dfFisherDDR, paste0(OUTPUT_DIR,"/Results_Fisher_ClinicalOutcomes_DDRpaths.txt"), sep = "\t", 
            row.names = FALSE, col.names = TRUE, quote = FALSE)


#### FIGURE 6d&e #####
# Adjust p-values
dfFisherDDR$padj=p.adjust(dfFisherDDR$pval,method = "BH")
dfFisherMutPr$padj=p.adjust(dfFisherMutPr$pval,method = "BH")

# Join datasets
dfFisher=rbind(dfFisherDDR,dfFisherMutPr)
dfFisher$Significant=ifelse(dfFisher$pval<0.05,TRUE,FALSE)
dfFisher$MutProcess=factor(dfFisher$MutProcess,
                           levels=c("DDR","HRD","MMRD","NEHJ","NER","BER",
                                    # "HRD_sigs","MMRD_sigs","REPSTRESS","AMP.REPSTRESS","cSV1.REPSTRESS","CLOCK","Age_group",
                                    "Cluster-1","Cluster-2","Cluster-3","Cluster-4","Cluster-5","Cluster-6","Cluster-7","Cluster-8","Mixed"),
                           labels = c("DDR","HRD","MMRd","NHEJ","NER","BER",
                                      # "HRDSigs","MMRdSigs","RepStress","CX8+CX11","cSV1","Clock","Age",
                                      "Clust1","Clust2","Clust3","Clust4","Clust5","Clust6","Clust7","Clust8","Mix"))
dfFisher$group=factor(dfFisher$group, 
                      levels=c("All","EarlyOnset","LateOnset","CIN","CIN+EO","CIN+LO","NoCIN","NoCIN+EO","NoCIN+LO"),
                      labels=c("All", "Early-onset samples", "Late-onset samples", "Samples with CIN", "EO samples with CIN",
                               "LO samples with CIN", "Samples without CIN", "EO samples without CIN", "LO samples without CIN"))
dfFisher$OR[dfFisher$n.yes<5]=NA
dfFisher$ci.up[dfFisher$n.yes<5]=NA
dfFisher$ci.down[dfFisher$n.yes<5]=NA

## Figure 6e & S26 => Fisher's test
dfFisher$qval = cut(dfFisher$padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                labels = c("<0.01", "<0.05", "<0.15", ">0.15"))
dfFisher.sig = dfFisher[dfFisher$qval!="<0.15" & dfFisher$qval!=">0.15", ]
dfFisher.sig = dfFisher.sig[dfFisher.sig$n.yes>5,]
dfFisher$OR[dfFisher$OR>=8]=8

pdf(file=paste0(PLOTS_DIR, "/Fig6d_SuppFig26_Fisher_ClinicalData_PPCG.pdf"), width = 100/25.4, height = 120/25.4)
pF = ggplot(dfFisher, aes(x = MutProcess, y = group, fill = OR)) + geom_tile() + 
    facet_wrap(~variable) +
    scale_fill_gradient2(low = "blue", midpoint = 1, mid = "white", high = "red", na.value = "white", 
                          breaks=c(0,0.2,0.5,1,1.5,2,3,4,6,8), limits=c(0, 8)) +
    labs(title="", subtitle = "",
         x="", y="",
         fill = "Fisher's test\nodds ratio", shape = "Q-value") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_flip() +
    theme(aspect.ratio = 2) +
    geom_point(data = dfFisher.sig, aes(x = MutProcess, y = group, shape = qval), size = 1.5)
print(pF)
dev.off()


## Figure 6c => Cox models
dfCoxDDR$Significant=ifelse(dfCoxDDR$pval<0.05,TRUE,FALSE)
dfCoxDDR$group = factor(dfCoxDDR$group , levels = c("All","NoCIN","CIN"))

dfCoxDDR$qval = cut(dfCoxDDR$pval, breaks = c(0, 0.01, 0.05, 0.15, 1),
                labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

dfCoxDDR.sig = dfCoxDDR[dfCoxDDR$qval!=">0.15", ]

# Plot
nSets=length(unique(dfCoxDDR$MutProcess))
p = ggplot(dfCoxDDR, aes(y = MutProcess, x = group, color = HR, shape = qval)) + 
    geom_blank() +
    annotate("rect", 
             xmin = (seq(1, 3, by = 2) - 0.5), 
             xmax = (seq(1, 3, by = 2) + 0.5), 
             ymin = 0.5, ymax = nSets + 0.5, alpha = 0.05) + 
    annotate("rect", xmin = 0, xmax = 3 + 0.5, 
             ymin = (seq(1, nSets, by = 2) - 0.5), 
             ymax = (seq(1, nSets, by = 2) + 0.5), alpha = 0.05) +
    geom_point(size = 2.5) + scale_shape_manual(values = c(16,17,15,18)) +
    theme(axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5), axis.title.x = element_blank(), 
          axis.title.y = element_blank(), 
          plot.margin = margin( t = 5, r = 5, b = 5, l = 5, "pt")) +
    scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
    scale_color_gradient2(low = "blue", midpoint = 1, mid = "white", high = "red", na.value = "white", 
                          breaks=c(0,0.5,1,1.5,2,3), limits=c(0, 4))+
    guides(fill = guide_colourbar(barwidth = 0.5, barheight = 15)) + coord_fixed(ratio = 0.6)+ #coord_equal() + 
    labs(subtitle = "", colour = "HR", shape = "P-value", y = "Mutational processes")

# save for Supp Figure
pdf(file=paste0(PLOTS_DIR, "/Fig6c_COX_MFS_MutProcesses.pdf"), width = 60/25.4, height = 60/25.4)
print(p)
dev.off()



################################################################################
#### 5. MUT SIGNATURES IN SAMPLES WITHOUT CIN ############################
nocin.samps=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==1 & !is.na(PPCG.TABLE$NoCIN_prop)]
PPCG.TABLE.NoCIN=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%nocin.samps,]

# 426/551 (78%) samples with dCIN have >55 years & 164/321 (51%) samples without dCIN have >55 years
table(COXDATA$NoCIN_prop,COXDATA$Age_group) 
fisher.test(table(COXDATA$NoCIN_prop,COXDATA$Age_group),alternative = "two.sided") #p-value = 8.536e-14

## 3.1. DDR pathways compared to samples with dCIN
dtDDR = as.data.frame(reshape2::melt(PPCG.TABLE[,c(3,23,92:96)], id = c("WGS_AssayID","NoCIN_prop")))
dtDDR$variable=as.character(dtDDR$variable)

allDDRs = unique(dtDDR$variable)
dfTests = as.data.frame(do.call(rbind,lapply(allDDRs, function(thisDDR){
    print(thisDDR)
    
    dat=dtDDR[dtDDR$variable==thisDDR,]
    dat=dat[!is.na(dat$NoCIN_prop) & dat$value!="MAYBE.DEF",]
    
    tab=table(dat$value,dat$NoCIN_prop)
    def.yes=tab[1,1]/sum(tab[1,])
    def.no=tab[1,2]/sum(tab[1,])
    prof.yes=tab[2,1]/sum(tab[2,])
    prof.no=tab[2,2]/sum(tab[2,])
    test=fisher.test(x = tab, alternative = "two.sided")
    
    out=c(thisDDR,tab[1,1],def.yes,tab[1,2],def.no,tab[2,1],prof.yes,tab[2,2],prof.no,test$p.value,test$estimate,test$conf.int[1],test$conf.int[2])
    return(out)
})))
colnames(dfTests)=c("DDRpath","ndef.CIN","fdef.CIN","ndef.nCIN","fdef.nCIN","nprof.CIN","fprof.CIN","nprof.nCIN","fprof.nCIN","p-val","OR","lowCI","upCI")
dfTests[,2:13]=sapply(2:13,function(x)as.numeric(dfTests[,x]))

# only HRD is enriched in dCIN compared to noCIN (which is expected)

## 3.2. Samples with deficiency in DDR pathways in noCIN samples
dtDDR = as.data.frame(reshape2::melt(PPCG.TABLE.NoCIN[,c(3,93:97)], id = "WGS_AssayID"))
# table(dtDDR$variable,dtDDR$value)

## Order samples by clustering
SIGS.NoCIN=PPCG.TABLE.NoCIN[,c(117:136,147:156,38:43)]
SIGS.NoCIN=na.omit(SIGS.NoCIN)


## 3.3. Association of individual signatures with clinical data
scExp=PPCG.TABLE.NoCIN[,c(3,117:136,147:156,38:43)]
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
            file = file.path(OUTPUT_DIR,
                             "Table_Ttest_MutSignatures_ClinicalData_PPCG_noCIN.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


################################################################################
#### 6. MUT SIGNATURES IN SAMPLES WITH CIN ############################
cin.samps=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)]
PPCG.TABLE.CIN=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin.samps,]

# SIGNATURES
scExp=PPCG.TABLE[,c(3,117:136,147:156,38:43,84:91)]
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
            file = file.path(OUTPUT_DIR,
                             "Table_Ttest_MutSignatures_ClinicalData_PPCG_CIN.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


################################################################################
#### 7. MUT SIGNATURES IN ALL SAMPLES #############################################

## Association of individual signatures with clinical outcomes
scExp=PPCG.TABLE[,c(3,117:136,147:156,38:43,84:91)]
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
            file = file.path(OUTPUT_DIR,
                             "Table_Ttest_MutSignatures_ClinicalData_PPCG.txt"),
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

#### PLOT ####
## Plot All vs CIN vs noCIN
dtAOut=rbind(dtOut,rbind(dtOut2,dtOut3))
dtAOut$Signature=gsub("_sig_","",dtAOut$Signature)
dtAOut$Signature = factor(dtAOut$Signature, levels = SigOrder)
dtAOut$variable = factor(dtAOut$variable, levels = CLASSLABELS)
dtAOut$CIN = factor(dtAOut$CIN, levels = c("All","No","Yes"), labels = c("All samples","Samples with CIN", "Samples without CIN"))

# Values are already q-values (see lapply above)
dtAOut$qval = cut(dtAOut$padj, breaks = c(0, 0.01, 0.05, 0.15, 1),
                  labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtAOut.sig = dtAOut[dtAOut$qval != ">0.15" & dtAOut$qval != "<0.15" & dtAOut$magnitud != "negligible" & !is.na(dtAOut$cohens.d), ]

pdf(file=paste0(PLOTS_DIR, "/SuppFig28_MutSigsExposures_ClinicalData_PPCG_CIN_vs_noCIN.pdf"), width = 150/25.4, height = 150/25.4)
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


