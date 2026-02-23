################################################################################
# Validate clinical associations using data from HMF prostate cancers
# 
# Genomic data:
#   - CX signatures (from copy number profiles at 30kb resolution)
#   - cSV signatures
#   - SBS and ID signatures
#
# Clinical data:
#   - Extracted from raw data in previous script!
################################################################################

# Clean environment
freshr::freshr()

### LIBRARIES
library(this.path)
library(readr)
library(data.table)
library(dplyr)
library(ComplexHeatmap)
library(ggplot2)
library(ggthemes)
library(readxl)
library(readr)
library(xml2)
library(GenomicRanges)
library(foreach)
library(doMC)
library(YAPSA)
library(lemon)
library(survival)
library(survminer)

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


power_calc <- function(alpha=0.05, power=0.8, P=1, Rsquared=0, pred_prop, hr){
    # This function performs a power calculation specific to cox models, giving
    # as output the number of patients required to be powered.
    # Inputs: 
    #         alpha - the risk of rejecting a true null hypothesis, normally 0.05
    #         power - the likelihood of detecting an effect if it exists, normally 0.2
    #         P - the proportion of patients that did not have an event (e.g. death)
    #             before the end of the clinical history
    #         Rsquared - the Rsquared correlation between the predictor variable
    #                    and the covariates
    #         pred_prop - the proportion of patients who were predicted positive
    #         hr - the expected or observed hazard ratio
    # Outputs:
    #         d - the number of patients required in a powered cohort
    zscore_alpha <- qnorm(p=1-alpha, mean=0, sd=1) # Assume 1-tailed
    zscore_power <- qnorm(p=power, mean=0, sd=1)
    numerator <- (zscore_alpha + zscore_power)^2
    variance <- var(c(rep(1, pred_prop*10000),
                      rep(0, (1-pred_prop)*10000))) # Variance tends to a limit as n 
    # increases, so we approximate the limit here by multiplying by 10000
    Bsquared <- log(hr)^2
    denominator <- P * (1 - Rsquared) * variance * Bsquared
    d <- numerator / denominator
    d
}


power_calc_inv <- function(alpha=0.05, power=0.8, P=1, Rsquared=0, pred_prop, d){
    # This function functions similarly to power_calc, but instead for a given 
    # sample size d, it calculates the HR that the cohort is powered to detect.
    # Inputs: 
    #         alpha - the risk of rejecting a true null hypothesis, normally 0.05
    #         power - the likelihood of detecting an effect if it exists, normally 0.2
    #         P - the proportion of patients that did not have an event (e.g. death)
    #             before the end of the clinical history
    #         Rsquared - the Rsquared correlation between the predictor variable
    #                    and the covariates
    #         pred_prop - the proportion of patients who were predicted positive
    #         d - the number of patients in the cohort
    # Outputs:
    #         hr_upper - the upper HR that the cohort is powered to detect
    #         hr_lower - the lower HR that the cohort is powered to detect
    zscore_alpha <- qnorm(p=1-alpha, mean=0, sd=1) # Assume 1-tailed
    zscore_power <- qnorm(p=power, mean=0, sd=1)
    numerator <- zscore_alpha + zscore_power
    variance <- var(c(rep(1, pred_prop*10000),
                      rep(0, (1-pred_prop)*10000))) # Variance tends to a limit as n 
    # increases, so we approximate the limit here by multiplying by 10000
    denominator <- sqrt(P * (1 - Rsquared) * variance * d)
    B <- numerator / denominator
    hr <- sort(c(exp(B), 1/exp(B)))
    names(hr) <- c('lower', 'upper')
    hr
}

### PLOT THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(size = 0.5), 
             axis.ticks = element_line(size = 0.5),
             axis.ticks.length = unit(.1, "cm"))

### LOAD DATA
hmf_clinical_data=fread(file.path(INPUT_DIR,"HMF/hmf_prad_clinical_data.txt"))
hmf_list_of_biopsies=fread(file.path(INPUT_DIR,"HMF/list_of_biopsies_hmf.txt")) #the earliest biopsy per patient

hmf_sbs=fread(file.path(INPUT_DIR,"HMF/HMF_Prostate_SBS_Assignment_Solution_Activities.txt"))
hmf_id=fread(file.path(INPUT_DIR,"HMF/HMF_Prostate_ID_Assignment_Solution_Activities.txt"))
hmf_sv=fread(file.path(INPUT_DIR,"HMF/hmf_cSV_sigs.txt"))
hmf_cx=fread(file.path(INPUT_DIR,"HMF/CINSignature_Activities_THRESH95_HMF-Prostate_Sep2025.tsv"))#[,1:10]


### PREPARE DATA
# SBS
colnames(hmf_sbs)[1]="sample"
hmf_sbs=hmf_sbs[hmf_sbs$sample%in%hmf_list_of_biopsies$biopsyID,] #select the earliest biopsy per patient
hmf_sbs$SBS_burden=rowSums(hmf_sbs[,c(2:20,23)])
hmf_sbs=hmf_sbs[hmf_sbs$SBS_burden>=100,] #at least 100 SNVs
hmf_sbs_prop=hmf_sbs[,c(2:20,23)]/rowSums(hmf_sbs[,c(2:20,23)])
hmf_sbs_prop=cbind(hmf_sbs[,c(1,24)],hmf_sbs_prop)

# ID
colnames(hmf_id)[1]="sample"
hmf_id=hmf_id[hmf_id$sample%in%hmf_list_of_biopsies$biopsyID,] #select the earliest biopsy per patient
hmf_id$ID_burden=rowSums(hmf_id[,2:11])
hmf_id=hmf_id[hmf_id$ID_burden>=10,] #at least 10 IDs
hmf_id_prop=hmf_id[,2:11]/rowSums(hmf_id[,2:11])
hmf_id_prop=cbind(hmf_id[,c(1,12)],hmf_id_prop)

# cSV
colnames(hmf_sv)[1]="sample"
hmf_sv=hmf_sv[hmf_sv$sample%in%hmf_list_of_biopsies$biopsyID,] #select the earliest biopsy per patient => 33 samples without cSV calls
hmf_sv$cSV_burden=rowSums(hmf_sv[,2:7])
hmf_sv=hmf_sv[hmf_sv$cSV_burden>=5,] #at least 5 cSV
hmf_sv_prop=hmf_sv[,c(1,9:15)]
colnames(hmf_sv_prop)=gsub("_prop","",colnames(hmf_sv_prop))

# CX
table(hmf_cx$NoCIN) #All are CIN samples with CX signatures


### JOIN ALL DATA
colnames(hmf_clinical_data)[14]="sample"
hmf_data=left_join(hmf_clinical_data,hmf_sbs_prop,by="sample")
hmf_data=left_join(hmf_data,hmf_id_prop,by="sample")
hmf_data=left_join(hmf_data,hmf_sv_prop,by="sample")
hmf_data=left_join(hmf_data,hmf_cx,by="sample")

# Select samples with all signature types
hmf_data_all = hmf_data[!is.na(hmf_data$SBS_burden) & !is.na(hmf_data$ID_burden) & !is.na(hmf_data$cSV_burden) & !is.na(hmf_data$NoCIN),]

# Clinical data => we don't have gleason grade annotations
hmf_data_all=as.data.frame(hmf_data_all)
hmf_data_all$age_group = ifelse(hmf_data_all$age<=55,"<=55",">55")
hmf_data_all$NoCIN = ifelse(hmf_data_all$NoCIN==0,"CIN","NoCIN")
hmf_data_all$NoCIN=factor(hmf_data_all$NoCIN,levels=c("CIN","NoCIN"))
hmf_data_all$TMB=ifelse(hmf_data_all$SBS_burden+hmf_data_all$ID_burden<=median(hmf_data_all$SBS_burden+hmf_data_all$ID_burden,na.rm=T),"Low","High")
hmf_data_all$TMB=factor(hmf_data_all$TMB, levels=c("Low","High"))
hmf_data_all$met_ind=1


################################################################################
#### EXPLORING COVARIATES SAMPLES ##############################################

hmf_data_patient = hmf_data_all[!duplicated(hmf_data_all$patientIdentifier),]

# Gleason scores => NOT POSSIBLE! (NO INFO!)

# Age
dfAge=as.data.frame(table(hmf_data_patient$age_group[!is.na(hmf_data_patient$age_group)]))
dfAge$prop=dfAge$Freq/sum(dfAge$Freq)

p = ggplot(dfAge,aes(x=Var1,y=prop))+
    geom_bar(stat = "identity", position = "stack")+
    geom_text(aes(label=Freq), size = 1.8, vjust = -0.5) +
    labs(title = "HMF - Age of diagnosis", subtitle = "",
         x = "", y = "Frequency of samples") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "right", legend.title = element_blank())
ggsave(paste0(PLOTS_DIR, "/HMF_BarPlot_age_distibution.png"), p, width = 80/25.4, height = 60/25.4, units = "in")


# TMB
dfTMB=as.data.frame(table(hmf_data_patient$TMB[!is.na(hmf_data_patient$TMB)]))
dfTMB$prop=dfTMB$Freq/sum(dfTMB$Freq)

p = ggplot(dfTMB,aes(x=Var1,y=prop))+
    geom_bar(stat = "identity", position = "stack")+
    geom_text(aes(label=Freq), size = 1.8, vjust = -0.5) +
    labs(title = "HMF - TMB groups", subtitle = "",
         x = "", y = "Frequency of samples") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "right", legend.title = element_blank())
ggsave(paste0(PLOTS_DIR, "/HMF_BarPlot_TMB_distibution.png"), p, width = 80/25.4, height = 60/25.4, units = "in")


################################################################################
#### EXPLORING MUTATIONAL PROCESSES IN HMF #####################################

### 1. Explore signature distributions across samples
signatures=c(colnames(hmf_sbs_prop)[3:22],
             colnames(hmf_id_prop)[3:12],
             colnames(hmf_sv_prop)[2:7],
             colnames(hmf_cx)[2:9])

dtExp = as.data.frame(melt(hmf_data_patient[,c("sample",signatures)]))
colnames(dtExp)[2:3]=c("signature", "activity")
dtExp$sigset="CX"
dtExp$sigset[dtExp$signature%in%signatures[1:20]]="SBS"
dtExp$sigset[dtExp$signature%in%signatures[21:30]]="ID"
dtExp$sigset[dtExp$signature%in%signatures[31:36]]="cSV"
dtExp$sigset = factor(as.character(dtExp$sigset), levels = c("SBS","ID","cSV","CX"))


png(file=paste0(PLOTS_DIR, "/HMF_BarPlot_Signature_Activities_CIN.png"), width = 100/25.4, height = 150/25.4, units = "in", res = 200)
p = ggplot(dtExp, aes(x=as.character(sample), y=activity, fill=signature)) +
    facet_wrap(~sigset, ncol = 1)+
    geom_bar(stat = "identity") +
    theme(axis.ticks.x = element_blank()) +
    theme(text = element_text(size=6)) +
    theme(axis.text.x = element_blank()) +
    theme(axis.text.y = element_text(size=5, vjust = 0.5, hjust=1)) + 
    theme(legend.key.size = unit(0.5,"line")) +
    theme(legend.position="right") +
    theme(panel.background = element_blank()) +
    labs(y = "Signature activities", x = "", fill = "") +
    guides(fill = guide_legend(ncol = 2))
print(p)
dev.off()


### 2. Assign dominant mutational processes based on integrated signatures activities
set.seed(1234)
# Cluster definitions
DEFS=readRDS(paste0(INPUT_DIR,"/MutProcesses_IMF_Definitions_PPCG.rds"))

# Sample activities of signatures
EXPS = as.matrix(hmf_data_patient[,signatures])
row.names(EXPS) = hmf_data_patient$sample

# Quantify cluster activities
V = t(EXPS)
row.names(V) = colnames(DEFS)
W = DEFS

# Sanity check signature matrix
if(nrow(W) < ncol(W)) W = t(W)

# Check order of components and fix if necessary
if(!identical(rownames(W), rownames(V))) {
    W = W[match(rownames(V), rownames(W)), ]
}

### YAPSA needs:
## Full matrix V        mutCatalogue        components (rows) by samples (cols)    <= HAVE
## Left matrix W        sigCatalogue        components (rows) by signature (cols)   <= HAVE
## Right matrix H       expCatalogue        signature (rows) by samples (cols)     <= WANT

# in_mutation_catalogue_df => NxM => N - Features, M - Samples => Component by Sample matrix
# in_signatures_df => NxL => N - Features, L - Signatures => Component by Signature matrix
Hraw = as.matrix(LCD(in_mutation_catalogue_df = V, in_signatures_df = W, in_per_sample_cutoff = 0))
H = t(apply(Hraw, 2, function(x) x/sum(x)))

# Max activity
CLUST.ACTS = as.data.frame(cbind(row.names(H),H))
colnames(CLUST.ACTS)[1] = "sample"
CLUST.ACTS[,2:9]=sapply(2:9, function(x) as.numeric(CLUST.ACTS[,x]))
CLUST.ACTS$max.clust <- sapply(1:nrow(H), function(thisSamp) {
    vals <- H[thisSamp, ]
    max   <- names(which.max(vals))
    return(max)
})
saveRDS(CLUST.ACTS,file.path(INPUT_DIR,"HMF/HMF_cluster_maxact_per_biopsy.rds"))


## 3. Taking treatment into account
# We observe that metastatic samples are enriched in clusters that are linked to shorter time-to-mets in the PPCG cohort
# but... is this due to treatment?
# I explore the distribution of therapies previous to metastatis in the cohort to see if there is a cluster that is enriched by a specific treatment
CLUST.ACTS=readRDS(file.path(INPUT_DIR,"HMF/HMF_cluster_maxact_per_biopsy.rds"))
hmf_data_pre = hmf_data_all[hmf_data_all$biopsyState=="Pre",]
hmf_data_pre = hmf_data_pre[hmf_data_pre$patientIdentifier%in%hmf_data_patient$patientIdentifier,]
hmf_data_pre = left_join(hmf_data_pre,CLUST.ACTS,by="sample")
hmf_data_pre$treatment_line_group=hmf_data_pre$treatment_line
hmf_data_pre$treatment_line_group[hmf_data_pre$treatment_line_group>3]="4+"

df = hmf_data_pre%>%group_by(name,max.clust,.drop=F)%>%summarise(n=n())
df2 = hmf_data_pre%>%group_by(name,treatment_line_group,.drop=F)%>%summarise(n=n())
df = df[df$n!=0,]
df$freq = NA
for(clust in unique(df$max.clust)){df$freq[df$max.clust==clust]=df$n[df$max.clust==clust]/sum(df$n[df$max.clust==clust])}

cols=c("IMF1"="skyblue3","IMF2"="pink","IMF3"="green1","IMF4"="purple3",
       "IMF5"="orange","IMF6"="blue3","IMF7"="green4","IMF8"="red2")

# df=df[df$n>1,] #to show only common therapies/combos
p1 = ggplot(df,aes(x=name,y=freq,fill=max.clust))+
    facet_wrap(~max.clust, ncol = 2) +
    geom_bar(stat = "identity")+
    labs(x = "", y = "Frequency of patients treated with the therapy at any treatment line (% per IS)") +
    scale_fill_manual(values=cols) +
    theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 6),
          legend.position = "none")
p2 = ggplot(df,aes(x=name,y=n,fill=max.clust))+
    facet_wrap(~max.clust, ncol = 2) +
    geom_bar(stat = "identity")+
    labs(x = "", y = "Number of patients treated with the therapy at any treatment line") +
    scale_fill_manual(values=cols) +
    theme(axis.text.x = element_text(size = 6, angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 6),
          legend.position = "none")
p = ggarrange(p1,p2,ncol=1)
p = p + theme(panel.background = element_rect(fill = "white",
                                        colour = "white"))
ggsave(paste0(PLOTS_DIR, "/HMF_BarPlot_Clusters_distibution_therapies_allcombos.svg"), p, width = 300/25.4, height = 300/25.4, units = "in")

# There is a huge diversity in the treatments but we don't see a clear enrichment per cluster


################################################################################
#### EXPLORING TREATMENT RESPONSE PER DRUGS OF INTERET ##########################
drugs_groups=list()
drugs_groups[[1]]=c("Cabazitaxel", "Docetaxel")
drugs_groups[[2]]=c("Abiraterone","Enzalutamide","Bicalutamide","Cyproterone","Nilutamide")
drugs_groups[[3]]=c("Goserelin","Leuprorelin")
names(drugs_groups)=c("taxanes","ARPIs","ADTs")

### Compare TTF between taxanes & ARPIs & ADTs ###
idx_tax = which(unlist(lapply(strsplit(hmf_data_pre$name, '/'), FUN=function(x) any(x %in% drugs_groups[[1]])))) #combinations with other drug types
idx_arp = which(unlist(lapply(strsplit(hmf_data_pre$name, '/'), FUN=function(x) any(x %in% drugs_groups[[2]])))) #combinations with other drug types
idx_adt = which(unlist(lapply(strsplit(hmf_data_pre$name, '/'), FUN=function(x) all(x %in% drugs_groups[[3]])))) #no combinations with other drug types

# Tax+ADTs
tax = hmf_data_pre[idx_tax,]
tax = tax[-grep("terone",tax$name),]
tax = tax[-grep("mide",tax$name),]
tax$treatment_group = "Taxanes"
# table(tax$treatment_line)

# ARPIs+ADTs
arp = hmf_data_pre[idx_arp,]
arp = arp[-grep("taxel",arp$name),]
arp$treatment_group = "ARPIs"
# table(arp$treatment_line)

# ADTs
adt = hmf_data_pre[idx_adt,]
adt$treatment_group = "ADTs"

# Join all treatment groups
hmf_data_pre_selected = rbind(tax,rbind(arp,adt))


# KM at 1st line => we see that ADTs works better compared to other treatment groups
# Since there are not comparable TTFs, we are going to try a phase II emulation for ADTs prediction using our biomarkers
cols=c("blue","seagreen3","firebrick3")
km = survfit(Surv(TTF, as.numeric(censoring)) ~ treatment_group, data = hmf_data_pre_selected[hmf_data_pre_selected$treatment_line_group=="1",])
pdf(paste0(PLOTS_DIR, "/HMF_KM_TTF_Taxanes_vs_ARPIs_vs_ADTs_1stline.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = hmf_data_pre_selected[hmf_data_pre_selected$treatment_line_group=="1",], risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*3), break.time.by = 182.625, 
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5), 
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE, 
                 risk.table.y.text = FALSE, xscale = "d_m") + labs(x = "Months",  title = "Taxanes vs ARPIs vs ADTs (1st line)")
print(pKM, newpage = FALSE)
dev.off()

# KM at 2nd line => we see that ADTs are not normally given at this point (only 10 patients)
# No significant differences between taxanes & ARPIs at 2nd line (KM p=0.062)
# Since there are comparable TTFs between taxs & ARPIs, we can do a phase III emulation using our biomarkers
km = survfit(Surv(TTF, as.numeric(censoring)) ~ treatment_group, data = hmf_data_pre_selected[hmf_data_pre_selected$treatment_line_group=="2",])
pdf(paste0(PLOTS_DIR, "/HMF_KM_TTF_Taxanes_vs_ARPIs_vs_ADTs_2ndline.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = hmf_data_pre_selected[hmf_data_pre_selected$treatment_line_group=="2",], risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*3), break.time.by = 182.625, 
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5), 
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE, 
                 risk.table.y.text = FALSE, xscale = "d_m") + labs(x = "Months",  title = "Taxanes vs ARPIs vs ADTs (2nd line)")
print(pKM, newpage = FALSE)
dev.off()

cols=c("seagreen3","firebrick3")
dat=hmf_data_pre_selected[hmf_data_pre_selected$treatment_line_group=="2",]
dat=dat[dat$treatment_group!="ADTs",]
# dat = fread(paste0(INPUT_DIR,"/EXDFig8c_ttf_2ndline_hmf.tsv"))
km = survfit(Surv(TTF, as.numeric(censoring)) ~ treatment_group, data = dat)
pdf(paste0(PLOTS_DIR, "/EXDFig8c_HMF_KM_TTF_Taxanes_vs_ARPIs_2ndline.pdf"), width = 100/25.4, height = 70/25.4) #Supp Figure 43
pKM = ggsurvplot(km, data = dat, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                 xlim = c(0,365.25*3), break.time.by = 182.625, 
                 font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                 ggtheme = theme(axis.line = element_line(size = 0.5), 
                                 axis.ticks = element_line(size = 0.5),
                                 axis.ticks.length = unit(.1, "cm"),
                                 axis.text.x = element_text(size = 6),
                                 axis.text.y = element_text(size = 6)),
                 palette = cols,
                 surv.median.line = "hv", risk.table.y.text.col = TRUE, 
                 risk.table.y.text = FALSE, xscale = "d_m") + labs(x = "Months",  title = "Taxanes vs ARPIs vs ADTs (2nd line)")
print(pKM, newpage = FALSE)
dev.off()



################################################################################
#### EXPLORING TREATMENT RESPONSE BY DOMINANT PROCESS ##########################

df=as.data.frame(table(CLUST.ACTS$max.clust))
df$prop=round(df$Freq/sum(df$Freq),4)
df=df[order(df$Var1),]
write.table(df,paste0(INPUT_DIR,"/HMF/HMF_distribution_IMFs.txt"),quote = F, sep = "\t", col.names = T, row.names = F)


#### PHASE 3 ARPIs response prediction ####
# We first test if we have enough power to perform RCT
# And this is done at 2nd line, when ADTs are not normally given as single-agent
# This is because hormone therapies outperformes at 1st line

hmf_data_pre_p3=hmf_data_pre_selected[hmf_data_pre_selected$treatment_group!="ADTs",]
hmf_data_pre_p3=hmf_data_pre_p3[hmf_data_pre_p3$treatment_line==2,]

# info of 1st line
tax_first_line=tax[tax$treatment_line=="1",c(1,2,4)]
tax_first_line$treatment_group_first_line="Taxanes"
arp_first_line=arp[arp$treatment_line=="1",c(1,2,4)]
arp_first_line$treatment_group_first_line="ARPIs"
adt_first_line=adt[adt$treatment_line=="1",c(1,2,4)]
adt_first_line$treatment_group_first_line="ADTs"
first_line=rbind(tax_first_line,rbind(arp_first_line,adt_first_line))
hmf_data_pre_p3$treatment_group_first_line=NA
for(i in 1:nrow(hmf_data_pre_p3)){
    s=hmf_data_pre_p3$patientIdentifier[i]
    treat=first_line$treatment_group_first_line[first_line$patientIdentifier==s]
    if(length(treat)!=0){
        hmf_data_pre_p3$treatment_group_first_line[i]=treat
    }
    if(length(treat)==0){
        treat=hmf_data_pre$name[hmf_data_pre$patientIdentifier==s & hmf_data_pre$treatment_line==1]
        if(treat=="Dendritic cell therapy (DCVAC)" | treat=="Radium-223"){treat="No-Hormone"}else{treat="Hormone"} #these are other therapies/drug types less common
        hmf_data_pre_p3$treatment_group_first_line[i]=treat
    }
}


#### Power calculations ####
# Samples are classified as positive based on the median value in samples with >0 activity
dfPowerPos=c()
for(i in unique(hmf_data_pre_p3$max.clust)){
    vals = hmf_data_pre_p3[,i]
    idx = which(vals>median(vals[vals>0]))
    dat = hmf_data_pre_p3[idx,]
    
    dat_exp = dat[dat$treatment_group=="ARPIs",]
    dat_ctr = dat[dat$treatment_group=="Taxanes",]
    
    res_powered_hr <- power_calc_inv(P=mean(dat_exp$censoring), Rsquared=0.05, pred_prop=nrow(dat_exp)/(nrow(dat_exp)+nrow(dat_ctr)), d=(nrow(dat_exp)+nrow(dat_ctr)))[1]
    required_size <- ceiling(power_calc(P=mean(dat_exp$censoring), Rsquared=0.05, pred_prop=nrow(dat_exp)/(nrow(dat_exp)+nrow(dat_ctr)), hr=1/5))
    out=c(i,"Tax/ARPIs",nrow(dat_exp),nrow(dat_ctr),res_powered_hr,required_size)
    dfPowerPos=rbind(dfPowerPos,out)
}
dfPowerPos=as.data.frame(dfPowerPos)  
colnames(dfPowerPos)=c("cluster","drug","n_pos_arp","n_pos_tax","hr_powered_pos","required_n_pos")
dfPowerPos[,3:6]=sapply(3:6, function(x)as.numeric(dfPowerPos[,x]))
dfPowerPos$powered_pos=(dfPowerPos$n_pos_arp>=dfPowerPos$required_n_pos | dfPowerPos$n_pos_tax>=dfPowerPos$required_n_pos)
    
dfPowerNeg=c()
for(i in unique(hmf_data_pre_p3$max.clust)){
    vals = hmf_data_pre_p3[,i]
    idx = which(vals<median(vals[vals>0]))
    dat = hmf_data_pre_p3[idx,]
    
    dat_exp = dat[dat$treatment_group=="ARPIs",]
    dat_ctr = dat[dat$treatment_group=="Taxanes",]
    
    res_powered_hr <- power_calc_inv(P=mean(dat_exp$censoring), Rsquared=0.05, pred_prop=nrow(dat_exp)/(nrow(dat_exp)+nrow(dat_ctr)), d=(nrow(dat_exp)+nrow(dat_ctr)))[2]
    required_size <- ceiling(power_calc(P=mean(dat_exp$censoring), Rsquared=0.05, pred_prop=nrow(dat_exp)/(nrow(dat_exp)+nrow(dat_ctr)), hr=5))
    out=c(i,"Tax/ARPIs",nrow(dat_exp),nrow(dat_ctr),res_powered_hr,required_size)
    dfPowerNeg=rbind(dfPowerNeg,out)
}
dfPowerNeg=as.data.frame(dfPowerNeg)  
colnames(dfPowerNeg)=c("cluster","drug","n_neg_arp","n_neg_tax","hr_powered_neg","required_n_neg")
dfPowerNeg[,3:6]=sapply(3:6, function(x)as.numeric(dfPowerNeg[,x]))
dfPowerNeg$powered_neg=(dfPowerNeg$n_neg_arp>=dfPowerNeg$required_n_neg | dfPowerNeg$n_neg_tax>=dfPowerNeg$required_n_neg)
dfPower_p3=left_join(dfPowerPos,dfPowerNeg,by=c("cluster","drug"))
dfPower_p3$RCT=dfPower_p3$powered_neg==T&dfPower_p3$powered_pos==T
write.table(dfPower_p3,paste0(OUTPUT_DIR,"/SuppTable4_power_calculations_phase3_HMF.txt"),quote=F,sep="\t",col.names=T)


#### Phase III ####

## Positive arm => Yes IMF labels
clusters = unique(dfPower_p3$cluster)
dfPos_p3=c()
for (i in clusters){
    vals = hmf_data_pre_p3[,i]
    idx = which(vals>median(vals[vals>0]))
    dat = hmf_data_pre_p3[idx,]
    
    ## Experimental arm
    dat_exp = dat[dat$treatment_group=="Taxanes",]
    
    ## Control arm
    dat_ctr = dat[dat$treatment_group=="ARPIs",]
    
    if(nrow(dat_exp)>10 | nrow(dat_ctr)>10){
        ## Join data
        dat_p3=rbind(dat_exp,dat_ctr)
        dat_p3$treatment_group=factor(dat_p3$treatment_group,levels = c("Taxanes","ARPIs")) #we want to predict sensitivity to ARPIs
        
        # dat_p3 = fread(paste0(INPUT_DIR,"/Fig5d_imf6_ttf_hmf.tsv"))
        # KM
        cols=c("firebrick3","seagreen3")
        km = survfit(Surv(TTF, as.numeric(censoring)) ~ treatment_group, data = dat_p3)
        pdf(paste0(PLOTS_DIR, "/HMF_KM_TTF_Phase3_positive_",i,".pdf"), width = 100/25.4, height = 70/25.4)
        pKM = ggsurvplot(km, data = dat_p3, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                         xlim = c(0,365.25*3), break.time.by = 182.625, 
                         font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                         ggtheme = theme(axis.line = element_line(size = 0.5), 
                                         axis.ticks = element_line(size = 0.5),
                                         axis.ticks.length = unit(.1, "cm"),
                                         axis.text.x = element_text(size = 6),
                                         axis.text.y = element_text(size = 6)),
                         palette = cols,
                         surv.median.line = "hv", risk.table.y.text.col = TRUE, 
                         risk.table.y.text = FALSE, xscale = "d_m") + labs(x = "Months",  title = paste0(i,": Tax vs ARPIs 2nd line")) 
        print(pKM, newpage = FALSE)
        dev.off()
        
        # Cox model
        cox = coxph(Surv(TTF, as.numeric(censoring)) ~ treatment_group + strata(treatment_group_first_line), data=dat_p3)
        upper_hr <- summary(cox)$conf.int[1, 4]
        lower_hr <- summary(cox)$conf.int[1, 3]
        hr <- summary(cox)$coefficients[1, 2]
        pval <- summary(cox)$coefficients[1, 5]
        
        # Output
        out <- c("Tax/ARPIs","positive",i,
                 length(dat_p3$treatment_group[dat_p3$treatment_group=="Taxanes"]),
                 length(dat_p3$treatment_group[dat_p3$treatment_group=="ARPIs"]), 
                 hr,lower_hr,upper_hr,pval)
        dfPos_p3 <- rbind(dfPos_p3,out)
    }
}
dfPos_p3=as.data.frame(dfPos_p3)
colnames(dfPos_p3)=c("drug","group","cluster","N_tax","N_arp","HR","HR_low","HR_up","pval")
dfPos_p3[,4:9]=sapply(4:9,function(x)as.numeric(dfPos_p3[,x]))   

# IMF6 show predictive capacity for ARPIs response
# No significant associations for the other powered IMFs
# However, IMF5 show the opposite direction with taxane-treated patients having longer median survivial time
# Can no-IMF5 predict then taxane resistance?


## Negative arm => No IMF label
# Given that IMF6 is associated with ARPIs sensitivity, we remove IMF6 from the negative arm
# This is to not inflate the signal

clusters = unique(dfPos_p3$cluster)
dfNeg_p3=c()
for (i in clusters){
    vals = hmf_data_pre_p3[,i]
    idx = which(vals<median(vals[vals>0]))
    dat = hmf_data_pre_p3[idx,]
    if(i!="IMF6"){dat = dat[dat$max.clust!="IMF6",]} #because it's associated with ARPIs response
    
    ## Experimental arm
    dat_exp = dat[dat$treatment_group=="Taxanes",]
    
    ## Control arm
    dat_ctr = dat[dat$treatment_group=="ARPIs",]
    
    if(nrow(dat_exp)>10 | nrow(dat_ctr)>10){

        ## Join data
        dat_p3=rbind(dat_exp,dat_ctr)
        dat_p3$treatment_group=factor(dat_p3$treatment_group,levels = c("Taxanes","ARPIs")) #for having same colors
        # dat_p3 = fread(paste0(INPUT_DIR,"/Fig5d_other_ttf_hmf.tsv"))
        
        # KM
        cols=c("firebrick3","seagreen3")
        km = survfit(Surv(TTF, as.numeric(censoring)) ~ treatment_group, data = dat_p3)
        pdf(paste0(PLOTS_DIR, "/HMF_KM_TTF_Phase3_negative_",i,".pdf"), width = 100/25.4, height = 70/25.4)
        pKM = ggsurvplot(km, data = dat_p3, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
                         xlim = c(0,365.25*3), break.time.by = 182.625, 
                         font.tickslab = c(5), fontsize = 2.5, size = 0.5, pval.size = 2.5,
                         ggtheme = theme(axis.line = element_line(size = 0.5), 
                                         axis.ticks = element_line(size = 0.5),
                                         axis.ticks.length = unit(.1, "cm"),
                                         axis.text.x = element_text(size = 6),
                                         axis.text.y = element_text(size = 6)),
                         palette = cols,
                         surv.median.line = "hv", risk.table.y.text.col = TRUE, 
                         risk.table.y.text = FALSE, xscale = "d_m") + labs(x = "Months",  title = paste0(i,": Tax vs ARPIs 2nd line")) 
        print(pKM, newpage = FALSE)
        dev.off()
        
        # Cox model
        dat_p3$treatment_group=factor(dat_p3$treatment_group,levels = c("ARPIs","Taxanes")) #we want to predict sensitivity
        cox = coxph(Surv(TTF, as.numeric(censoring)) ~ treatment_group + strata(treatment_group_first_line), data=dat_p3)
        upper_hr <- summary(cox)$conf.int[1, 4]
        lower_hr <- summary(cox)$conf.int[1, 3]
        hr <- summary(cox)$coefficients[1, 2]
        pval <- summary(cox)$coefficients[1, 5]
        
        # Output
        out <- c("Tax/ARPIs","negative",i,
                 length(dat_p3$treatment_group[dat_p3$treatment_group=="Taxanes"]),
                 length(dat_p3$treatment_group[dat_p3$treatment_group=="ARPIs"]), 
                 hr,lower_hr,upper_hr,pval)
        dfNeg_p3 <- rbind(dfNeg_p3,out)
    }
}
dfNeg_p3=as.data.frame(dfNeg_p3)
colnames(dfNeg_p3)=c("drug","group","cluster","N_tax","N_arp","HR","HR_low","HR_up","pval")
dfNeg_p3[,4:9]=sapply(4:9,function(x)as.numeric(dfNeg_p3[,x])) 

## Save
dfPhase3 = rbind(dfPos_p3,dfNeg_p3)
write.table(dfPhase3,paste0(OUTPUT_DIR,"/SuppTable5_phase3_ARPIs_vs_Taxanes_HMF.txt"),quote=F,sep="\t",col.names=T, row.names = F)



#### SPOP mutations ####
MUTS = fread(paste0(INPUT_DIR,"/HMF/hmf_sampleGeneMatrix_binary.csv"))

# Is SPOP predictive of ARPIs?
MUTS = MUTS[MUTS$Gene=="SPOP",]
colnames(MUTS)[1]="sample"
MUTS=left_join(MUTS,hmf_clinical_data[,c(1,14)],by="sample")
MUTS$HIT=ifelse(MUTS$sv_event=="{'GAIN': 1}"| MUTS$cn_impact=="{'AMP': 1}","YES","NO")
MUTS=MUTS[!duplicated(MUTS$patientIdentifier),]
dat=left_join(hmf_data_pre_p3,MUTS[,c(38,39)],by="patientIdentifier")

#Yes SPOP label
dfPower_spop_pos=c()
dat = hmf_data_pre[hmf_data_pre$HIT=="YES",] #7 with alterations in SPOP => not explain the IMF6 prediction capacity
