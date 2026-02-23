################################################################################
# Validate clinical associations using data from TCGA prostate cancers
# 
# Genomic data:
#   - CX signatures (from SNP-6 copy number profiles)
#   - cSV signatures (from SV calls and copy number profiles)
#   - SBS and ID signatures (from consensus calls)
#
# Clinical data:
#   - Extracted from XLMs in previous script!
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

### PLOT THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(size = 0.5), 
             axis.ticks = element_line(size = 0.5),
             axis.ticks.length = unit(.1, "cm"))

### LOAD DATA
tcga_clinical_data=fread(file.path(INPUT_DIR,"TCGA/tcga_prad_wgs_clinical_data.txt"))

tcga_sbs=fread(file.path(INPUT_DIR,"TCGA/TCGA_PRAD_SBS_Assignment_Solution_Activities_consensus.txt"))
tcga_id=fread(file.path(INPUT_DIR,"TCGA/TCGA_PRAD_ID_Assignment_Solution_Activities_consensus.txt"))
tcga_sv=fread(file.path(INPUT_DIR,"TCGA/tcga_cSV_sigs.txt"))
tcga_cx=fread(file.path(INPUT_DIR,"TCGA/CINSignature_Activities_THRESH95_TCGA-PRAD-WGS_Jun2025.tsv"))[,1:10]


### PREPARE DATA
# SBS
colnames(tcga_sbs)[1]="sample"
tcga_sbs$sample=substr(tcga_sbs$sample,1,12)
tcga_sbs$SBS_burden=rowSums(tcga_sbs[,c(2:20,23)])
tcga_sbs=tcga_sbs[tcga_sbs$SBS_burden>=100,] #at least 100 SNVs
tcga_sbs_prop=tcga_sbs[,c(2:20,23)]/rowSums(tcga_sbs[,c(2:20,23)])
tcga_sbs_prop=cbind(tcga_sbs[,c(1,24)],tcga_sbs_prop)
tcga_sbs_prop=tcga_sbs_prop[!duplicated(tcga_sbs_prop$sample),] 

# ID
colnames(tcga_id)[1]="sample"
tcga_id$sample=substr(tcga_id$sample,1,12)
tcga_id$ID_burden=rowSums(tcga_id[,2:11])
tcga_id=tcga_id[tcga_id$ID_burden>=10,] #at least 10 IDs
tcga_id_prop=tcga_id[,2:11]/rowSums(tcga_id[,2:11])
tcga_id_prop=cbind(tcga_id[,c(1,12)],tcga_id_prop)
tcga_id_prop=tcga_id_prop[!duplicated(tcga_id_prop$sample),] 

# cSV
colnames(tcga_sv)[1]="sample"
tcga_sv$sample=substr(tcga_sv$sample,1,12)
tcga_sv$cSV_burden=rowSums(tcga_sv[,2:7])
tcga_sv=tcga_sv[tcga_sv$cSV_burden>=5,] #at least 5 cSV
tcga_sv_prop=tcga_sv[,c(1,9:15)]
tcga_sv_prop=tcga_sv_prop[!duplicated(tcga_sv_prop$sample),] 
colnames(tcga_sv_prop)=gsub("_prop","",colnames(tcga_sv_prop))

# CX
table(tcga_cx$NoCIN) #89 NoCIN (reference) & 259 CIN samples



### JOIN ALL DATA
colnames(tcga_clinical_data)[1]="sample"
tcga_data=left_join(tcga_clinical_data,tcga_sbs_prop,by="sample")
tcga_data=left_join(tcga_data,tcga_id_prop,by="sample")
tcga_data=left_join(tcga_data,tcga_sv_prop,by="sample")
tcga_data=left_join(tcga_data,tcga_cx,by="sample")

# Select samples with all signature types
tcga_data_all = tcga_data[!is.na(tcga_data$SBS_burden) & !is.na(tcga_data$ID_burden) & !is.na(tcga_data$cSV_burden) & !is.na(tcga_data$NoCIN),]
table(tcga_data_all$NoCIN) #233 with CIN (clusters can be assigned) & 68 without CIN (reference with better prognosis)

# Clinical data
tcga_data_all=as.data.frame(tcga_data_all)
tcga_data_all$age_group = ifelse(tcga_data_all$age<=55,"<=55",">55")
tcga_data_all$NoCIN = ifelse(tcga_data_all$NoCIN==0,"CIN","NoCIN")
tcga_data_all$NoCIN=factor(tcga_data_all$NoCIN,levels=c("CIN","NoCIN"))
tcga_data_all$TMB=ifelse(tcga_data_all$SBS_burden+tcga_data_all$ID_burden<=median(tcga_data_all$SBS_burden+tcga_data_all$ID_burden,na.rm=T),"Low","High")
tcga_data_all$TMB=factor(tcga_data_all$TMB, levels=c("Low","High"))
tcga_data_all$gleason_grade=ifelse(tcga_data_all$gleason_score<8,"GG1/GG2","GG3/GG4/GG5")
tcga_data_all$gleason_grade=factor(tcga_data_all$gleason_grade, levels=c("GG1/GG2","GG3/GG4/GG5"))


################################################################################
#### EXPLORING CIN VS NO-CIN SAMPLES ###########################################

# Gleason scores
dfGG=as.data.frame(table(tcga_data_all$gleason_score[!is.na(tcga_data_all$gleason_score)],tcga_data_all$NoCIN[!is.na(tcga_data_all$gleason_score)]))
pvalGG=fisher.test(tcga_data_all$gleason_score[!is.na(tcga_data_all$gleason_score)],tcga_data_all$NoCIN[!is.na(tcga_data_all$gleason_score)])$p.value

p = ggplot(dfGG,aes(x=Var1,y=Freq,fill=Var2))+
    # facet_wrap(~Var2, ncol=2) +
    geom_bar(stat = "identity", position = "stack")+
    geom_text(aes(label=Freq), size = 1.8, vjust = -0.5) +
    labs(title = "TCGA - Gleason scores", subtitle = paste0("Fisher's test p-value=",signif(pvalGG,digits = 2)),
         x = "", y = "Number of samples") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "right", legend.title = element_blank())
ggsave(paste0(PLOTS_DIR, "/TCGA_BarPlot_gleason_distibution_CIN_vs_NoCIN.png"), p, width = 80/25.4, height = 60/25.4, units = "in")


# Age
dfAge=as.data.frame(table(tcga_data_all$age_group[!is.na(tcga_data_all$age_group)],tcga_data_all$NoCIN[!is.na(tcga_data_all$age_group)]))
pvalAge=fisher.test(tcga_data_all$age_group[!is.na(tcga_data_all$age_group)],tcga_data_all$NoCIN[!is.na(tcga_data_all$age_group)])$p.value

p = ggplot(dfAge,aes(x=Var1,y=Freq,fill=Var2))+
    # facet_wrap(~Var2, ncol=2) +
    geom_bar(stat = "identity", position = "stack")+
    geom_text(aes(label=Freq), size = 1.8, vjust = -0.5) +
    labs(title = "TCGA - Age of diagnosis", subtitle = paste0("Fisher's test p-value=",signif(pvalAge,digits = 2)),
         x = "", y = "Number of samples") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "right", legend.title = element_blank())
ggsave(paste0(PLOTS_DIR, "/TCGA_BarPlot_age_distibution_CIN_vs_NoCIN.png"), p, width = 80/25.4, height = 60/25.4, units = "in")


# TMB
dfTMB=as.data.frame(table(tcga_data_all$TMB[!is.na(tcga_data_all$TMB)],tcga_data_all$NoCIN[!is.na(tcga_data_all$TMB)]))
pvalTMB=fisher.test(tcga_data_all$TMB[!is.na(tcga_data_all$TMB)],tcga_data_all$NoCIN[!is.na(tcga_data_all$TMB)])$p.value

p = ggplot(dfTMB,aes(x=Var1,y=Freq,fill=Var2))+
    # facet_wrap(~Var2, ncol=2) +
    geom_bar(stat = "identity", position = "stack")+
    geom_text(aes(label=Freq), size = 1.8, vjust = -0.5) +
    labs(title = "TCGA - TMB groups", subtitle = paste0("Fisher's test p-value=",signif(pvalTMB,digits = 2)),
         x = "", y = "Number of samples") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "right", legend.title = element_blank())
ggsave(paste0(PLOTS_DIR, "/TCGA_BarPlot_TMB_distibution_CIN_vs_NoCIN.png"), p, width = 80/25.4, height = 60/25.4, units = "in")


# BCR
p = ggplot(tcga_data_all,aes(x=NoCIN,y=days_to_bcr))+
    geom_boxplot(outlier.shape = NA, color="grey30")+
    geom_point(aes(fill=as.character(censoring)), pch = 21, position = position_jitter(0.2), alpha = 0.8) +
    ggpubr::stat_compare_means(size=2) +
    labs(title = "TCGA - BCR", subtitle = "Coloured by censoring",
         x = "", y = "Days to BCR") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "right", legend.title = element_blank())
ggsave(paste0(OUTPUT_DIR, "/TCGA_BarPlot_BCR_distibution_CIN_vs_NoCIN.png"), p, width = 80/25.4, height = 60/25.4, units = "in")


# Survival analysis CIN vs noCIN
# tcga_data_all = fread(paste0(INPUT_DIR,"/EXDFig8b_bcr_cin_tcga.tsv"))

# KM
cols=c("firebrick3","seagreen3")
km = survfit(Surv(days_to_bcr, as.numeric(censoring)) ~ NoCIN, data = tcga_data_all)
pdf(file.path(PLOTS_DIR, "EXDFig8b_TCGA_KM_BCR_dCIN.pdf"), width = 100/25.4, height = 70/25.4)
pKM = ggsurvplot(km, data = tcga_data_all, risk.table = TRUE, pval = TRUE, conf.int = FALSE,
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
cox = coxph(Surv(days_to_bcr, as.numeric(censoring)) ~ NoCIN + gleason_grade + TMB, data=tcga_data_all)
cox.zph(cox) #ok! => but if adding more covariates, it's not!
summary(cox)
# p=0.0752       
# HR=0.3911[0.139-1.1]

pdf(file.path(PLOTS_DIR, "EXDFig8b_TCGA_Cox_BCR_dCIN.pdf"), width = 70/25.4, height = 60/25.4)
pCM=ggforest_mod(cox, data = tcga_data_all, main = "Hazard ratio", fontsize = 0.6)
ggpar(pCM, font.tickslab = c(1), font.main = c(4))
dev.off()


##### END OF SCRIPT!! ##########################################################


