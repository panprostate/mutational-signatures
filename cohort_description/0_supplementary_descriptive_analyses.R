################################################################################
## This script documents the distribution of CIN signatures for the PPCG cohort,
## the REMARK diagram, and the purity distributions per cluster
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

SigsPalette <- c(CX1="#1B9E77",CX2="#D95F02",CX3="#7570B3",CX4="#E7298A",CX5="#66A61E",
                 CX7="#A6761D",CX8="#666666",CX11="#4DAF4A",NoCIN="gray90")

### LOAD FILES
PPCG.TABLE = read.table(file.path(INPUT_DIR,"ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T) #raw data not available (data access required)

### Select only those samples to be included in the paper
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961


##### CX SIGNATURES DISTRIBUTION ###############################################
### Barplot with CIN signature distribution
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden),] #960
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$nCNAs),] #900 samples with copy number profile => starting point for all downstream analyses
PPCG.TABLE$WGS_AssayID[rowSums(PPCG.TABLE[,c(164:182,185)])==0] #one sample that all SNVs are assigned to SBS52 & SBS54! Exclude this!

no.cin=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==1]
no.cin=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%no.cin,] #321
cin=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0]
cin=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin,] #578

## Distribution by country
dfCountry=cin[,c(4,27:34)]
colnames(dfCountry)=sub("_prop","",colnames(dfCountry))
dfCountry=reshape2::melt(dfCountry)
colnames(dfCountry)=c("country","signature","activity")

# dfCountry=fread(paste0(INPUT_DIR,"/EXDFig2_bottom_CINsigs_country.tsv"))
p1 = ggplot(dfCountry,aes(x=signature,y=activity))+
    geom_boxplot(outlier.shape = NA, color="grey30")+
    facet_wrap(~country, scales = "free_y") +
    geom_point(aes(fill=signature), pch = 21, col = "black", position = position_jitter(0.1), alpha = 0.8) +
    # ggpubr::stat_compare_means(size=2)+
    labs(x = "", y = "Signature activities") +
    theme(axis.text.x = element_text(hjust = 0.5, vjust = 1, size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "none") + 
    scale_fill_manual(values=SigsPalette) # + coord_capped_cart(bottom = "both", left = "both")


cin=cin[!is.na(cin$nCNAs),] #901 samples with copy number profile
cin=cin[order(cin$nCNAs, decreasing = T),]
cin$WGS_AssayID=factor(cin$WGS_AssayID, levels = cin$WGS_AssayID)

dtExp = as.data.frame(melt(cin[,c(3,26:34)]))
colnames(dtExp)=c("sample", "signature", "activity")
dtExp$sample = factor(dtExp$sample, levels = cin$WGS_AssayID)
dtExp$signature = sub("_prop","",dtExp$signature)
dtExp$signature = factor(as.character(dtExp$signature), levels = names(SigsPalette))

# dtExp=fread(paste0(INPUT_DIR,"/EXDFig2_top_CINsigs_cohort.tsv"))
p2 = ggplot(dtExp, aes(x=sample, y=activity, fill=signature)) + ggrastr::rasterise(geom_tile(), dpi = 600) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values=SigsPalette) +
    theme(axis.ticks.x = element_blank()) +
    theme(text = element_text(size=6)) +
    theme(axis.text.x = element_blank()) +
    theme(axis.text.y = element_text(size=5, vjust = 0.5, hjust=1)) + 
    theme(legend.key.size = unit(0.5,"line")) +
    theme(legend.position="right") +
    theme(panel.background = element_blank()) +
    labs(y = "Signature activities", x = "", fill = "CX signature") +
    guides(fill = guide_legend(ncol = 1))

p=ggpubr::ggarrange(p2,p1,ncol=1,nrow=2,heights = c(1, 1.5))
ggsave(paste0(PLOTS_DIR, "/EXDFig2_CINSignatures_ASCAT2020_quantification.png"), p, width = 150, height = 150, units = "mm")


#### REMARK DIAGRAM ############################################################
PPCG.TABLE.ALL=read.table(file=paste0(INPUT_DIR,"/ppcg_mutational_feature_chart_current.tsv"), header = T, sep = "\t")

### 1) Select only those samples to be included in the paper
PPCG.TABLE = PPCG.TABLE.ALL[PPCG.TABLE.ALL$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE.ALL$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961

### 2) Select only those samples that have SBS signatures & >100 SNVs & not all SNVs are assigned to SBS52 and SBS54
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$SBS1) & PPCG.TABLE$SBS_burden>=100,] #960 samples
rm=PPCG.TABLE$WGS_AssayID[rowSums(PPCG.TABLE[,c(164:182,185)])==0] #one sample that all SNVs are assigned to SBS52 & SBS54! Exclude this!
PPCG.TABLE = PPCG.TABLE[!PPCG.TABLE$WGS_AssayID%in%rm,] #959 samples

### 3) Select those with available copy number profile
PPCG.TABLE=PPCG.TABLE[!is.na(PPCG.TABLE$nCNAs),] #899 samples with copy number profile

### 4) Split samples as CIN vs non-CIN
## CIN samples
cin=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0]
cin=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%cin,] #578

# with ID calls & signatures
nrow(cin[is.na(cin$ID_burden),]) #5 without ID calls => 573 with ID calls & all of them have ID signatures
cin.id=cin$WGS_AssayID[cin$ID_burden>=10 & !is.na(cin$ID_burden)] #560 with >=10 IDs 
cin.id=cin[cin$WGS_AssayID%in%cin.id,] #560

# with ID + SV & signatures
nrow(cin.id[is.na(cin.id$sv_count),]) #14 without SV calls
nrow(cin.id[cin.id$sv_count<5 & !is.na(cin.id$sv_count),]) #6 with <5 SV
nrow(cin.id[cin.id$sv_count>=5 & !is.na(cin.id$sv_count) & is.na(cin.id$no_cSV_sig_prop),]) #19 with >=5 SVs but not cSV signatures
cin.id.sv=cin.id$WGS_AssayID[cin.id$no_cSV_sig_prop==0 & !is.na(cin.id$no_cSV_sig_prop)] #521 with >5 SVs & signatures
cin.id.sv=cin.id[cin.id$WGS_AssayID%in%cin.id.sv,] #521

# without ID + SV & signatures
cin.noid=cin$WGS_AssayID[cin$ID_burden<10 & !is.na(cin$ID_burden)] #13 samples with <10 IDs
cin.noid=cin[cin$WGS_AssayID%in%cin.noid,] #13
nrow(cin.noid[is.na(cin.noid$sv_count),]) #1 without SV calls
nrow(cin.noid[cin.noid$sv_count<5 & !is.na(cin.noid$sv_count),]) #2 with <5 SV
nrow(cin.noid[cin.noid$sv_count>=5 & !is.na(cin.noid$sv_count) & is.na(cin.noid$no_cSV_sig_prop),]) #0 with >=5 SVs but not cSV signatures
length(cin.noid$WGS_AssayID[cin.noid$no_cSV_sig_prop==0 & !is.na(cin.noid$no_cSV_sig_prop)]) #10 with >5 SVs & signatures


## No CIN samples
no.cin=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==1]
no.cin=PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%no.cin,] #321

# with ID calls & signatures
nrow(no.cin[is.na(no.cin$ID_burden),]) #16 without ID calls
no.cin.id=no.cin$WGS_AssayID[no.cin$ID_burden>=10 & !is.na(no.cin$ID_burden)] #244 with >=10 IDs & 62 with <10 IDs
no.cin.id=no.cin[no.cin$WGS_AssayID%in%no.cin.id,] #244

# with ID + SV & signatures
nrow(no.cin.id[is.na(no.cin.id$sv_count),]) #4 without SV calls
nrow(no.cin.id[no.cin.id$sv_count<5 & !is.na(no.cin.id$sv_count),]) #21 with <5 SV
nrow(no.cin.id[no.cin.id$sv_count>=5 & !is.na(no.cin.id$sv_count) & is.na(no.cin.id$no_cSV_sig_prop),]) #7 with >=5 SVs but not cSV signatures
no.cin.id.sv=no.cin.id$WGS_AssayID[no.cin.id$no_cSV_sig_prop==0 & !is.na(no.cin.id$no_cSV_sig_prop)] #212 with >5 SVs & signatures
no.cin.id.sv=no.cin.id[no.cin.id$WGS_AssayID%in%no.cin.id.sv,] #212

# without ID + SV & signatures
no.cin.noid=no.cin$WGS_AssayID[no.cin$ID_burden<10 & !is.na(no.cin$ID_burden)] #61 samples with <10 IDs
no.cin.noid=no.cin[no.cin$WGS_AssayID%in%no.cin.noid,] #61
nrow(no.cin.noid[is.na(no.cin.noid$sv_count),]) #20 without SV calls
nrow(no.cin.noid[no.cin.noid$sv_count<5 & !is.na(no.cin.noid$sv_count),]) #18 with <5 SV
nrow(no.cin.noid[no.cin.noid$sv_count>=5 & !is.na(no.cin.noid$sv_count) & is.na(no.cin.noid$no_cSV_sig_prop),]) #1 with >=5 SVs but not cSV signatures
length(no.cin.noid$WGS_AssayID[no.cin.noid$no_cSV_sig_prop==0 & !is.na(no.cin.noid$no_cSV_sig_prop)]) #22 with >5 SVs & signatures


##### PURITY VS CLUSTERS #######################################################
PPCG.TABLE.ALL=read.table(file=paste0(INPUT_DIR,"/ppcg_mutational_feature_chart_current.tsv"), header = T, sep = "\t")
PPCG.TABLE = PPCG.TABLE.ALL[PPCG.TABLE.ALL$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE.ALL$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$SBS1) & PPCG.TABLE$SBS_burden>=100,] #960
PPCG.TABLE=PPCG.TABLE[!is.na(PPCG.TABLE$nCNAs),] #900 samples with copy number profile

CLUST.ACTS = readRDS(file = paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds")) #you need to run 1st the imf_definitions_activities/01_cluster_imf_quantification.R script
PURITIES=read.table(file=paste0(INPUT_DIR,"/Cellularity_Ploidy_Estimates_03_May_2023.csv"), header = T, sep = ",")
colnames(PURITIES)[1]="WGS_AssayID"

dfPurities=left_join(PPCG.TABLE[,c(3,26,199)],PURITIES,by="WGS_AssayID")
dfPurities=left_join(dfPurities,CLUST.ACTS[,c(1,10)],by="WGS_AssayID")
dfPurities$groups=ifelse(!is.na(dfPurities$max.clust),"IMF",
                         ifelse(dfPurities$nonCIN.cluster_id!="","IMF-NoCIN",
                                ifelse(dfPurities$NoCIN_prop==0,"NoIMF","NoCluster-NoCIN")))

dfPurities=reshape2::melt(dfPurities[,c(1,4,7)])
dfPurities$groups=factor(dfPurities$groups,levels=c("IMF","IMF-NoCIN",
                                                    "NoIMF","NoCluster-NoCIN"))

p = ggplot(dfPurities,aes(x=groups,y=value))+
    geom_boxplot(outlier.shape = NA, color="grey30")+
    geom_hline(yintercept = 0.20, color= "red", size = 0.6, linetype="dashed") +
    geom_point(pch = 21, col = "black", position = position_jitter(0.2), alpha = 0.8) +
    labs(x = "", y = "Sample purity") +
    theme(axis.text.x = element_text(size = 5),
          axis.text.y = element_text(size = 5),
          legend.position = "none")
ggsave(paste0(PLOTS_DIR, "/SuppFig21_Purities_Clusters_CIN.svg"), p, width = 100, height = 60, units = "mm")


#### ANCESTRY VS CLUSTERS #######################################################
PPCG.TABLE.ALL=read.table(file=paste0(INPUT_DIR,"/ppcg_mutational_feature_chart_current.tsv"), header = T, sep = "\t")
PPCG.TABLE = PPCG.TABLE.ALL[PPCG.TABLE.ALL$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE.ALL$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$SBS1) & PPCG.TABLE$SBS_burden>=100,] #960
PPCG.TABLE=PPCG.TABLE[!is.na(PPCG.TABLE$nCNAs),] #900 samples with copy number profile

# Add patient info in CLUS.ACTS
CLUST.ACTS$PPCG_Donor_ID=substr(CLUST.ACTS$WGS_AssayID,1,8)

# ANCESTRY
PPCG.ANCESTRY = fread(file=paste0(INPUT_DIR,"/Germline_variants/Metadata/ppcg.germline.v1.ancestry.annot.tsv"), header = T, sep = "\t")

# ANCESTRY
PPCG.ANCESTRY = fread(file=paste0(INPUT_DIR,"/Germline_variants/Metadata/ppcg.germline.v1.ancestry.annot.tsv"), header = T, sep = "\t")

# Dominant process
dfAncestry=left_join(CLUST.ACTS[,10:11],PPCG.ANCESTRY[,c(4:5)],by="PPCG_Donor_ID")

# Plot distributions
dfAncestry=dfAncestry[dfAncestry$pop!="" & !is.na(dfAncestry$pop),]
dfAncestry$pop=as.factor(dfAncestry$pop)
dtAncestry$max.clust=factor(dtAncestry$max.clust, levels = c(paste0("IMF",1:8)))
df=as.data.frame(table(dtAncestry$pop,dtAncestry$max.clust))

df$freq=NA
df$freq[df$Var1=="AFR"]=df$Freq[df$Var1=="AFR"]/sum(df$Freq[df$Var1=="AFR"])
df$freq[df$Var1=="EUR"]=df$Freq[df$Var1=="EUR"]/sum(df$Freq[df$Var1=="EUR"])
df$freq[df$Var1=="AMR"]=df$Freq[df$Var1=="AMR"]/sum(df$Freq[df$Var1=="AMR"])
df$freq[df$Var1=="EAS"]=df$Freq[df$Var1=="EAS"]/sum(df$Freq[df$Var1=="EAS"])
df$freq[df$Var1=="SAS"]=df$Freq[df$Var1=="SAS"]/sum(df$Freq[df$Var1=="SAS"])

df=df[df$Var1%in%c("AFR","EUR"),]
p = ggplot(df,aes(x=Var2,y=freq,fill=Var1))+
    geom_bar(stat = "identity", position = position_dodge())+
    labs(x = "", y = "Frequency of samples per ancestry (%)") +
    scale_fill_manual(values=c("#ffd700", "#1C86EE")) +
    theme(axis.text.x = element_text(size = 6),
          axis.text.y = element_text(size = 6),
          legend.position = "right")
ggsave(paste0(PLOTS_DIR, "/SuppFig15_BarPlot_Ancestry_ClusterActive.svg"), p, width = 120, height = 60, units = "mm")


# Compare AFR and EUR since these are the biggest cohorts
dfAncestry=left_join(CLUST.ACTS[,10:11],PPCG.ANCESTRY[,c(4:5)],by="PPCG_Donor_ID")
dfAncestry=dfAncestry[dfAncestry$pop%in%c("EUR","AFR"),]
dfAncestry$pop=as.factor(dfAncestry$pop)
nafr=length(dfAncestry$pop[dfAncestry$pop=="AFR"])
neur=length(dfAncestry$pop[dfAncestry$pop=="EUR"])

dfFisher=c()
for(thisClus in unique(dfAncestry$max.clust)){
    dat=dfAncestry
    dat$group=FALSE
    dat$group[dat$max.clust==thisClus]=TRUE
    test=fisher.test(dat$pop,dat$group, alternative = "two.sided")
    tab=table(dat$pop,dat$group)
    pval=test$p.value
    or=test$estimate
    down=test$conf.int[1]
    up=test$conf.int[2]
    out=c(thisClus,tab[1,1],tab[1,2],tab[2,1],tab[2,2],
          pval,or,down,up)
    
    dfFisher=rbind(dfFisher,out)
}
dfFisher=as.data.frame(dfFisher)
colnames(dfFisher)=c("cluster","afr.no","afr.yes","eur.no","eur.yes","pval","or","ci.down","ci.up")
dfFisher[,2:9]=sapply(2:9, function(x) as.numeric(dfFisher[,x]))
write.table(dfFisher,paste0(INPUT_DIR,"/FisherTest_Ancestry_ClusterActive.txt"), quote = F, sep ="\t", col.names = T, row.names = F)


