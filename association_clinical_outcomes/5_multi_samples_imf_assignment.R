################################################################################
## This script documents the assignment of mutational processes (clusters) to 
## multiple samples from the same patient
## to each PPCG sample 
## Started: 16/04/25
## Updated: 05/10/25
##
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


### PLOTTING THEME
theme_set(theme_tufte(base_size = 6, base_family = "ArialMT"))
theme_update(text = element_text(size = 6),
             axis.text = element_text(size = 6),
             axis.line = element_line(linewidth = 0.5), 
             axis.ticks = element_line(linewidth = 0.5),
             axis.ticks.length = unit(.1, "cm"))


### LOAD FILES
# Main table with signatures & clusters
PPCG.TABLE = read.table(file.path(INPUT_DIR,"ppcg_mutational_feature_chart_current.tsv"), sep = "\t", header = T) #raw data not available (data access required)
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #1032

cin.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$NoCIN_prop==0 & !is.na(PPCG.TABLE$NoCIN_prop)] #596
sv.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$no_cSV_sig_prop==0 & !is.na(PPCG.TABLE$no_cSV_sig_prop)] #857
sbs.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$SBS_burden>=100 & !is.na(PPCG.TABLE$SBS_burden)] #1011
ids.samps = PPCG.TABLE$WGS_AssayID[PPCG.TABLE$ID_burden>=10 & !is.na(PPCG.TABLE$ID_burden)] #897

signatures=colnames(PPCG.TABLE)[c(104:123,144:153,48:53,27:34)]

# Purities
PURITIES=read.table(file=paste0(INPUT_DIR,"/Cellularity_Ploidy_Estimates_03_May_2023.csv"), header = T, sep = ",")
colnames(PURITIES)[1]="WGS_AssayID"


################################################################################
#### 1. PATIENTS WITH MULTIPLE TUMOUR SAMPLES ##################################

nsamps=as.data.frame(table(PPCG.TABLE$PPCG_Donor_ID)) #981 patients
nsamps=nsamps[nsamps$Freq>1,] #21 donors with >1 sample

qcmulti=c()
for(patient in unique(nsamps$Var1)){
    samps=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$PPCG_Donor_ID==patient]
    for(s in samps){
        sbs=ifelse(s%in%sbs.samps,T,F) 
        ids=ifelse(s%in%ids.samps,T,F)
        sv=ifelse(s%in%sv.samps,T,F)
        cin=ifelse(s%in%cin.samps,T,F)
        out=c(patient, s, sbs, ids, sv, cin)
        qcmulti=rbind(qcmulti,out)
    }
}
qcmulti=as.data.frame(qcmulti)
colnames(qcmulti)=c("PPCG_Donor_ID","WGS_AssayID","qc.sbs","qc.id","qc.sv","qc.cin")
row.names(qcmulti)=NULL
qcmulti$qc.all=ifelse(qcmulti$qc.sbs==T & qcmulti$qc.id==T & qcmulti$qc.sv==T & qcmulti$qc.cin==T,T,F)
qcmulti$qc.all=as.factor(qcmulti$qc.all)
qc.stats=qcmulti%>%group_by(PPCG_Donor_ID,qc.all,.drop=F)%>%summarise(n=n()) 

PPCG.TABLE.MULT = PPCG.TABLE[PPCG.TABLE$WGS_AssayID%in%qcmulti$WGS_AssayID[qcmulti$qc.all==T],] #22 tumour samples
qc.nsamps=as.data.frame(table(PPCG.TABLE.MULT$PPCG_Donor_ID)) #7 patients with > 1 sample per patient
PPCG.TABLE.MULT = PPCG.TABLE.MULT[PPCG.TABLE.MULT$PPCG_Donor_ID%in%qc.nsamps$Var1[qc.nsamps$Freq>1],]


#### 2. EXPLORE SIGNATURE ACTIVITIES ###########################################
dtExp = as.data.frame(melt(PPCG.TABLE.MULT[,c("PPCG_Donor_ID","WGS_AssayID",signatures)]))
colnames(dtExp)[3:4]=c("signature", "activity")
dtExp$sigset="CX"
dtExp$sigset[dtExp$signature%in%signatures[1:20]]="SBS"
dtExp$sigset[dtExp$signature%in%signatures[21:30]]="ID"
dtExp$sigset[dtExp$signature%in%signatures[31:36]]="cSV"
dtExp$signature = sub("_prop","",dtExp$signature)
dtExp$sigset = factor(as.character(dtExp$sigset), levels = c("SBS","ID","cSV","CX"))


pdf(file=paste0(PLOTS_DIR, "/MultiFocal_Signature_Activities.pdf"), width = 100/25.4, height = 100/25.4)
for(donor in unique(PPCG.TABLE.MULT$PPCG_Donor_ID)){
    dat=dtExp[dtExp$PPCG_Donor_ID==donor,]
    
    p = ggplot(dat, aes(x=PPCG_Donor_ID, y=activity, fill=signature)) +
        facet_wrap(~WGS_AssayID+sigset,ncol = 4)+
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
}
dev.off()



#### 3. ASSIGN DOMINANT MUTATIONAL PROCESSES ###################################

# IMF definitions
DEFS=readRDS(paste0(INPUT_DIR,"/MutProcesses_IMF_Definitions_PPCG.rds"))

# Activities
SxSig=PPCG.TABLE.MULT[,paste0(colnames(DEFS),"_prop")]
colnames(SxSig)=gsub("_prop","",colnames(SxSig))
row.names(SxSig)=PPCG.TABLE.MULT$WGS_AssayID

# IMF quantification using YAPSA
V = t(as.matrix(SxSig))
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


dfIMF=as.data.frame(cbind(row.names(H),H))
colnames(dfIMF)[1]="WGS_AssayID"
dfIMF[2:9]=sapply(2:9,function(x)as.numeric(dfIMF[,x]))
dfIMF$max.clust <- sapply(1:nrow(H), function(thisSamp) {
    vals <- H[thisSamp, ]
    max   <- names(which.max(vals))
    return(max)
})
dfIMF$max.clust=factor(dfIMF$max.clust,levels = c("IMF1","IMF2","IMF3","IMF4","IMF5","IMF6",
                                                  "IMF7","IMF8"),
                       labels = paste0("IMF",1:8))
dfIMF$PPCG_Donor_ID=PPCG.TABLE.MULT$PPCG_Donor_ID[match(dfIMF$WGS_AssayID,PPCG.TABLE.MULT$WGS_AssayID)]


dfActs=melt(dfIMF[,1:9])
dfActs$variable=factor(dfActs$variable,levels = c("IMF1","IMF2","IMF3","IMF4","IMF5","IMF6",
                                          "IMF7","IMF8"),
                       labels = paste0("IMF",1:8))




#### 4. PLOT ALL INFORMATION (Fig 5c) ##########################################
# alldata = fread(paste0(INPUT_DIR,"/Fig5c_multisample.tsv)) #data for figure

cols=c("IMF1"="skyblue3","IMF2"="pink","IMF3"="green1","IMF4"="purple3",
       "IMF5"="orange","IMF6"="blue3","IMF7"="green4","IMF8"="red2")

pdf(file=paste0(PLOTS_DIR, "/Fig5c_MultiProcesses_Assignment_Active_MultiFocal_acts.pdf"), width = 350/25.4, height = 60/25.4)
for(donor in unique(dfIMF$PPCG_Donor_ID)){
    dat=dfIMF[dfIMF$PPCG_Donor_ID==donor,c(1,11,10)]
    dat=left_join(dat,dfActs,by="WGS_AssayID")
     
    # add samples without quality
    samps=PPCG.TABLE$WGS_AssayID[PPCG.TABLE$PPCG_Donor_ID==donor]
    missing <- setdiff(samps, dat$WGS_AssayID)
    # Create rows with NAs for missing samples
    if (length(missing) > 0) {
        add_rows <- data.frame(WGS_AssayID = missing,
                               PPCG_Donor_ID = donor,
                               max.clust = NA,
                               variable = NA,
                               value = NA)
        dat <- rbind(dat, add_rows)
    }
    dat=left_join(dat,PURITIES,by="WGS_AssayID")
    
    p1=ggplot(dat, aes(x = PPCG_Donor_ID, y = WGS_AssayID, fill = max.clust)) + geom_tile(color = "white", size = 2) + 
        xlab("") + ylab("Samples") +
        labs(subtitle=donor) +
        theme(axis.text.x = element_blank()) +
        scale_fill_manual(values=cols)
    p2=ggplot(dat, aes(x = PPCG_Donor_ID, y = WGS_AssayID, fill = Cellularity)) + geom_tile(color = "white", size = 2) + 
        xlab("") + ylab("Samples") +
        labs(subtitle=donor) +
        theme(axis.text.x = element_blank()) 
    p3=ggplot(dat, aes(x = PPCG_Donor_ID, y = WGS_AssayID, fill = Ploidy)) + geom_tile(color = "white", size = 2) + 
        xlab("") + ylab("Samples") +
        labs(subtitle=donor) +
        theme(axis.text.x = element_blank())
    p4=ggplot(dat, aes(x = variable, y = WGS_AssayID, fill = value)) + geom_tile(color = "white", size = 2) +
        xlab("") + ylab("Samples") +
        labs(subtitle=donor) +
        theme(axis.text.x = element_blank()) +
        scale_fill_gradient2(midpoint=0.5, low="#ffe1c1", mid="#cc9050", high="#942222", limits = c(0, 1))
    print(ggarrange(p1,p2,p3,p4, hjust = T, nrow = 1))
}
dev.off()


