################################################################################
## Here I am going to quantify activities of IMFs in each sample
## Started: 18/09/25
## Updated: 29/12/25
##
## First, we define the eight mutational processes (IMFs)
## Then, I would use YAPSA for quantification. Definitions are the cluster defs, 
## and input matrix is the vector with signature activities per sample. 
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

### LOAD DATA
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

# Samples with cluster classification
PPCG.CIN.TABLE=PPCG.TABLE[!is.na(PPCG.TABLE$CIN.cluster_id),] #521


################################################################################
### CLUSTER DEFINITIONS ########################################################

# Get definitions using mean of activities of samples from a specific cluster
signatures=colnames(PPCG.CIN.TABLE)[c(104:123,144:153,48:53,27:34)]
dfDEFS = do.call(rbind,lapply(unique(PPCG.CIN.TABLE$CIN.cluster_id), function(thisClust){
    sigs = PPCG.CIN.TABLE[PPCG.CIN.TABLE$CIN.cluster_id==thisClust,signatures]
    sigs = colMeans(sigs)
    names(sigs) = gsub("_prop","",names(sigs))
    return(sigs)
}))
row.names(dfDEFS)=unique(PPCG.CIN.TABLE$CIN.cluster_id)
DEFS=dfDEFS/rowSums(dfDEFS)

# save definitions --> input for figures
saveRDS(DEFS,paste0(INPUT_DIR,"/MutProcesses_IMF_Definitions_PPCG.rds"))


## Plot definitions
DEFS=readRDS(paste0(INPUT_DIR,"/MutProcesses_IMF_Definitions_PPCG.rds"))
DEFS[,1:20]=t(apply(DEFS[,1:20],1,function(x){x/sum(x)}))
DEFS[,21:30]=t(apply(DEFS[,21:30],1,function(x){x/sum(x)}))
DEFS[,31:36]=t(apply(DEFS[,31:36],1,function(x){x/sum(x)}))
DEFS[,37:44]=t(apply(DEFS[,37:44],1,function(x){x/sum(x)}))

dtSigProbs = as.data.frame(melt(DEFS))
dtSigProbs$Col = gsub('[[:digit:]]+', '', dtSigProbs$Var2 )
dtSigProbs$Col[dtSigProbs$Col=="cSV_sig_"]="cSV"
dtSigProbs$Col[dtSigProbs$Col=="SBSa"]="SBS"
dtSigProbs$Col[dtSigProbs$Col=="SBSb"]="SBS"
dtSigProbs$Col[dtSigProbs$Col=="SBSD"]="SBS"
dtSigProbs$Var2 = factor(dtSigProbs$Var2, levels = colnames(DEFS))
dtSigProbs$Col = factor(dtSigProbs$Col, levels = c("SBS", "ID", "cSV","CX"))
dtSigProbs$Var1 = factor(dtSigProbs$Var1, levels = c("IMF1","IMF2","IMF3","IMF4","IMF5","IMF6","IMF7","IMF8"))

# dtSigProbs = fread(paste0(INPUT_DIR,"/EXDFig9_imf_defs.tsv"))
p = ggplot(dtSigProbs, aes(x = Var2, y = value, fill = Col)) + geom_col() +
    scale_fill_manual(values = c("#ffbe0b", "#fb5607", "#ff006e", "#006eff")) +
    facet_wrap(~Var1, ncol=1)+
    scale_x_discrete(guide = guide_axis(angle = 90)) + 
    labs(x = "Feature components", y = "Weights", fill = "Feature") +
    theme(axis.ticks.y = element_blank(), axis.text.y = element_blank(), legend.position = "bottom") + 
    guides(fill = guide_legend(nrow = 1, byrow = TRUE)) 
ggsave(paste0(PLOTS_DIR, "/EXDFig9_BarPlot_cluster_definitions.svg"), p, width = 100, height = 150, units = "mm", bg = "white")
ggsave(paste0(PLOTS_DIR, "/EXDFig9_BarPlot_cluster_definitions.png"), p, width = 100, height = 150, units = "mm", bg = "white")



################################################################################
### CLUSTER QUANTIFICATION WITH YAPSA ##########################################

## Sample per signatures matrix (input matrix)
SxSig=PPCG.CIN.TABLE[,paste0(colnames(DEFS),"_prop")]
colnames(SxSig)=gsub("_prop","",colnames(SxSig))
row.names(SxSig)=PPCG.CIN.TABLE$WGS_AssayID

## Linear decomposition
set.seed(1234)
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

# Max activity
CLUST.ACTS = as.data.frame(cbind(row.names(H),H))
colnames(CLUST.ACTS)[1] = "WGS_AssayID"
CLUST.ACTS[,2:9]=sapply(2:9, function(x) as.numeric(CLUST.ACTS[,x]))
CLUST.ACTS$max.clust <- sapply(1:nrow(H), function(thisSamp) {
    vals <- H[thisSamp, ]
    max   <- names(which.max(vals))
    return(max)
})
saveRDS(CLUST.ACTS, file = paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds")) #input for exploring aetiologies of IMFs in the "associations_genomic_features" folder


## Plot cluster exposures
H = readRDS(paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds"))[,1:9]

# Heatmaps
hExp = hclust(dist(H, method = "manhattan"), method = "ward.D2")
dtExp = as.data.frame(melt(H))
colnames(dtExp)=c("sample", "cluster", "activity")
dtExp$sample = factor(dtExp$sample, levels = rownames(H)[hExp$order])
dtExp$cluster = factor(as.character(dtExp$cluster), levels = paste0("IMF", 1:8))

cols=c("IMF1"="skyblue3","IMF2"="pink","IMF3"="green1","IMF4"="purple3",
       "IMF5"="orange","IMF6"="blue3","IMF7"="green4","IMF8"="red2")

p = ggplot(dtExp, aes(x=sample, y=activity, fill=cluster)) + ggrastr::rasterise(geom_tile(), dpi = 600) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values=cols)+
    theme(axis.ticks.y = element_blank()) +
    theme(axis.ticks.x = element_blank()) +
    theme(text = element_text(size=8)) +
    theme(axis.text.x = element_blank()) +
    theme(axis.text.y = element_text(size=6, vjust = 0.5, hjust=1)) + 
    theme(legend.key.size = unit(0.5,"line")) +
    theme(panel.background = element_blank()) +
    labs(y = "Cluster activities", x = "PPCG samples with CIN", fill = "Cluster")
ggsave(paste0(PLOTS_DIR, "/HeatMap_Activity_clusters_coloured_PPCG_CIN.png"), p, width = 160, height = 80, units = "mm")


##### END OF THE SCRIPT ########################################################
