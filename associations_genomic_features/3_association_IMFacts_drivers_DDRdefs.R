################################################################################
## This script documents the correlation of IMF activities with driver mutations 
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
library(ggthemes)
library(patchwork)
library(scales)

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
# List of driver genes
GENELOOKUP = fread(paste0(INPUT_DIR, "/Reactome_and_DriverGenes_ConsensusAnnotations.txt"))
dtReact = fread(file.path(INPUT_DIR, "Reactome_genes_pathway_dictionary.txt"))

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
METADAT=fread(paste0(INPUT_DIR,"/Sample_Donor_Tissue_Origin_01_June_2020.csv")) #raw data not available (data access required)

DATA=left_join(METADAT, CLINDAT, by="PPCG_Donor_ID")
DATA$Age = as.numeric(DATA$age_at_tumour_collection)
DATA$Age_group = ifelse(DATA$Age<=55,"<=55",">55")
colnames(DATA)[3]="WGS_AssayID"
PPCG.TABLE=left_join(PPCG.TABLE,DATA,by="WGS_AssayID")

# Mutations in key genes & select samples with cin
MUTS = readRDS(file=paste0(INPUT_DIR,"/MutationHits_AllCancerGenes_in_PPCG.rds"))
MUTS$PTEN[MUTS$PTEN=="NO, YES"]="NO"
# Add ETS info
ETS = PPCG.TABLE[,c(3,16)]
colnames(ETS)[1]="sample"
ETS$ETS[ETS$ETS=="FALSE"]="NO"
ETS$ETS[ETS$ETS=="TRUE"]="YES"
MUTS = left_join(MUTS,ETS,by="sample")

# Cluster activities
CLUSTER.ACTS=readRDS(file = paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds"))[,1:9]
MUTS = MUTS[MUTS$sample%in%row.names(CLUSTER.ACTS),]


################################################################################
### T-TEST CLUSTER LEVELS IN DRIVERS #########################################

dtExp=reshape2::melt(CLUSTER.ACTS)
colnames(dtExp)=c("sample","cluster","activity")
dtExp$cluster=gsub("CIN.","",dtExp$cluster)
dtExp$cluster=factor(dtExp$cluster, levels = paste0("IMF",1:8))

dtMUTS = reshape2::melt(MUTS, id = "sample")
colnames(dtMUTS)=c("sample","gene","hit")

allDrivers = as.character(unique(dtMUTS$gene))
allClusts = levels(dtExp$cluster)
allGroups = c("All","EO","LO")

lTests = lapply(allClusts, function(clust) {
    dtDriverTests = c()
    print(clust)
    
    thisClust = dtExp[dtExp$cluster == clust, ]
    thisClust = thisClust[!is.na(thisClust$activity),]
    
    for(group in allGroups){
        print(group)
        # dataset
        if(group=="All"){thisGroup = thisClust}
        if(group=="EO"){thisGroup = thisClust[thisClust$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group=="<=55" & !is.na(PPCG.TABLE$Age_group)],]}
        if(group=="LO"){thisGroup = thisClust[thisClust$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group==">55" & !is.na(PPCG.TABLE$Age_group)],]}
        
        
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
                
                out = c(clust, driver, length(positive), length(negative), meanPos, 
                        meanNeg, meanDiff, testPval, cohens$effsize, as.character(cohens$magnitude))
            } else {
                out = c(clust, driver, 0, nrow(data), rep(NA,6))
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
        
        out = c(clust, "BRCA1_noRescue", length(positive), length(negative), meanPos, meanNeg, 
                signif(meanPos-meanNeg,4), testPval, cohens$effsize, as.character(cohens$magnitude))
        lAllDrivers[[length(lAllDrivers)+1]] = out
        
        ## For BRCA1 with TP53BP1, RIF1 or MAD2L2
        # Transfer mutation status
        thisGroup$driver = NULL
        thisGroup$driver = FALSE
        thisGroup$driver[thisGroup$Samples %in% brcaHit & thisGroup$Samples %in% rescueHit] = TRUE
        thisGroup$driver = as.logical(thisGroup$driver)
        
        # t-Test above zero exposures
        positive = thisGroup$activity[ thisGroup$driver ]
        negative = thisGroup$activity[ !thisGroup$driver ]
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
        out = c(clust, "BRCA1_rescued", length(positive), length(negative), meanPos, meanNeg, 
                signif(meanPos-meanNeg,4), testPval, cohens$effsize, as.character(cohens$magnitude))
        lAllDrivers[[length(lAllDrivers)+1]] = out
        
        ## Wrap up
        tests = data.table(do.call(rbind, lAllDrivers))
        colnames(tests) = c("cluster", "gene", "sampsMut", "sampsNonMut", 
                            "meanMut", "meanNonMut", "meanDiff", "pvalTTest", "cohens.d", "magnitud")
        tests$group = group
        tests$padjTTest = p.adjust(as.numeric(tests$pvalTTest), method = "BH")
        
        dtDriverTests = rbind(dtDriverTests, tests)
    }
    return(dtDriverTests)
})
dtDriverExps = as.data.frame(rbindlist(lTests))
dtDriverExps[,c(3:9,12)] = sapply(c(3:9,12), function(x) as.numeric(dtDriverExps[,x]))

# save results 
write.table(x = dtDriverExps, 
            file = file.path(INPUT_DIR,
                             "Table_tTest_GoI_Enrichment_PPCG_ClusterActs.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)

## Ploting of main figure 4c
dtDriverExps = fread(file.path(INPUT_DIR, "Table_tTest_GoI_Enrichment_PPCG_ClusterActs.txt"))
ALPHA=0.1

# All positives significant 
dtOut = dtDriverExps[dtDriverExps$meanDiff > 0 & !is.na(dtDriverExps$meanDiff), ]
dtOut = dtOut[dtOut$sampsMut>1,]

#Significant and at least samples with the mutation
dtOutPrint = dtOut[dtOut$group=="All",]
dtOutPrint = dtOutPrint[dtOutPrint$pvalTTest < 0.05 & !is.na(dtOutPrint$pvalTTest),]
dtOutPrint = dtOutPrint[dtOutPrint$sampsMut >= 3, ] 

# Heatmap 
dtSorted = dtOutPrint[order(dtOutPrint$cluster, -dtOutPrint$cohens.d), ]
dtSorted = dtSorted[dtSorted$magnitud != "small" & dtSorted$magnitud != "negligible", ] #19 hits

# Add Reactome source
dtSubset = dtReact[ dtReact$New %in% unique(dtSorted$gene), c("New", "ReactomePathway")]
dtAllGenes = rbind(dtSubset, data.table("New" = unique(dtSorted$gene)[ ! unique(dtSorted$gene) %in% dtSubset$New ], "ReactomePathway" = NA))
colnames(dtAllGenes) = c("GeneName", "Pathway")

# Add driver status - Source: Bailey et al. 2018
dtAllGenes$Status = GENELOOKUP$Status[ match(dtAllGenes$GeneName, GENELOOKUP$name) ]
dtAllGenes$Status[ dtAllGenes$GeneName == 'MYCN' ] = "Oncogene"
dtAllGenes$Status[ dtAllGenes$GeneName == 'ETS' ] = "Oncogene"

# Rename Reactome pathways
dtAllGenes$Pathway[ dtAllGenes$Pathway == "DNA-Replication" & 
                        ! is.na(dtAllGenes$Pathway) ] = "DNA Replication"
dtAllGenes$Pathway[ dtAllGenes$Pathway == "DNA-Repair" & 
                        ! is.na(dtAllGenes$Pathway) ] = "DNA Repair"
dtAllGenes$Pathway[ dtAllGenes$Pathway == "Chromatin-Organisation" & 
                        ! is.na(dtAllGenes$Pathway) ] = "Chromatin Organisation"
dtAllGenes$Pathway[ dtAllGenes$Pathway == "Cell-Cycle" & 
                        ! is.na(dtAllGenes$Pathway) ] = "Cell Cycle"

# Rename TSG to tumour suppre...
dtAllGenes$Status[ dtAllGenes$Status == "TSG" ] = "Tumour suppressor"

# Set order for categories (gene status and Reactome pathways) and then genes
mAllGenes = melt(dtAllGenes, id.vars = "GeneName")
mAllGenes$value = factor(mAllGenes$value, 
                         levels = c("Tumour suppressor", "Oncogene", "Ambivalent", 
                                    "Unknown", "DNA Replication", 
                                    "DNA Repair", "Chromatin Organisation", "Cell Cycle"))

datGeneOrder = rev(unique(as.character(mAllGenes$GeneName[ order(as.character(mAllGenes$value), 
                                                                 as.character(mAllGenes$GeneName), 
                                                                 decreasing = TRUE) ])))
mAllGenes$GeneName = factor(mAllGenes$GeneName, levels = datGeneOrder)

# Set colours
colsStatus = c("Oncogene" = "#e41a1c", "Tumour suppressor" = "#4daf4a", "Unknown" = "#377eb8",
               "Ambivalent" = "#ff7f00")

# Only driver status in pA1
numGenes = length(unique(mAllGenes$GeneName[ mAllGenes$variable == "Status" ]))
numCats = length(unique(mAllGenes$value[ mAllGenes$variable == "Status" ]))
pC1 = ggplot(mAllGenes[ mAllGenes$variable == "Status", ], 
             aes(y = value, x = GeneName, fill = value)) + 
    geom_blank() +
    annotate("rect", 
             xmin = (seq(1, numGenes, by = 2) - 0.5), 
             xmax = (seq(1, numGenes, by = 2) + 0.5), 
             ymin = 0.5, ymax = numCats + 0.5, alpha = ALPHA) + 
    annotate("rect", xmin = 0,xmax = numGenes + 0.5, 
             ymin = (seq(1, numCats, by = 2) -0.5), 
             ymax = (seq(1, numCats, by = 2) +0.5), alpha = ALPHA) + 
    geom_tile() +
    theme(legend.position = "none", axis.title.y = element_blank(), plot.margin = margin( t = 5, r = 5, b = 0, l = 5, "pt")) +
    scale_x_discrete(position = "top", drop = FALSE, guide = guide_axis(angle = 90)) + scale_fill_manual(values = colsStatus) + coord_fixed(ratio = 1) + #coord_equal() + 
    xlab("Significant genes")


# Remove NA and only keept Reactome pathway entries
mPlotC2 = mAllGenes[ mAllGenes$variable == "Pathway" & ! is.na( mAllGenes$value ), ]
colsReactome = c("Cell Cycle" = "#8dd3c7", "Chromatin Organisation" = "#ffffb3",
                 "DNA Repair" = "#bebada", "DNA Replication" = "#fb8072")
numCats = length(unique(mPlotC2$value))
pC2 = ggplot(mPlotC2, aes(y = value, x = GeneName, fill = value)) +
    geom_blank() +
    annotate("rect",
             xmin = (seq(1, numGenes, by = 2) - 0.5),
             xmax = (seq(1, numGenes, by = 2) + 0.5),
             ymin = 0.5, ymax = numCats + 0.5, alpha = ALPHA) +
    annotate("rect", xmin = 0,xmax = numGenes + 0.5,
             ymin = (seq(1, numCats, by = 2) - 0.5),
             ymax = (seq(1, numCats, by = 2) + 0.5), alpha = ALPHA) +
    geom_tile() + coord_equal() +
    theme(axis.title.y = element_blank(), legend.position = "none", axis.ticks.x = element_blank(),
          axis.title.x = element_blank(), axis.text.x = element_blank(),
          plot.margin = margin( t = 5, r = 5, b = 0, l = 5, "pt")) + coord_fixed(ratio = 1) + #coord_equal() + 
    scale_fill_manual(values = colsReactome) + scale_x_discrete(drop = FALSE)

## Signature vs genes of interest
dtSorted$gene = factor(dtSorted$gene, levels = datGeneOrder)
dtSorted$sampleCat = cut(dtSorted$sampsMut, breaks = c(3, 10, 25, 50, max(dtSorted$sampsMut)), labels = c("<10", "<25", "<50", ">50"), include.lowest = TRUE)
dtSorted$cohens.d[dtSorted$cohens.d > 1 ] = 1.1
dtSorted$cluster = factor(dtSorted$cluster, levels = allClusts)
dtSorted$Status = dtAllGenes$Status[ match(dtSorted$gene, dtAllGenes$GeneName) ]

numCats = 8
pC3 = ggplot(dtSorted, aes(y = cluster, x = gene, colour = cohens.d, shape = sampleCat)) + 
    geom_blank() +
    annotate("rect", 
             xmin = (seq(1, numGenes, by = 2) - 0.5), 
             xmax = (seq(1, numGenes, by = 2) + 0.5), 
             ymin = 0.5, ymax = numCats + 0.5, alpha = ALPHA) + 
    annotate("rect", xmin = 0,xmax = numGenes + 0.5, 
             ymin = (seq(1, numCats, by = 2) - 0.5), 
             ymax = (seq(1, numCats, by = 2) + 0.5), alpha = ALPHA) +
    geom_point(size = 2.4) + scale_shape_manual( values = c(16,17,15,18) ) +
    theme(axis.text.x = element_blank(), axis.title.x = element_blank(), 
          axis.ticks.x = element_blank(), axis.title.y = element_blank(), 
          plot.margin = margin( t = 5, r = 5, b = 5, l = 5, "pt")) +
    scale_x_discrete(drop = FALSE) + scale_y_discrete(drop = FALSE) +
    scale_colour_viridis_c(rescaler = function(x, to = c(0, 1), from = NULL) {
        ifelse(x<1, scales::rescale(x, to = to,from = c(min(x, na.rm = TRUE), 1)), 1)},
        breaks = seq(0,1, by = 0.25), labels = c(seq(0,0.75,by = 0.25), ">1")) +
    guides(fill = guide_colourbar(barwidth = 0.5, barheight = 15)) + coord_fixed(ratio = 1) + #coord_equal() + 
    labs(colour = "Mean\ndifference", shape = "Number of\nsamples", y = "CIN signatures")

pC = pC1 / pC2 / pC3

## Save plots
pdf(file.path(OUTPUT_DIR, "Fig4c_Significant_GoIs_MutClustExposures_PPCG.pdf"), width = 180/25.4, height = 140/25.4)
print(pC)
dev.off()



################################################################################
### T-TEST CLUSTER ACTIVITIES IN DDR GROUPS ####################################
PPCG.TABLE$HRDetect_class=NA
PPCG.TABLE$HRDetect_class[as.numeric(PPCG.TABLE$HRDetect_Probability)>0.7]="YES"
PPCG.TABLE$HRDetect_class[as.numeric(PPCG.TABLE$HRDetect_Probability)<=0.7]="NO"

PPCG.TABLE$MSIsensor_class=NA
PPCG.TABLE$MSIsensor_class[as.numeric(PPCG.TABLE$MSI_percent)>=10]="YES"
PPCG.TABLE$MSIsensor_class[as.numeric(PPCG.TABLE$MSI_percent)<10]="NO"

# Expand NHEJ set of genes (for revisions)
NHEJ.GENES=read.table(paste0(INPUT_DIR,"/NHEJ_genes_expanded.tsv"), header = T, sep = "\t") #all included in the CANCER.GENES list
muts=MUTS[,colnames(MUTS)%in%c("sample",NHEJ.GENES$Name)]
muts$NHEJ_expanded=apply(muts, 1, function(x) any(x == "YES"))
muts$NHEJ_expanded=ifelse(muts$NHEJ_expanded==T, "DEFICIENT","PROFICIENT")
colnames(muts)[1]="WGS_AssayID"

dtDDR = PPCG.TABLE[,c(3,95:99,241:242)]
dtDDR = left_join(dtDDR,muts[,c(1,19)],by="WGS_AssayID")
dtDDR = dtDDR[dtDDR$WGS_AssayID%in%muts$WGS_AssayID,]
dtDDR = as.data.frame(reshape2::melt(dtDDR, id = "WGS_AssayID"))
colnames(dtDDR)=c("sample","ddr","class")
dtDDR$ddr = as.character(dtDDR$ddr)

allDDRs = unique(dtDDR$ddr)
allClusts = levels(dtExp$cluster)
allGroups = c("All","EO","LO")

lTests = lapply(allClusts, function(clust) {
    dtDDRTests=c()
    
    print(clust)
    
    thisClust = dtExp[dtExp$cluster == clust, ]
    thisClust = thisClust[!is.na(thisClust$activity),]
    
    for(group in allGroups){
        print(group)
        # dataset
        if(group=="All"){thisGroup = thisClust}
        if(group=="EO"){thisGroup = thisClust[thisClust$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group=="<=55" & !is.na(PPCG.TABLE$Age_group)],]}
        if(group=="LO"){thisGroup = thisClust[thisClust$sample %in% PPCG.TABLE$WGS_AssayID[PPCG.TABLE$Age_group==">55" & !is.na(PPCG.TABLE$Age_group)],]}
        
        
        ## For all DDR pathways
        lAllDDRs = lapply(allDDRs, function(ddr) { 
            
            thisDDR=dtDDR[dtDDR$ddr == ddr,]
            
            # Join sample status & sig activity
            data=left_join(thisGroup,thisDDR,by="sample")
            
            if(!ddr%in%c("HRDetect_class","MSIsensor_class")){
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
                
                out = c(clust, ddr, length(positive), length(negative), meanPos, 
                        meanNeg, meanDiff, testPval, cohens$effsize, as.character(cohens$magnitude))
                
            }else{
                # t-Test above zero exposures (mean because we use scaled activities)
                data=data[!is.na(data$class),]
                positive = data$activity[data$class=="YES"]
                negative = data$activity[data$class=="NO"]
                meanPos = ifelse(length(positive) > 0, signif(mean(positive), 4), 0)
                meanNeg = signif(mean(negative), 4)
                meanDiff = signif(meanPos-meanNeg, 4)
                if(length(positive) > 1 & meanDiff!=0) { 
                    ## T-test between groups
                    test = t.test(positive, negative, var.equal = FALSE, alternative = "two.sided")
                    testPval = signif(test$p.value, 4)
                    
                    # cohens' d
                    data$class = factor(data$class, levels=c("YES","NO"))
                    cohens = data%>%rstatix::cohens_d(activity ~ class, var.equal = FALSE)
                    
                    out = c(clust, ddr, length(positive), length(negative), meanPos, 
                            meanNeg, meanDiff, testPval, cohens$effsize, as.character(cohens$magnitude))
                    
                } else {
                    
                    out = c(clust, ddr, length(positive), length(negative), meanPos, 
                            meanNeg, meanDiff, 1, 0, NA)
                    
                }
                
            }
            
            return(out)
        })
        
        ## Wrap up
        tests = data.table(do.call(rbind, lAllDDRs))
        colnames(tests) = c("cluster", "DDRpath", "sampsDef", "sampsProf", 
                            "meanDef", "meanProf", "meanDiff", "pvalTTest", "cohens.d", "magnitud")
        tests$group = group
        tests$padjTTest = p.adjust(as.numeric(tests$pvalTTest), method = "BH")
        
        dtDDRTests = rbind(dtDDRTests,tests)
    }
    
    return(dtDDRTests)
})
dtDDRExps = as.data.frame(rbindlist(lTests))
dtDDRExps[,c(3:9,12)] = sapply(c(3:9,12), function(x) as.numeric(dtDDRExps[,x]))

# save results
write.table(x = dtDDRExps, 
            file = file.path(INPUT_DIR,
                             "Table_tTest_DDR_PPCG_ClusterActs.txt"), 
            row.names = FALSE, col.names = TRUE, sep = "\t", quote = FALSE)


## All significant results
dtOut = fread(file.path(INPUT_DIR,
                        "Table_tTest_DDR_PPCG_ClusterActs.txt"))
dtOut$cluster = factor(dtOut$cluster, levels = paste0("IMF",1:8))
dtOut$DDRpath = factor(dtOut$DDRpath, levels = c("BER", "HRD", "HRDetect_class", "MMRD", "MSIsensor_class", "NEHJ","NER"))

# We are only interested in those that are linked to deficiency => positive meanDiff
# Two plots overlapping => One for heatmap (rho) and other for geom_point (p-value)
dtOut$cohens.d[dtOut$cohens.d<0 | dtOut$cohens.d=="NaN"]=0
dtOut$cohens.d[dtOut$cohens.d>1]=1

# Values are already p-values (see lapply above)
dtOut$qval = cut(dtOut$padjTTest, breaks = c(0, 0.01, 0.05, 0.15, 1),
                 labels = c("<0.01", "<0.05", "<0.15", ">0.15"))

# Remove non-significant results
dtOut.sig = dtOut[dtOut$qval != ">0.15",]
dtOut.sig = dtOut.sig[dtOut.sig$cohens.d>0,]

# Plot
p = ggplot(dtOut, aes(x = DDRpath, y = cluster, fill = cohens.d)) + geom_tile() + 
    facet_wrap(~group) +
    scale_fill_gradientn(colors = c("white", "red"), limits = c(0, 1),
                         labels = c("0", "0.2", "0.4", "0.6", "0.8",">1"),
                         breaks = c(0, 0.2, 0.4, 0.6, 0.8, 1)) + 
    ylab("Mutational processes") + xlab("") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) + coord_fixed(ratio = 1) + # coord_equal() + # 
    geom_point(data = dtOut.sig, aes(x = DDRpath, y = cluster, shape = qval), size = 1.2) +
    labs(fill = "Cohens' d", shape = "T-test\nq-value")

# save for EXDFig6d
pdf(file.path(OUTPUT_DIR, "EXDFig6d_DDRpaths_MutClustExposures_PPCG.pdf"), width = 80/25.4, height = 120/25.4)
print(p)
dev.off()


### Plot MSIsensor % & HRDDetect scores per cluster
CLUSTER.ASSIGN=readRDS(file = paste0(INPUT_DIR, "/Activities_IMF_Classification_PPCG_CIN.rds"))
dtDDRclass=PPCG.TABLE[!is.na(PPCG.TABLE$NoCIN_prop),c(3,100:101)]
dtDDRclass=left_join(dtDDRclass,CLUSTER.ASSIGN[,c(1,10)],by="WGS_AssayID")
dtDDRclass$max.clust[is.na(dtDDRclass$max.clust)]="NoCIN"
dtDDRclass$max.clust=factor(dtDDRclass$max.clust,levels=c("IMF1","IMF2", "IMF3","IMF4","IMF5",
                                                          "IMF6","IMF7","IMF8","NoCIN"),
                            labels = c(paste0("IMF",1:8),"NoCIN"))

p1 = ggplot(dtDDRclass,aes(x=max.clust,y=HRDetect_Probability))+
    geom_boxplot(outlier.shape = NA, color="grey30")+
    geom_point(pch = 21, col = "black", position = position_jitter(0.2), alpha = 0.8) +
    geom_hline(yintercept = 0.7, color= "red", size = 0.6, linetype="dashed") +
    # ggpubr::stat_compare_means(size=2)+
    labs(subtitle = "HRDetect", x = "", y = "HRDetect scores") +
    theme(axis.text.x = element_text(size = 5, angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(size = 5),
          legend.position = "none")

p2 = ggplot(dtDDRclass,aes(x=max.clust,y=MSI_percent))+
    geom_boxplot(outlier.shape = NA, color="grey30")+
    geom_point(pch = 21, col = "black", position = position_jitter(0.2), alpha = 0.8) +
    geom_hline(yintercept = 10, color= "red", size = 0.6, linetype="dashed") +
    # ggpubr::stat_compare_means(size=2)+
    labs(subtitle = "MSIsensor", x = "", y = "MSI % from MSIsensor") +
    theme(axis.text.x = element_text(size = 5, angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(size = 5),
          legend.position = "none")
p=ggpubr::ggarrange(p1,p2,nrow=2,ncol=1,hjust=T,vjust=T)

pdf(paste0(OUTPUT_DIR, "/SuppFig14_DDRTools_Clusters.pdf"), width = 100/25.4, height = 100/25.4)
print(p)
dev.off()


