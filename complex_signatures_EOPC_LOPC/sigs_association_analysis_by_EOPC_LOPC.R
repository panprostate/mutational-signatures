# this script associates the EOPC and LOPC subgroups with signatures and clinical outcomes (see also cSV_clinical_association.R)
rm(list = ls())
library(tidyverse)
library(stringr)
library(corrplot)
library("Hmisc")
library(gridExtra)
library(grid)
library(googlesheets4)

plot_circlePlot <- function( plot_type, feature_data, height, width, outFileName, adjust_dots_y_pos = .4){
  if(plot_type == "LOPC_cSV1_high"){
    ggplot(feature_data, aes(x=Var1, y=Var2)) +
      geom_point(shape= 16, aes(size=-log10(`p-value`), colour = `effect size`)) +
      scale_color_gradient2(low="blue",high="red") +
      geom_text(aes(label = ifelse(fdr < 0.05,".","")), size = 7, nudge_y = adjust_dots_y_pos) +
      theme(panel.background = element_blank()) +
      theme(axis.line = element_blank(),
            axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
            #axis.text.x = element_blank(),
            panel.grid.major.y = element_line(colour = "black", size = 0.05)) +
      xlab("LOPC") + ylab("Gene mutation enrichment")
      ylab("Gene mutation enrichment")
    ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/complex_signatures_EOPC_LOPC/", outFileName), height = height, width = width)
  }
  if(plot_type == "cluster"){
    ggplot(feature_data, aes(x=Var1, y=Var2)) +
      geom_point(shape= 16, aes(size=-log10(p_val), colour = effect_size)) +
      scale_color_gradient2(low="blue",high="red") +
      geom_text(aes(label = ifelse(fdr < 0.05,".","")), size = 7, nudge_y = adjust_dots_y_pos) +
      theme(panel.background = element_blank()) +
      theme(axis.line = element_blank(),
            panel.grid.major.y = element_line(colour = "black", size = 0.05)) +
      xlab("Signature cluster") + ylab("Gene mutation enrichment")
    ggsave(paste0("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/complex_signatures_EOPC_LOPC/", outFileName), height = height, width = width)
  }
  
}

# load data
cSV_EOPC <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_EOPC_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", as.is = TRUE, header = TRUE, sep = "\t")
cSV_LOPC <- read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/split_by_EOPC_LOPC/PPCG_LOPC_unique_primaries_complex_sv_w_CT_n_clust_size_20231001.bedpe", as.is = TRUE, header = TRUE, sep = "\t")
clinical_data <- read.table("/Users/gdn417/Library/CloudStorage/Dropbox-WeischenfeldtLab/projects/prostate/PPCG/PPCG_donors_clinical.20230226.shared.combimets.joachim.csv", as.is = TRUE, sep = ",", header = TRUE)
mutationHits_KeyCancerGenes <- read.table("/Users/gdn417/Documents/PhD/PPCG/MutationHits_KeyCancerGenes_in_PPCG.txt", as.is = TRUE, header = TRUE, sep = "\t")
PPCG_feature_chart <- read_sheet("https://docs.google.com/spreadsheets/d/1RhcVXRlqTlXDzyADeoFdOb1A-VOY8HLn5pv3geTsREI/edit?pli=1&gid=939874940#gid=939874940", sheet = "Current", na = c("NA", "nan"))

# remove AR from mutationHits_KeyCancerGenes data
mutationHits_KeyCancerGenes <- mutationHits_KeyCancerGenes %>% dplyr::select(-AR)

# preprocess: reformat mutationHits_KeyCancerGenes (YES/NO --> 1/0)
mutationHits_KeyCancerGenes[mutationHits_KeyCancerGenes == "YES"] <- 1
mutationHits_KeyCancerGenes[mutationHits_KeyCancerGenes == "NO"] <- 0
mutationHits_KeyCancerGenes[-1] <- mutate_all(mutationHits_KeyCancerGenes[-1], function(x) as.numeric(as.character(x)))


# get cSV scaled exposure and remove NA rows
sig_exposure <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE) %>% dplyr::select(WGS_AssayID, cSV_sig_1_scaled:cSV_sig_6_scaled, CX1_scaled:CX11_scaled)

# convert cols to numeric
sig_exposure$cSV_sig_1_scaled <- as.numeric(sig_exposure$cSV_sig_1_scaled)
sig_exposure$cSV_sig_2_scaled <- as.numeric(sig_exposure$cSV_sig_2_scaled)
sig_exposure$cSV_sig_3_scaled <- as.numeric(sig_exposure$cSV_sig_3_scaled)
sig_exposure$cSV_sig_4_scaled <- as.numeric(sig_exposure$cSV_sig_4_scaled)
sig_exposure$cSV_sig_5_scaled <- as.numeric(sig_exposure$cSV_sig_5_scaled)
sig_exposure$cSV_sig_6_scaled <- as.numeric(sig_exposure$cSV_sig_6_scaled)

sig_exposure$CX1_scaled <- as.numeric(sig_exposure$CX1_scaled)
sig_exposure$CX2_scaled <- as.numeric(sig_exposure$CX2_scaled)
sig_exposure$CX3_scaled <- as.numeric(sig_exposure$CX3_scaled)
sig_exposure$CX4_scaled <- as.numeric(sig_exposure$CX4_scaled)
sig_exposure$CX5_scaled <- as.numeric(sig_exposure$CX5_scaled)
sig_exposure$CX7_scaled <- as.numeric(sig_exposure$CX7_scaled)
sig_exposure$CX8_scaled <- as.numeric(sig_exposure$CX8_scaled)
sig_exposure$CX11_scaled <- as.numeric(sig_exposure$CX11_scaled)


sig_exposure <- sig_exposure[complete.cases(sig_exposure),]

# get LOPC subset of the sig exposure data
sig_exposure_LOPC <- sig_exposure[sig_exposure$WGS_AssayID %in% cSV_LOPC$tumour,]
sig_exposure_EOPC <- sig_exposure[sig_exposure$WGS_AssayID %in% cSV_EOPC$tumour,]



#### associate high/low sig1 exposure in LOPC with CX signatures

# use quartile range to label samples with low/high sig1
sig_exposure_LOPC[sig_exposure_LOPC$cSV_sig_1_scaled >= unname(quantile(sig_exposure_LOPC$cSV_sig_1_scaled)[4]),"response"] <- 1
sig_exposure_LOPC[sig_exposure_LOPC$cSV_sig_1_scaled < unname(quantile(sig_exposure_LOPC$cSV_sig_1_scaled)[4]),"response"] <- 0
sig_exposure_LOPC$response <- factor(sig_exposure_LOPC$response)



glm.fit <- glm(response ~ CX1_scaled + CX2_scaled + CX3_scaled + CX4_scaled + CX5_scaled + CX7_scaled + CX8_scaled + CX11_scaled, data = sig_exposure_LOPC, family = binomial)

summary(glm.fit)

#### associate high/low sig1 exposure in EOPC with CX signatures
sig_exposure_EOPC[sig_exposure_EOPC$cSV_sig_1_scaled >= unname(quantile(sig_exposure_EOPC$cSV_sig_1_scaled)[4]),"response"] <- 1
sig_exposure_EOPC[sig_exposure_EOPC$cSV_sig_1_scaled < unname(quantile(sig_exposure_EOPC$cSV_sig_1_scaled)[4]),"response"] <- 0
sig_exposure_EOPC$response <- factor(sig_exposure_EOPC$response)

  
glm.fit <- glm(response ~ CX1_scaled + CX2_scaled + CX3_scaled + CX4_scaled + CX5_scaled + CX7_scaled + CX8_scaled + CX11_scaled, data = sig_exposure_EOPC, family = binomial)

summary(glm.fit)

colnames(sig_exposure_LOPC)



get_fisher_test <- function(mut_data, co_occur_count_data){
  co_occur_count_data$p_val <- NA
  co_occur_count_data$effect_size <- NA
  for(i in 1:nrow(co_occur_count_data)){
    if(FALSE){
      mut_data <- mutationHits_KeyCancerGenes_LOPC_cSV1_high
      co_occur_count_data <- co_occur_data
      gene1 <- "SBS37_high"
      gene2 <- "LOPC_cSV1_high"
    }
    
    gene1 <- co_occur_count_data[i,"Var1"]
    gene2 <- co_occur_count_data[i,"Var2"]
    

    
    
    res <- fisher.test(matrix(c(co_occur_count_data %>% filter(Var1 == gene1 & Var2 == gene2) %>% dplyr::select(Freq) %>% pull(),
                                mut_data %>% filter(get(!!gene1) == 0 & get(!!gene2) == 1) %>% nrow(),
                                mut_data %>% filter(get(!!gene1) == 1 & get(!!gene2) == 0) %>% nrow(),
                                mut_data %>% filter(get(!!gene1) == 0 & get(!!gene2) == 0) %>% nrow()),
                              ncol = 2))
    
    
    co_occur_count_data[i,"p_val"] <- res$p.value
    co_occur_count_data[i,"effect_size"] <- log10(unname(res$estimate))
  }
  co_occur_count_data$fdr <- p.adjust(co_occur_count_data$p_val, method = "fdr")
  co_occur_count_data <- co_occur_count_data %>% arrange(fdr)
  
  return(co_occur_count_data)
}

#### co-occurrence of mut process genes with high cSV1 LOPC

# get cSV scaled exposure, ETS and remove NA rows
sig_exposure <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE) %>% dplyr::select(WGS_AssayID, cSV_sig_1_scaled:cSV_sig_6_scaled,ETS)

# convert cols to numeric
sig_exposure$cSV_sig_1_scaled <- as.numeric(sig_exposure$cSV_sig_1_scaled)
sig_exposure$cSV_sig_2_scaled <- as.numeric(sig_exposure$cSV_sig_2_scaled)
sig_exposure$cSV_sig_3_scaled <- as.numeric(sig_exposure$cSV_sig_3_scaled)
sig_exposure$cSV_sig_4_scaled <- as.numeric(sig_exposure$cSV_sig_4_scaled)
sig_exposure$cSV_sig_5_scaled <- as.numeric(sig_exposure$cSV_sig_5_scaled)
sig_exposure$cSV_sig_6_scaled <- as.numeric(sig_exposure$cSV_sig_6_scaled)

sig_exposure$ETS <- as.logical(sig_exposure$ETS)

sig_exposure <- sig_exposure[complete.cases(sig_exposure),]



# convert ETS values TRUE/FALSE --> 1/0
sig_exposure$ETS <- ifelse(sig_exposure$ETS == TRUE,1,0)

# label LOPC subset of the sig exposure data
sig_exposure$LOPC <- NA
sig_exposure$LOPC <- ifelse(sig_exposure$WGS_AssayID %in% unique(cSV_LOPC$tumour),1,sig_exposure$LOPC)
sig_exposure$LOPC <- ifelse(sig_exposure$WGS_AssayID %in% unique(cSV_EOPC$tumour),0,sig_exposure$LOPC)

# filter: remove samples with NA in age_group
sig_exposure <- sig_exposure %>% filter(!is.na(LOPC))


# get LOPC cSV1 high labels 
sig_exposure$cSV1_status <- NA
sig_exposure$cSV1_status <- ifelse(sig_exposure$cSV_sig_1_scaled >= unname(quantile(sig_exposure$cSV_sig_1_scaled)[4]), 1, 0)
sig_exposure$LOPC_cSV1_high <- ifelse(sig_exposure$cSV1_status == 1 & sig_exposure$LOPC == 1,1,0)
sig_exposure$EOPC_cSV1_high <- ifelse(sig_exposure$cSV1_status == 1 & sig_exposure$LOPC == 0,1,0)
sig_exposure$LOPC_non_cSV1_high <- ifelse(sig_exposure$cSV1_status == 0 & sig_exposure$LOPC == 1,1,0)



# merge signature data and mut data
mutationHits_KeyCancerGenes_LOPC_cSV1_high <- mutationHits_KeyCancerGenes %>% left_join(sig_exposure %>% dplyr::select(WGS_AssayID,LOPC_cSV1_high,LOPC_non_cSV1_high,ETS), by = c("sample" = "WGS_AssayID"))
mutationHits_KeyCancerGenes_LOPC_cSV1_high <- mutationHits_KeyCancerGenes_LOPC_cSV1_high[complete.cases(mutationHits_KeyCancerGenes_LOPC_cSV1_high),]


# get co-occurrence of genes and LOPC cSV1 high 
co_occur_data <- crossprod(as.matrix(mutationHits_KeyCancerGenes_LOPC_cSV1_high[-1]))
co_occur_data <- as.data.frame(as.table(crossprod(as.matrix(mutationHits_KeyCancerGenes_LOPC_cSV1_high[-1]))), stringsAsFactors = FALSE) %>% filter(Var1 != Var2) %>% arrange(desc(Freq))
co_occur_data <- co_occur_data %>% filter((Var1 == "LOPC_cSV1_high" | Var2 == "LOPC_cSV1_high" | Var1 == "LOPC_non_cSV1_high" | Var2 == "LOPC_non_cSV1_high"))
co_occur_data <- co_occur_data[!duplicated(t(apply(co_occur_data[1:2], 1, sort))),] %>% filter(Freq > 1)



res_fdr <- get_fisher_test(mutationHits_KeyCancerGenes_LOPC_cSV1_high, co_occur_data)

# manuel reformatting for plotting purposes
res_fdr[1,"Var2"] <- "ETS"
res_fdr[1,"Var1"] <- "LOPC_cSV1_high" 
res_fdr[3,"Var2"] <- "ETS" # with LOPC cSV1 high and non-cSV1 high
res_fdr[3,"Var1"] <- "LOPC_non_cSV1_high" # with LOPC cSV1 high and non-cSV1 high

# reformat data for plotting
res_fdr$Var1 <- ifelse(res_fdr$Var1 == "LOPC_cSV1_high","cSV1 high","non cSV1 high")
res_fdr <- res_fdr %>% rename(`p-value` = p_val, `effect size` = effect_size)

plot_circlePlot(plot_type = "LOPC_cSV1_high",res_fdr,height = 5,width = 3,outFileName = "LOPC_cSV1_high_co_occurrence_LOPC_cSV1_high_n_non_cSV1_high.pdf", adjust_dots_y_pos = .7)




# get summary table of sample counts with high/low cSV1 in EOPC/LOPC
EO_LO_cSV1_status_table <- data.frame(age_group = c("EOPC", "LOPC"),
           non_cSV1_high = c((sig_exposure %>% filter(LOPC == 0 & cSV1_status == 0) %>% nrow()),
                        (sig_exposure %>% filter(LOPC == 1 & cSV1_status == 0) %>% nrow())),
           cSV1_high = c(sig_exposure %>% filter(LOPC == 0 & cSV1_status == 1) %>% nrow(),
                       (sig_exposure %>% filter(LOPC == 1 & cSV1_status == 1) %>% nrow())))


fisher.test(as.matrix(EO_LO_cSV1_status_table[,2:3]))

pdf(file = "/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/complex_signatures_EOPC_LOPC/age_group_cSV_status_table.pdf", height = 2, width = 4)
grid.table(EO_LO_cSV1_status_table, rows=NULL)
dev.off()

EO_LO_cSV1_status_plot <- EO_LO_cSV1_status_table %>% gather(key= `cSV status`, value = sample_count, -age_group)


# reformat cSV status values
EO_LO_cSV1_status_plot[EO_LO_cSV1_status_plot$`cSV status` == "non_cSV1_high", "cSV status"] <- "non cSV1 high"
EO_LO_cSV1_status_plot[EO_LO_cSV1_status_plot$`cSV status` == "cSV1_high", "cSV status"] <- "cSV1 high"

EO_LO_cSV1_status_plot$`cSV status` <- factor(EO_LO_cSV1_status_plot$`cSV status`, levels = c("non cSV1 high","cSV1 high"))

ggplot(data=EO_LO_cSV1_status_plot, aes(x=age_group, y=sample_count, fill=`cSV status`)) +
  geom_bar(stat="identity", position=position_dodge()) + theme_classic() +
  scale_fill_manual(values=c("grey", "black")) + xlab("Age group") + ylab("Sample count")
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/complex_signatures_EOPC_LOPC/age_group_cSV_status_barplot.pdf", height = 3, width = 5)





#### enrichment of EOPC/LOPC in signature clusters
sig_exposure <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE) %>% dplyr::select(WGS_AssayID, cSV_sig_1_scaled:cSV_sig_6_scaled, max.clust_activity)

# convert cols to numeric
sig_exposure$cSV_sig_1_scaled <- as.numeric(sig_exposure$cSV_sig_1_scaled)
sig_exposure$cSV_sig_2_scaled <- as.numeric(sig_exposure$cSV_sig_2_scaled)
sig_exposure$cSV_sig_3_scaled <- as.numeric(sig_exposure$cSV_sig_3_scaled)
sig_exposure$cSV_sig_4_scaled <- as.numeric(sig_exposure$cSV_sig_4_scaled)
sig_exposure$cSV_sig_5_scaled <- as.numeric(sig_exposure$cSV_sig_5_scaled)
sig_exposure$cSV_sig_6_scaled <- as.numeric(sig_exposure$cSV_sig_6_scaled)

sig_exposure <- sig_exposure[complete.cases(sig_exposure),]
sig_exposure <- sig_exposure[sig_exposure$max.clust_activity != "",]

# label LOPC subset of the sig exposure data
sig_exposure$LOPC <- NA
sig_exposure$LOPC <- ifelse(sig_exposure$WGS_AssayID %in% unique(cSV_LOPC$tumour),1,sig_exposure$LOPC)
sig_exposure$LOPC <- ifelse(sig_exposure$WGS_AssayID %in% unique(cSV_EOPC$tumour),0,sig_exposure$LOPC)

# filter: remove samples with NA in age_group
sig_exposure <- sig_exposure %>% filter(!is.na(LOPC))


# reformat for plotting
EOPC_LOPC_cluster_plot <- sig_exposure %>% group_by(max.clust_activity) %>% summarise(LOPC_count = sum(LOPC == 1), EOPC_count = sum(LOPC == 0)) %>%
  gather(key = age_group, value = sample_count,-max.clust_activity)
EOPC_LOPC_cluster_plot$age_group <- ifelse(EOPC_LOPC_cluster_plot$age_group == "LOPC_count", "LOPC","EOPC")
EOPC_LOPC_cluster_plot$max.clust_activity <- factor(EOPC_LOPC_cluster_plot$max.clust_activity)


ggplot(data=EOPC_LOPC_cluster_plot, aes(x=max.clust_activity, y=sample_count, fill=age_group)) +
  geom_bar(stat="identity", position=position_dodge()) + theme_classic() + xlab("Cluster") + ylab("Sample count") +
  scale_fill_manual(values=c("lightblue", "navy"))


ggplot(data=EOPC_LOPC_cluster_plot, aes(x=age_group, y=sample_count, fill=max.clust_activity)) +
  geom_bar(stat="identity", position = "fill") + theme_classic() + xlab("Age group") + ylab("Sample proportion") +
  scale_fill_manual(values = c("#377eb8","pink","chartreuse3","#6a3d9a","darkorange2","blue","#4daf4a","#e41a1c"))
ggsave("/Users/gdn417/Documents/PhD/PPCG/cSV/results/plots/complex_signatures_EOPC_LOPC/EOPC_LOPC_sig_cluster_prop.pdf", height = 3, width = 3.5)



# fisher's exact test for EOPC / LOPC in all clusters
fisher_test <- setNames(data.frame(matrix(ncol = 3, nrow = 0)), c("max.clust_activity", "p_value", "effect_size"))
clusters <- unique(sig_exposure$max.clust_activity)
for(i in 1:length(clusters)){
  
  # get contingency table
  fisher_test_tmp <- fisher.test(matrix(c(sig_exposure %>% filter(LOPC == 1 & max.clust_activity == clusters[i]) %>% count() %>% pull(),
  sig_exposure %>% filter(LOPC == 0 & max.clust_activity == clusters[i]) %>% count() %>% pull(),
  sig_exposure %>% filter(LOPC == 1 & max.clust_activity != clusters[i]) %>% count() %>% pull(),
  sig_exposure %>% filter(LOPC == 0 & max.clust_activity != clusters[i]) %>% count() %>% pull()), ncol=2))
  
  fisher_test <- rbind(fisher_test,data.frame(max.clust_activity = clusters[i],
  p_value = fisher_test_tmp$p.value,
  effect_size = unname(fisher_test_tmp$estimate)))
}
fisher_test$fdr <- p.adjust(fisher_test$p_value, method = "fdr")



####################################
# stats for text in article:
####################################
sig_exposure <- PPCG_feature_chart %>% filter(selected_one_primary_per_donor == TRUE) %>% dplyr::select(WGS_AssayID, cSV_sig_1_scaled:cSV_sig_6_scaled, ETS)

# convert cols to numeric
sig_exposure$cSV_sig_1_scaled <- as.numeric(sig_exposure$cSV_sig_1_scaled)
sig_exposure$cSV_sig_2_scaled <- as.numeric(sig_exposure$cSV_sig_2_scaled)
sig_exposure$cSV_sig_3_scaled <- as.numeric(sig_exposure$cSV_sig_3_scaled)
sig_exposure$cSV_sig_4_scaled <- as.numeric(sig_exposure$cSV_sig_4_scaled)
sig_exposure$cSV_sig_5_scaled <- as.numeric(sig_exposure$cSV_sig_5_scaled)
sig_exposure$cSV_sig_6_scaled <- as.numeric(sig_exposure$cSV_sig_6_scaled)

sig_exposure <- sig_exposure[complete.cases(sig_exposure),]

# label cSV1 hi and lo
sig_exposure$cSV1_high <- ifelse(sig_exposure$cSV_sig_1_scaled >= unname(quantile(sig_exposure$cSV_sig_1_scaled)[4]), 1,0)
sig_exposure$cSV1_low <- ifelse(sig_exposure$cSV_sig_1_scaled <= unname(quantile(sig_exposure$cSV_sig_1_scaled)[2]), 1,0)


# convert ETS values TRUE/FALSE --> 1/0
sig_exposure$ETS <- ifelse(sig_exposure$ETS == TRUE,1,0)


# get SPOP from mutationHits_KeyCancerGenes
sig_exposure <- sig_exposure %>% left_join(mutationHits_KeyCancerGenes %>% dplyr::select(sample,SPOP), by = c("WGS_AssayID" = "sample"))


# number of patients with cSV1 hi vs lo
sig_exposure %>% filter(cSV1_high == 1) %>% nrow()
sig_exposure %>% filter(cSV1_low == 1) %>% nrow()

# number of patients with ETS in cSV1 hi vs lo
sig_exposure %>% filter(cSV1_high == 1 & ETS == 1) %>% nrow()
sig_exposure %>% filter(cSV1_low == 1 & ETS == 1) %>% nrow()

# number of patients with SPOP in cSV1 hi vs lo
sig_exposure %>% filter(cSV1_high == 1 & SPOP == 1) %>% nrow()
sig_exposure %>% filter(cSV1_low == 1 & SPOP == 1) %>% nrow()






