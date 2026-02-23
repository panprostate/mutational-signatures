################################################################################
# Get clinical data from TCGA & HMF prostate cancers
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

### FUNCTIONS

get_bcr <- function(xml_obj){
    days_to_last_followup <- ifelse(length(xml_obj$tcga_bcr$patient$days_to_last_followup)==1,
                                    as.numeric(xml_obj$tcga_bcr$patient$days_to_last_followup[[1]]),
                                    NA)
    days_to_death <- ifelse(length(xml_obj$tcga_bcr$patient$days_to_death),
                            as.numeric(xml_obj$tcga_bcr$patient$days_to_death[[1]]),
                            NA)
    days_to_bcr <- ifelse(length(xml_obj$tcga_bcr$patient$days_to_first_biochemical_recurrence),
                          as.numeric(xml_obj$tcga_bcr$patient$days_to_first_biochemical_recurrence[[1]]),
                          NA)
    drug_nodes <- xml_obj$tcga_bcr$patient$drugs
    if(length(drug_nodes)>0){
        names(drug_nodes) <- paste0(names(drug_nodes), 1:length(names(drug_nodes)))
        last_drug_treatment_day <- unlist(lapply(drug_nodes, function(x) as.numeric(unlist(x$days_to_drug_therapy_end))))
        if(length(last_drug_treatment_day)>0){
            last_drug_treatment_day <- max(last_drug_treatment_day)
        }else{
            last_drug_treatment_day <- NA
        }
    }else{
        last_drug_treatment_day <- NA
    }
    last_date_vec <- c(days_to_last_followup, days_to_death, days_to_bcr, last_drug_treatment_day)
    names(last_date_vec) <- c('Last followup', 'Death', 'Biochemical recurrence','End of last treatment')
    if(all(is.na(last_date_vec))){
        bcr <- NA
        names(bcr) <- 'No event'
    }else if(!is.na(last_date_vec[3])){
        bcr <- last_date_vec[3]
        names(bcr) <- 'Biochemical recurrence'
    }else{
        bcr <- max(last_date_vec, na.rm = T)
        names(bcr) <- sort(paste(names(which(last_date_vec==bcr)), collapse='/'))
        if(bcr==0){
            bcr <- NA
            names(bcr) <- 'No event'
        }
    }
    bcr
}

get_os <- function(xml_obj){
    days_to_last_followup <- ifelse(length(xml_obj$tcga_bcr$patient$days_to_last_followup)==1,
                                    as.numeric(xml_obj$tcga_bcr$patient$days_to_last_followup[[1]]),
                                    NA)
    days_to_death <- ifelse(length(xml_obj$tcga_bcr$patient$days_to_death),
                            as.numeric(xml_obj$tcga_bcr$patient$days_to_death[[1]]),
                            NA)
    last_date_vec <- c(days_to_last_followup, days_to_death)
    names(last_date_vec) <- c('Last followup', 'Death')
    if(all(is.na(last_date_vec))){
        os <- NA
        names(os) <- 'No event'
    }else if(!is.na(last_date_vec[2])){
        os <- last_date_vec[2]
        names(os) <- 'Death'
    }else{
        os <- max(last_date_vec, na.rm = T)
        names(os) <- sort(paste(names(which(last_date_vec==os)), collapse='/'))
        if(os==0){
            os <- NA
            names(os) <- 'No event'
        }
    }
    os
}

get_clin_stage <- function(xml_obj){
    ifelse(length(xml_obj$tcga_bcr$patient$stage_event$clinical_stage)==1,
           xml_obj$tcga_bcr$patient$stage_event$clinical_stage[[1]],
           NA)
}

get_path_stage <- function(xml_obj){    
    ifelse(length(xml_obj$tcga_bcr$patient$stage_event$pathologic_stage)==1,
           xml_obj$tcga_bcr$patient$stage_event$pathologic_stage[[1]],
           NA)
}

get_gleson_score <- function(xml_obj){     
    ifelse(length(xml_obj$tcga_bcr$patient$stage_event$gleason_grading$gleason_score)==1,
           xml_obj$tcga_bcr$patient$stage_event$gleason_grading$gleason_score[[1]],
           NA)
}

get_psa <- function(xml_obj){     
    ifelse(length(xml_obj$tcga_bcr$patient$stage_event$psa$psa_value)==1,
           xml_obj$tcga_bcr$patient$stage_event$psa$psa_value[[1]],
           NA)
}

get_age <- function(xml_obj){
    age_days <- ifelse(length(xml_obj$tcga_bcr$patient$days_to_birth)==1,
                       as.numeric(xml_obj$tcga_bcr$patient$days_to_birth)*-1,
                       NA)
    round(age_days/365)
}

parse_drugs <- function(xml_obj, drug_names){
    drugs_nodeset <- xml_obj$tcga_bcr$patient$drugs
    barcode <- xml_obj$tcga_bcr$patient$bcr_patient_barcode[[1]]
    drug_df <- data.frame(bcr_patient_barcode=character(),
                          drug_name=character(),
                          days_to_start=numeric(),
                          days_to_end=numeric(),
                          cycles=numeric())
    if(length(drugs_nodeset)){
        names(drugs_nodeset) <- paste0(names(drugs_nodeset), 1:length(names(drugs_nodeset)))
        for(i in 1:length(drugs_nodeset)){
            drug_name <- tolower(ifelse(length(drugs_nodeset[[i]]$drug_name),
                                        drugs_nodeset[[i]]$drug_name[[1]],
                                        ""))
            drug_name <- gsub(' ', '', drug_name)
            drug_name <- unlist(strsplit(drug_name,'[/&,+]'))
            if(length(drug_name)){
                # for(j in 1:length(drug_name)){
                #     if(drug_name[j] %in% drug_names$input_name){
                #         drug_name[j] <- drug_names$standardised[drug_names$input_name==drug_name[j]]
                #     }
                # }
                days_to_start <- ifelse(length(drugs_nodeset[[i]]$days_to_drug_therapy_start)==1,
                                        as.numeric(drugs_nodeset[[i]]$days_to_drug_therapy_start[[1]]),
                                        NA)
                days_to_end <- ifelse(length(drugs_nodeset[[i]]$days_to_drug_therapy_end)==1,
                                      as.numeric(drugs_nodeset[[i]]$days_to_drug_therapy_end[[1]]),
                                      NA)
                cycles <- ifelse(length(drugs_nodeset[[i]]$number_cycles)==1,
                                 as.numeric(drugs_nodeset[[i]]$number_cycles[[1]]),
                                 NA)
                temp_df <- data.frame(bcr_patient_barcode=barcode,
                                      drug_name=drug_name,
                                      days_to_start=days_to_start,
                                      days_to_end=days_to_end,
                                      cycles=cycles)
                drug_df <- rbind(drug_df, temp_df)
            }
        }
        drug_df <- drug_df %>% arrange(days_to_start)
        as.data.frame(collapse_treatments(drug_df))
    }else{
        drug_df
    }
}

collapse_treatments <- function(drug_df){
    drug_df <- drug_df %>%
        group_by(bcr_patient_barcode, days_to_start, days_to_end) %>%
        summarise(drug_name=paste(sort(unique(drug_name)),collapse='/'),
                  cycles=min(cycles))
    drug_df$treatment_line <- rank(drug_df$days_to_start)
    drug_df
}

################### HMF PROSTATE ###############################################
# Input files need to be requested in HMF: https://hartwigmedical.github.io/documentation/data-access-request-guide.html
# Once downloaded, hmf files should be included in the input_data folder

### LOAD FILES
metadata <- read_delim(file.path(INPUT_DIR, "HMF/metadata.tsv"),
                       delim = "\t",
                       escape_double = FALSE,
                       trim_ws = TRUE)
metadata$patientIdentifier <- gsub('TI*V*$', '', metadata$sampleId, perl=TRUE)

treatment_responses_data <- readRDS(file.path(INPUT_DIR, 'HMF/HMF_clinical_data.RDS')) #this file contains drugs, treatment lines, TTFs, treatment lengths,... for all HMF cases

hmf_segments <- rbind(readRDS(file.path(INPUT_DIR, 'HMF/hmf_all_segs_cin_samps.rds')),
                      readRDS(file.path(INPUT_DIR, 'HMF/hmf_all_segs_nocin_samps.rds')))

# Select only prostate cancers
treatment_responses_data=treatment_responses_data[treatment_responses_data$patientIdentifier%in%metadata$patientIdentifier[metadata$primaryTumorLocation=="Prostate"],]
hmf_segments=hmf_segments[hmf_segments$sample%in%metadata$sampleId[metadata$primaryTumorLocation=="Prostate"],]


# Estimate timing prior metastasis
# This is not ideal since the starting point is the first date of treatment pre-biopsy...
# I use the first date available pre-biopsy treatment & the biopsyDate to compute this
treatment_responses_data$first_biopsyDate=NA
treatment_responses_data$metastasis_time=NA

for(i in unique(treatment_responses_data$patientIdentifier)){
    treat_df <- treatment_responses_data %>% filter(patientIdentifier==i)
    first_date <- as.Date(min(treat_df$startDate))
    biopsy_date <- min(metadata$biopsyDate[metadata$patientIdentifier==i])
    TTM <- as.numeric(as.Date(biopsy_date) - first_date)
    treatment_responses_data$first_biopsyDate[treatment_responses_data$patientIdentifier==i]=biopsy_date
    treatment_responses_data$metastasis_time[treatment_responses_data$patientIdentifier==i]=TTM
}

# Select patients that have info prior biopsy (TTM>0)
treatment_responses_data=treatment_responses_data[treatment_responses_data$metastasis_time>0,]
length(unique(treatment_responses_data$patientIdentifier)) # 274 patients

dat=treatment_responses_data[!duplicated(treatment_responses_data$patientIdentifier),]
png(file.path(OUTPUT_DIR,"/Density_time_to_metastasis_HMF-Prostate.png"),width = 4, height = 3, units = "in", res = 300)
print(ggplot(dat, aes(x=metastasis_time))+geom_density() + labs(title = "HMF-Prostate with TTMet>0 (n=274/307)", subtitle = "TTMet = biopsy date - first pre-drug date"))
dev.off()

# Get the sampleID => first metastasis available for these patients => to quantify signatures for validation!
treatment_responses_data$biopsyID=NA

for(i in unique(treatment_responses_data$patientIdentifier)){
    samples_ids <- metadata$sampleId[metadata$patientIdentifier==i]
    if(length(samples_ids)>1){
        temp <- metadata[metadata$sampleId%in%samples_ids,] 
        samples_ids <- temp$sampleId[temp$biopsyDate==min(temp$biopsyDate)]
    }
    treatment_responses_data$biopsyID[treatment_responses_data$patientIdentifier==i]=samples_ids
}
list_of_biopsies=treatment_responses_data[!duplicated(treatment_responses_data$patientIdentifier),c(1,3,14)]

# Do we have copy number profile?
list_of_biopsies$copynumber=NA
for(i in unique(list_of_biopsies$biopsyID)){
    cnv=ifelse(i %in% hmf_segments$sample, TRUE,FALSE)
    list_of_biopsies$copynumber[list_of_biopsies$biopsyID==i]=cnv
}
write.table(list_of_biopsies,file.path(INPUT_DIR,"HMF/list_of_biopsies_hmf.txt"), col.names = T, row.names = F, sep = "\t", quote = F)

# Add patient metadata and save
hmf_metadata <- fread(file.path(INPUT_DIR, 'HMF/hmf_metadata.tsv')) #download from HMF
hmf_metadata$patientIdentifier <- gsub('TI*V*$', '', hmf_metadata$sampleId, perl=TRUE)
hmf_metadata <- hmf_metadata %>%
    mutate(dup=duplicated(patientIdentifier),
           age=as.numeric(substr(biopsyDate, 1, 4)) - as.numeric(birthYear)) %>%
    filter(!dup) %>%
    dplyr::select(patientIdentifier, gender, biopsySite, age)

hmf_clinical_data=left_join(treatment_responses_data,hmf_metadata,by="patientIdentifier")
hmf_clinical_data$censoring=1
write.table(hmf_clinical_data,file.path(INPUT_DIR,"HMF/hmf_prad_clinical_data.txt"), col.names = T, row.names = F, sep = "\t", quote = F)

#save hmf-prostate segment table
hmf_segments=hmf_segments[hmf_segments$sample%in%list_of_biopsies$biopsyID,]
saveRDS(hmf_segments,file.path(INPUT_DIR,"HMF/hmf_prostate_segments.rds"))


################### TCGA PROSTATE ###############################################
# XLMS files with clinical data can be downloaded from GenomicDataCommons
# Once downloaded, XLMS files should be included in the input_data folder

### LOAD FILES
tcga_prad_wgs <- read_delim(file.path(INPUT_DIR, "TCGA/gdc_tcga_prad_wgs_sample_sheet.2025-05-30.tsv"), #samples with WGS data (part of PCAWG/ICGC)
                            delim = "\t",
                            escape_double = FALSE,
                            trim_ws = TRUE)

xml_paths <- list.files(file.path(INPUT_DIR, 'TCGA/TCGA_XMLs/PRAD'), full.names=TRUE)

tcga_segments <- rbind(readRDS(file.path(INPUT_DIR, 'TCGA/0_TCGA_Segments_dCIN.rds')),
                       readRDS(file.path(INPUT_DIR, 'TCGA/0_TCGA_Segments_noCIN.rds')))

# Extract clinical data
tcga_clinical_data <- c()
for(i in xml_paths){
    print(strsplit(basename(i), '.', fixed=T)[[1]][3])
    # Load xml
    clin_xml <- xml2::as_list(read_xml(i))
    # Get BCR survival data
    bcr <- get_bcr(clin_xml)
    # Get OS 
    os <- get_os(clin_xml)
    # Get other covariates
    gleason_score <- get_gleson_score(clin_xml)
    psa <- get_psa(clin_xml)
    age <- get_age(clin_xml)
    # Make results df
    clin_df <- data.frame(bcr_patient_barcode=clin_xml$tcga_bcr$patient$bcr_patient_barcode[[1]],
                          days_to_bcr=unname(bcr),
                          reason_days_to_bcr=names(bcr),
                          days_os=unname(os),
                          reason_os=names(os),
                          gleason_score=gleason_score,
                          psa=as.numeric(psa),
                          age=age)
    tcga_clinical_data <- rbind(tcga_clinical_data, clin_df)
}
tcga_clinical_data$censoring <- ifelse(tcga_clinical_data$reason_days_to_bcr%in%c("Biochemical recurrence","Death"), 1, 0)
tcga_clinical_data$reason_os <- ifelse(tcga_clinical_data$reason_os%in%c("Death"), 1, 0)
table(tcga_clinical_data$reason_days_to_bcr)
table(tcga_clinical_data$reason_os)

# Samples with WGS data
tcga_clinical_data_wgs=tcga_clinical_data[tcga_clinical_data$bcr_patient_barcode%in%tcga_prad_wgs$`Case ID`,] #414 samples
table(tcga_clinical_data_wgs$censoring) #414 with info
table(tcga_clinical_data_wgs$gleason_score) #414 with info
table(tcga_clinical_data_wgs$psa) #367 with info
table(tcga_clinical_data_wgs$age) #403 with info
write.table(tcga_clinical_data_wgs,file.path(INPUT_DIR,"TCGA/tcga_prad_wgs_clinical_data.txt"), col.names = T, row.names = F, sep = "\t", quote = F)

# # Get treatment information => not enough data for biomarker trials
# tcga_drug_data <- c()
# for(i in xml_paths){
#     print(strsplit(basename(i), '.', fixed=T)[[1]][3])
#     # Load xml
#     clin_xml <- xml2::as_list(read_xml(i))
#     # Get therapy info
#     drug_df <- parse_drugs(clin_xml)
#     # Output
#     tcga_drug_data <- rbind(tcga_drug_data, drug_df)
# }
# length(unique(tcga_drug_data$bcr_patient_barcode)) #72 patients only
# length(unique(tcga_drug_data$bcr_patient_barcode[tcga_drug_data$bcr_patient_barcode%in%tcga_segments$sample])) #51/72 patients with clinical data
# table(tcga_drug_data$drug_name[tcga_drug_data$bcr_patient_barcode%in%tcga_segments$sample]) #casodex=23 (ADT) & lupron=18 (LHRH)


# Do we have copy number profile?
# Create a segment table for tcga-prad
tcga_segments=tcga_segments[tcga_segments$sample%in%tcga_prad_wgs$`Case ID`,]
length(unique(tcga_segments$sample)) #344 samples

# Resque profiles that we have from pcawg calls
pcawg_segments <- rbind(readRDS(file.path(INPUT_DIR, 'PCAWG/pcawg_all_segs_cin_samps_pcawg.rds')),
                        readRDS(file.path(INPUT_DIR, 'PCAWG/pcawg_all_segs_nocin_samps_pcawg.rds')))
pcawg_meta <- read_delim(file.path(INPUT_DIR, "PCAWG/PCAWG_summary_table_combined_annotations_v4.txt"),
                         delim = "\t",
                         escape_double = FALSE,
                         trim_ws = TRUE)
pcawg_meta=pcawg_meta[pcawg_meta$cancer_type=="PRAD",] #492 samples in PCAWG & TCGA
pcawg_meta=pcawg_meta[!is.na(pcawg_meta$tcga_donor_barcode),] #19 
tcga_samps=pcawg_meta$tcga_donor_barcode[!pcawg_meta$tcga_donor_barcode%in%tcga_segments$sample] #4 are not in the TCGA segments table => "TCGA-HC-7744" "TCGA-HC-8258" "TCGA-HC-7740" "TCGA-G9-6365"
pcawg_samps=pcawg_meta$samplename[pcawg_meta$tcga_donor_barcode%in%tcga_samps]
pcawg_segments=pcawg_segments[pcawg_segments$sample%in%pcawg_samps,]
# Chain names to tcga ids
pcawg_segments$sample=pcawg_meta$tcga_donor_barcode[match(pcawg_segments$sample,pcawg_meta$samplename)]

# Join segment tables
tcga_prad_segments=rbind(tcga_segments,pcawg_segments)
saveRDS(tcga_prad_segments,file.path(INPUT_DIR,"TCGA/tcga_prad_wgs_segments.rds")) #348 samples with available copy number profile

# Annotate if copy number is available
# & add purity/ploidy
tcga_meta=readRDS(file.path(INPUT_DIR, 'TCGA/Metadata_TCGA_ASCAT_penalty70.rds'))
tcga_meta=tcga_meta[tcga_meta$name%in%tcga_prad_wgs$`Case ID`,c(1,8:9)]
pcawg_meta=pcawg_meta[pcawg_meta$tcga_donor_barcode%in%c("TCGA-HC-7744","TCGA-HC-8258","TCGA-HC-7740","TCGA-G9-6365"),c(39,4:5)]
tcga_meta=tcga_meta[!tcga_meta$name%in%c("TCGA-HC-7744","TCGA-HC-8258","TCGA-HC-7740","TCGA-G9-6365"),]
colnames(pcawg_meta)[1]="Case ID"
colnames(tcga_meta)[1]="Case ID"
tcga_meta=rbind(tcga_meta,pcawg_meta)

tcga_prad_wgs$copynumber=NA
tcga_prad_wgs$purity=NA
tcga_prad_wgs$ploidy=NA
for(i in unique(tcga_prad_wgs$`Case ID`)){
    cnv=ifelse(i %in% tcga_prad_segments$sample, TRUE,FALSE)
    tcga_prad_wgs$copynumber[tcga_prad_wgs$`Case ID`==i & tcga_prad_wgs$`Tissue Type`=="Tumor"]=cnv
    if(cnv){
        tcga_prad_wgs$purity[tcga_prad_wgs$`Case ID`==i & tcga_prad_wgs$`Tissue Type`=="Tumor"]=tcga_meta$purity[tcga_meta$`Case ID`==i]
        tcga_prad_wgs$ploidy[tcga_prad_wgs$`Case ID`==i & tcga_prad_wgs$`Tissue Type`=="Tumor"]=tcga_meta$ploidy[tcga_meta$`Case ID`==i]
    }
}
write.table(tcga_prad_wgs,file.path(INPUT_DIR,"TCGA/list_of_tcga_prad_wgs.txt"), col.names = T, row.names = F, sep = "\t", quote = F)

