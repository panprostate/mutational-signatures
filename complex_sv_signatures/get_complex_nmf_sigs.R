rm(list=ls())
options(scipen=999)
library(tibble)
library(tidyverse)
library(stringr)
library(NMF)
library(reshape2)
library(rtracklayer)

## command arguments
args <- commandArgs(trailingOnly = TRUE)


complex_sv_path <- args[1]
replicating_timing_path <- args[2]
metadata_path <- args[3]
ARBS_T_path <- args[4]
fragileSite_path <- args[5]


output_path <- args[6]

if(args[7] == "uniquePatients"){ # DEPRECATED (always use allSamples)
    uniquePatients <- TRUE
}
if(args[7] == "allSamples"){ 
    uniquePatients <- FALSE
}

if(args[8] == "useARBS"){
    useARBS <- TRUE
}
if(args[8] == "noARBS"){
    useARBS <- FALSE
}

if(args[9] == "useCT"){
    useCT <- TRUE
}
if(args[9] == "noCT"){
    useCT <- FALSE
}

if(args[10] == "optimalSigs"){
    use_optimal_nr_of_sigs <- TRUE
    max_sigs <- as.numeric(args[11])
    iterations <- as.numeric(args[12])
}
if(args[10] == "manualSigs"){
    use_optimal_nr_of_sigs <- FALSE
    manual_sigs <- as.numeric(args[11])
}



print(paste0("Use optimal number of signatures: ", use_optimal_nr_of_sigs))
print(paste0("Use unique patients: ", uniquePatients))
print(paste0("Use ARBS data: ", useARBS))
print(paste0("Use chromothripsis data: ", useCT))

rm_duplicated_patient_samples <- function(inputData, metadata){
    #
    # This function removes duplicated patient samples (only include one sector sample for a given patient)
    #
    
    
    
    unique_patients_samplesIDs <- data.frame(sampleID = inputData, patientID = NA, stringsAsFactors = FALSE)
    for(i in 1:nrow(unique_patients_samplesIDs)){
        
        if(length(metadata[grepl(unique_patients_samplesIDs[i,"sampleID"], metadata$tumor_wgs_aliquot_id),"donor_unique_id"]) > 0){ # ensure that there exists a donor_unique_id for the given sample in metadata
            
            unique_patients_samplesIDs[i,"patientID"] <- metadata[grepl(unique_patients_samplesIDs[i, "sampleID"], metadata$tumor_wgs_aliquot_id),"donor_unique_id"]
        }
    }
    
    unique_patients_samplesIDs <- unique_patients_samplesIDs[!duplicated(unique_patients_samplesIDs$patientID),]
    
    # remove all samples where we could not find the corresponding patientID info in metadata
    unique_patients_samplesIDs <- unique_patients_samplesIDs[!is.na(unique_patients_samplesIDs$patientID),]
    
    
    inputData <- inputData[inputData %in% unique_patients_samplesIDs$sampleID]
    
    return(inputData)
}


getAvgTempInsertionSize <- function(classData){
    # 2 if checks:
    
    # 1: if the closest read to the viewpoint already has a distance calculated, then the viewpoint gets the value NA (no template insertion)
    
    # 2a: if the closest read for the viewpoint also has that viewpoint as the closest read, then this is a pair (template insertion). Calculate this distance and set it to the pair.
    
    # 2b: if the closest checked read for a given viewpoint have a closer read than the viewpoint then this read found is a pair (template insertion) with the checked read. Calculate the distance and set it to the pair.
    
    
    #### convert selected bridge to data frame
    reads <- data.frame(matrix(nrow = 2*nrow(classData), ncol = 6))
    names(reads) <- c("id", "chr", "position", "strand", "distance", "closest_read")
    row_count <- 1
    for(i in 1:nrow(classData)){
        for(j in 1:2){
            id = paste0(i,"_",j)
            chr = ifelse(j == 1, classData[i, "V1"], classData[i, "V4"])
            position = classData[i,(10+j)]
            strand = classData[i,(8+j)]
            reads[row_count,] <- t(c(id = id, chr = chr, position = position, strand = strand, distance = NA, closest_read = NA))
            row_count <- row_count + 1 
        }
    }
    reads$position <- as.numeric(reads$position)
    
    # for a viewpoint (read of interst) calculate distance to all other reads (in other read pairs) that has orientation towards the viewpoint
    read_subset_list <- vector(mode = "list", length = 2*nrow(classData))
    list_index <- 1
    for(i in 1:nrow(classData)){
        for(j in 1:2){
            viewpoint <- reads[reads$id == paste0(i,"_",j),] # viewpoint
            read_subset <- reads[!grepl(paste0("^",i),reads$id),] # reads to be distance checked (reads that are not part of the viewpoint read pair)
            names(read_subset)[6] <- "viewpoint"
            for(k in 1:nrow(read_subset)){
                if( ((viewpoint$strand == "+" & read_subset[k,"strand"] == "-" & viewpoint$position >= read_subset[k,"position"]) | (viewpoint$strand == "-" & read_subset[k,"strand"] == "+" & viewpoint$position <= read_subset[k,"position"])) & viewpoint$chr == read_subset[k,"chr"]){
                    
                    read_subset[k,"distance"] <- abs(read_subset[k,"position"] - viewpoint$position)
                    read_subset[k,"viewpoint"] <- viewpoint$id
                    
                }
            }
            read_subset_list[[list_index]] <- read_subset
            names(read_subset_list)[list_index] <- viewpoint$id
            list_index <- list_index + 1
            
        }
        
    }
    
    for(i in 1:length(read_subset_list)){
        
        #### check if min distance read also has viewpoint as the closest read (change viewpoint to min distance read and check if the former viewpoint is the closest read)
        # look-up closest read to min distance read of viewpoint
        stayAtViewpoint <- TRUE
        
        while(any(!is.na(read_subset_list[[i]]$distance)) & stayAtViewpoint){ # check if the viewpoint had any hits with other pairs before continuing
            min_read <- read_subset_list[[names(read_subset_list)[i]]][which.min(read_subset_list[[names(read_subset_list)[i]]]$distance),]
            if(is.na(reads[reads$id == min_read$viewpoint,"closest_read"])){
                if(read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"id"] == min_read$viewpoint){ # check if the min_dist_read also has the viewpoint as the closest read
                    
                    #### assign to reads if both viewpoint and min dist read both have each other as the min distance read (they are a pair)
                    reads[reads$id == min_read$viewpoint,"closest_read"] <- min_read$id
                    reads[reads$id == min_read$viewpoint,"distance"] <- min_read$distance
                    
                    reads[reads$id == min_read$id,"closest_read"] <- min_read$viewpoint
                    reads[reads$id == min_read$id,"distance"] <- min_read$distance
                    
                    #### remove assigned pair from the read_subset_list
                    min_dist_read <- min_read$id
                    pair_min_dist_read <- read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"id"]
                    read_subset_list[[min_dist_read]][,c("viewpoint", "distance")] <- NA
                    read_subset_list[[pair_min_dist_read]][,c("viewpoint", "distance")] <- NA
                    
                    for(j in 1:length(read_subset_list)){
                        read_subset_list[[names(read_subset_list)[j]]][read_subset_list[[names(read_subset_list)[j]]]$id == min_dist_read,c("viewpoint", "distance")] <- NA
                        read_subset_list[[names(read_subset_list)[j]]][read_subset_list[[names(read_subset_list)[j]]]$id == pair_min_dist_read,c("viewpoint", "distance")] <- NA
                    }
                    
                    
                    stayAtViewpoint <- FALSE
                }
                else{
                    
                    #### assign the alternative pair in reads 
                    reads[reads$id == read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"id"],"closest_read"] <- read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"viewpoint"]
                    reads[reads$id == read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"id"],"distance"] <- read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"distance"]
                    
                    reads[reads$id == read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"viewpoint"],"closest_read"] <- read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"id"]
                    reads[reads$id == read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"viewpoint"],"distance"] <- read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"distance"]
                    
                    
                    #### remove assigned pair from the read_subset_list
                    min_dist_read <- min_read$id
                    pair_min_dist_read <- read_subset_list[[min_read$id]][which.min(read_subset_list[[min_read$id]]$distance),"id"]
                    
                    read_subset_list[[min_dist_read]][,c("viewpoint", "distance")] <- NA
                    read_subset_list[[pair_min_dist_read]][,c("viewpoint", "distance")] <- NA
                    
                    for(j in 1:length(read_subset_list)){
                        read_subset_list[[names(read_subset_list)[j]]][read_subset_list[[names(read_subset_list)[j]]]$id == min_dist_read,c("viewpoint", "distance")] <- NA
                        read_subset_list[[names(read_subset_list)[j]]][read_subset_list[[names(read_subset_list)[j]]]$id == pair_min_dist_read,c("viewpoint", "distance")] <- NA
                    }
                }
            }
        }
    }
    
    #### calculate median size of templated insertions
    # only collect sizes from of templated insertions non-redundant id rows (every template insertion size will occur twice in the read matrix)
    size <- NULL
    id_used <- NULL
    for(i in 1:nrow(reads)){
        if(!reads[i,"closest_read"] %in% id_used){
            size <- c(size, reads[i,"distance"])
            id_used <- c(id_used, reads[i,"id"])
        }
    }
    return(as.numeric(size)[!is.na(size)])
}




#########################################################
# load data
#########################################################
# for test purposes
#complex_sv_class <- as_tibble(read.table("/Users/gdn417/Documents/PhD/PPCG/cSV/data/cSVc_data/cSV_w_chromothripsis/PPCG_unique_primaries_complex_sv_w_CT.bedpe", sep = "\t", as.is = TRUE, header = TRUE)) # PPCG w/ chromothripsis
#complex_sv_class <- as_tibble(read.table("../../../../PPCG/cSV/data/PPCG_primaries_DE_AUS_CA_UK_cSVc_w_chromothripsis.bedpe", sep="\t", as.is = TRUE)) # PPCG w/ chromothripsis old
#replicationTiming <- read.table("../../../../PPCG/genomicFeatures/replicatonTiming/PPCG_unique_primaries_complex_sv_w_CT.GSE98730_LNCaP_WA_replTiming_hg19.txt", as.is = TRUE, header = TRUE)
#fragileSites <- read.table("../../../../PPCG/genomicFeatures/fragileSites/PPCG_unique_primaries_complex_sv_w_CT.majorFragileSites_yilong2020_hg19.txt", as.is = TRUE, header = TRUE)
#TARBS <- read.table("../../../../PPCG/genomicFeatures/ARBS/PPCG_unique_primaries_complex_sv_w_CT.TARBS_hg19.txt", as.is = TRUE, header = TRUE)
#NARBS <- read.table("../../../../PPCG/genomicFeatures/ARBS/PPCG_unique_primaries_complex_sv_w_CT.NARBS_hg19.txt", as.is = TRUE, header = TRUE)
#replicationTiming <- read.table("../../../../PPCG/genomicFeatures/replicatonTiming/PPCG_primaries_DE_AUS_CA_UK_cSVc.replication_timing.txt", as.is = TRUE, header = TRUE) # old
#fragileSites <- read.table("../../../../PPCG/genomicFeatures/fragileSites/PPCG_primaries_DE_AUS_CA_UK_cSVc.majorFragileSites_yilong2020.txt", as.is = TRUE, header = TRUE) # old
#TARBS <- read.table("../../../../PPCG/genomicFeatures/ARBS/PPCG_primaries_DE_AUS_CA_UK_cSVc.TARBS.txt", as.is = TRUE, header = TRUE) # old
#NARBS <- read.table("../../../../PPCG/genomicFeatures/ARBS/PPCG_primaries_DE_AUS_CA_UK_cSVc.NARBS.txt", as.is = TRUE, header = TRUE) # old


complex_sv_class <- as_tibble(read.table(complex_sv_path, sep = "\t", as.is = TRUE, header = TRUE))


replicationTiming <- read.table(replicating_timing_path, as.is = TRUE, header = TRUE)
fragileSites <- read.table(fragileSite_path, as.is = TRUE, header = TRUE)


if(useARBS){
    TARBS <- read.table(ARBS_T_path, as.is = TRUE, sep = "\t", header = TRUE)
}


# only use unique id's from data (for this run, we don't care about the different overllaping genes in rows with duplicated ids)
replicationTiming <- replicationTiming %>% distinct(id, .keep_all = TRUE)
fragileSites <- fragileSites %>% distinct(id, .keep_all = TRUE)

if(useARBS){
    TARBS <- TARBS %>% distinct(id, .keep_all = TRUE)
}


# preprocess complex sv data
complex_sv_class <- complex_sv_class %>%
  mutate(sampleID = tumour) # get sample ID

# get SV count per sample
SV_count_per_sample <- complex_sv_class %>% group_by(sampleID = tumour) %>% count(name = "sv_count")



#### join replicationTiming, fragileSites and ARBS data into complex SV data
complex_sv_class <- complex_sv_class %>% 
    left_join(replicationTiming %>% select(replTime_name_regionA1 = name_regionA1, replTime_dist_regionA1 = dist_regionA1, replTime_name_regionA2 = name_regionA2, replTime_dist_regionA2 = dist_regionA2,id), by = c("V7" = "id"))

complex_sv_class <- complex_sv_class %>% 
    left_join(fragileSites %>% select(fragileSite_name_regionA1 = name_regionA1, fragileSite_dist_regionA1 = dist_regionA1, fragileSite_name_regionA2 = name_regionA2, fragileSite_dist_regionA2 = dist_regionA2,id), by = c("V7" = "id"))

if(useARBS){
    complex_sv_class <- complex_sv_class %>% 
        left_join(TARBS %>% select(TARBS_name_regionA1 = name_regionA1, TARBS_dist_regionA1 = dist_regionA1, TARBS_name_regionA2 = name_regionA2, TARBS_dist_regionA2 = dist_regionA2,id), by = c("V7" = "id"))
}


if(FALSE){ # uniquePatient option is DEPRECATED
  if(uniquePatients){
    metadata <- read.table(metadata_path, sep = "\t", as.is = TRUE, header = TRUE)
  }
}



#### find all unique complex sv types & unique samples
complex_sv_types <- unique(str_split(pull(complex_sv_class %>% distinct(V18)), pattern = ":", simplify = TRUE)[,1])
samples <- pull(complex_sv_class %>% distinct(sampleID))


#### remove duplicated patient samples (only include one sector sample for a given patient)
if(FALSE){ # uniquePatient option is DEPRECATED
  if(uniquePatients){
    samples <- rm_duplicated_patient_samples(samples, metadata)
  }
}


# STRUCTURE

#1. & 2 del & dup is self explanatory

#3. In the trans part, we'll have:
# unbalanced: "inter"
# reciprocal: "chromoplexy_cycle:2"

#4. In the inversion part, we'll have:
#   Fold-back:"fb_then_fb" (after Yilong script: this seems to be also dup_trp_dup) & "fb"
#   Unbalanced: "inv"
#   reciprocal: "direct_inversion"

#5. In the Local 2-jump we'll have:
#   Dup-invDup: "inverted_duplication" (VERIFIED BY GRAPH IN YILONG PAPER)
#   Loss-invDup: "inversion_gain_loss" (VERIFIED BY GRAPH IN YILONG PAPER)
#   Dup-Trp-Dup: "dup_trp_dup"

#6. In the Trans plus, we'll have:
#   Split trans: maybe "unphased_size_2,unphased_size_2"
#   Trans + FB: "folback_transloc"
#   Trans + ins: "inv_shard_transloc" (VERIFIED BY GRAPH IN YILONG PAPER)
#   Trans + TD: "TD_after_unbal_transloc" (VERIFIED BY GRAPH IN YILONG PAPER, [not exactely the same graph, but it is still a translocation + tandem duplication])

#7. In the Templated insertions, we'll have:
#   bride: chromoplexy_cycle_plus_templated_insertions: [seems to be what Yilong writes in the mail]. (VERIFIED BY GRAPH IN YILONG PAPER)
#   cycle: "shard_cycle"
#   chain: "shard_chain"
#   

#8. In the Chromplexy, we'll have
#   Cplxy cycle: "chromoplexy_cycle" EXCEPT chromoplexy_cycle:2 (reciprocal translocations).
#   Cplxy chain: "chromoplexy_chain"


#### count for each sample the occurences of each complex SV classification type -> insert into mutation count data frame
print("Creating mutation count matrix ...")

get_td_del_counts <- function(svType, replType, sizeLeftBound, sizeRightBound){
    counts <- complex_sv_class %>% 
        group_by(sampleID) %>% 
        filter(V18 == svType & (V12 - V11 >= sizeLeftBound) & (V12 - V11 < sizeRightBound) & (replTime_name_regionA1 == replType | replTime_name_regionA2 == replType)) %>%
        count()
    
    return(counts)
}


#### get del size & replication timing counts
del_less_50kb_early <- get_td_del_counts("del", "early", 0, 50000) %>% 
    ungroup() %>% select(sampleID, del_less_50kb_early = n)

del_less_50kb_mid <- get_td_del_counts("del", "mid", 0, 50000) %>% 
    ungroup() %>% select(sampleID, del_less_50kb_mid = n)

del_less_50kb_late <- get_td_del_counts("del", "late", 0, 50000) %>% 
    ungroup() %>% select(sampleID, del_less_50kb_late = n)


del_less_500kb_early <- get_td_del_counts("del", "early", 50000, 500000) %>% 
    ungroup() %>% select(sampleID, del_less_500kb_early = n)

del_less_500kb_mid <- get_td_del_counts("del", "mid", 50000, 500000) %>% 
    ungroup() %>% select(sampleID, del_less_500kb_mid = n)

del_less_500kb_late <- get_td_del_counts("del", "late", 50000, 500000) %>% 
    ungroup() %>% select(sampleID, del_less_500kb_late = n)


del_less_5Mb_early <- get_td_del_counts("del", "early", 500000, 5000000) %>% 
    ungroup() %>% select(sampleID, del_less_5Mb_early = n)

del_less_5Mb_mid <- get_td_del_counts("del", "mid", 500000, 5000000) %>% 
    ungroup() %>% select(sampleID, del_less_5Mb_mid = n)

del_less_5Mb_late <- get_td_del_counts("del", "late", 500000, 5000000) %>% 
    ungroup() %>% select(sampleID, del_less_5Mb_late = n)

del_greater_5Mb <- complex_sv_class %>% 
    group_by(sampleID) %>% 
    filter(V18 == "del" & (V12 - V11 >= 5000000)) %>%
    count() %>% 
    ungroup() %>% select(sampleID, del_greater_5Mb = n)


#### get td size & replication timing counts
td_less_50kb_early <- get_td_del_counts("td", "early", 0, 50000) %>% 
    ungroup() %>% select(sampleID, td_less_50kb_early = n)

td_less_50kb_mid <- get_td_del_counts("td", "mid", 0, 50000) %>% 
    ungroup() %>% select(sampleID, td_less_50kb_mid = n)

td_less_50kb_late <- get_td_del_counts("td", "late", 0, 50000) %>% 
    ungroup() %>% select(sampleID, td_less_50kb_late = n)


td_less_500kb_early <- get_td_del_counts("td", "early", 50000, 500000) %>%
    ungroup() %>% select(sampleID, td_less_500kb_early = n)
    
td_less_500kb_mid <- get_td_del_counts("td", "mid", 50000, 500000) %>%
    ungroup() %>% select(sampleID, td_less_500kb_mid = n)
    
td_less_500kb_late <- get_td_del_counts("td", "late", 50000, 500000) %>% 
    ungroup() %>% select(sampleID, td_less_500kb_late = n)

    
td_less_5Mb_early <- get_td_del_counts("td", "early", 500000, 5000000) %>% 
    ungroup() %>% select(sampleID, td_less_5Mb_early = n)

td_less_5Mb_mid <- get_td_del_counts("td", "mid", 500000, 5000000) %>% 
    ungroup() %>% select(sampleID, td_less_5Mb_mid = n)
    
td_less_5Mb_late <- get_td_del_counts("td", "late", 500000, 5000000) %>% 
    ungroup() %>% select(sampleID, td_less_5Mb_late = n)

td_greater_5Mb <- complex_sv_class %>% 
    group_by(sampleID) %>% 
    filter(V18 == "td" & (V12 - V11 >=  5000000)) %>%
    count() %>% 
    ungroup() %>% select(sampleID, td_greater_5Mb = n)


# fragile sites del
del_fragileSite <- complex_sv_class %>%
    filter(V18 == "del" & ((fragileSite_name_regionA1 == "fragile_site" &
                abs(fragileSite_dist_regionA1) <= 5000) |
                (fragileSite_name_regionA2 == "fragile_site" &
                abs(fragileSite_dist_regionA2) <= 5000))) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, del_fragileSite = n)

# fragile sites td
td_fragileSite <- complex_sv_class %>%
    filter(V18 == "td" & ((fragileSite_name_regionA1 == "fragile_site" &
                abs(fragileSite_dist_regionA1) <= 5000) |
                (fragileSite_name_regionA2 == "fragile_site" &
                abs(fragileSite_dist_regionA2) <= 5000))) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, td_fragileSite = n)

    
#### get trans unbalanceed & trans reciprocal counts
trans_unbalanced <- complex_sv_class %>%
    group_by(sampleID) %>%
    filter(V18 == "inter") %>% count() %>% 
    ungroup() %>% select(sampleID, trans_unbalanced = n)

trans_reciprocal <- complex_sv_class %>%
    filter(V18 == "chromoplexy_cycle:2") %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, trans_reciprocal = n)

#### inversions 
inv_foldback <- complex_sv_class %>%
    filter(V18 == "fb_then_fb" |
           V18 == "fb") %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, inv_foldback = n)

inv_unbalanced <- complex_sv_class %>%
    filter(V18 == "inv") %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, inv_unbalanced = n)

get_binary_size_counts <- function(complex_sv_class, cSV_type, lessTrueFalse){
    res <- complex_sv_class %>%
        filter(V18 == cSV_type) %>%
        group_by(V13) %>% mutate(less_100000 = max(V12) - min(V11) < 100000) %>%
        filter(less_100000 == lessTrueFalse) %>%
        distinct(V13, .keep_all = TRUE) %>% 
        ungroup() %>% 
        group_by(sampleID) %>% count()
    return(res)
}

inv_reci_less_100kb <- get_binary_size_counts(complex_sv_class, "direct_inversion",lessTrueFalse = TRUE) %>% 
    ungroup() %>% select(sampleID, inv_reci_less_100kb = n)

inv_reci_greater_100kb <- get_binary_size_counts(complex_sv_class, "direct_inversion",lessTrueFalse = FALSE) %>% 
    ungroup() %>% select(sampleID, inv_reci_greater_100kb = n)


#### get local 2 jumps

# dup-invDup
l2j_less_100kb_dupInvDup <- get_binary_size_counts(complex_sv_class, "inverted_duplication",lessTrueFalse = TRUE) %>% 
    ungroup() %>% select(sampleID, l2j_less_100kb_dupInvDup = n)

l2j_greater_100kb_dupInvDup <- get_binary_size_counts(complex_sv_class, "inverted_duplication",lessTrueFalse = FALSE) %>% 
    ungroup() %>% select(sampleID, l2j_greater_100kb_dupInvDup = n)

# loss-invDup
l2j_less_100kb_lossInvDup <- get_binary_size_counts(complex_sv_class, "inversion_gain_loss",lessTrueFalse = TRUE) %>% 
    ungroup() %>% select(sampleID, l2j_less_100kb_lossInvDup = n)

l2j_greater_100kb_lossInvDup <- get_binary_size_counts(complex_sv_class, "inversion_gain_loss",lessTrueFalse = FALSE) %>% 
    ungroup() %>% select(sampleID, l2j_greater_100kb_lossInvDup = n)

# dup-trp-dup
l2j_dupTrpDup <- complex_sv_class %>% filter(V18 == "dup_trp_dup") %>% distinct(V13, .keep_all = TRUE) %>% group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, l2j_dupTrpDup = n)


#### get trans plus
transP_FB <- complex_sv_class %>% filter(V18 == "foldback_transloc") %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, transP_FB = n)

transP_ins <- complex_sv_class %>% filter(V18 == "inv_shard_transloc") %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, transP_ins = n)

transP_TD <- complex_sv_class %>% filter(V18 == "TD_after_unbal_transloc") %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, transP_TD = n)

#### get temp insertions
getTempInsSizesForAllSamples <- function(complex_sv_class, tempInsType){
    tmpIns <- complex_sv_class %>% filter(grepl(tempInsType, V18)) %>% distinct(sampleID)
    tmpIns$tmpIns_less_5kb <- 0
    tmpIns$tmpIns_greater_5kb <- 0
    
    
    for(i in 1:nrow(tmpIns)){
        
        tmpIns_per_sample <- as.data.frame(complex_sv_class %>% filter(sampleID == tmpIns[i,"sampleID", drop = TRUE]) %>% filter(grepl(tempInsType, V18)))
        tmpIns_clust_ID <- unique(str_split(tmpIns_per_sample$V13, pattern = ":", simplify = TRUE)[,2])
        for(k in 1:length(tmpIns_clust_ID)){
            #k<-2
            size_tmpIns <- getAvgTempInsertionSize(tmpIns_per_sample[grep(paste0(":",tmpIns_clust_ID[k],"$"), tmpIns_per_sample$V13),])
            
            for(l in 1:length(size_tmpIns)){
                if(size_tmpIns[l] < 5000){
                    
                    tmpIns[i,"tmpIns_less_5kb"] <- tmpIns[i,"tmpIns_less_5kb"] + 1
                }
                if(size_tmpIns[l] >= 5000){
                    tmpIns[i,"tmpIns_greater_5kb"] <- tmpIns[i,"tmpIns_greater_5kb"] + 1
                }
            }
        }
    }
    return(tmpIns)
}

tmpIns_bridge <- getTempInsSizesForAllSamples(complex_sv_class, "^chromoplexy_cycle_plus_templated_insertions:") %>% 
    select(sampleID, tmpIns_less_5kb_bridge = tmpIns_less_5kb, tmpIns_greater_5kb_bridge = tmpIns_greater_5kb)

tmpIns_cycle <- getTempInsSizesForAllSamples(complex_sv_class, "^shard_cycle:") %>% 
    select(sampleID, tmpIns_less_5kb_cycle = tmpIns_less_5kb, tmpIns_greater_5kb_cycle = tmpIns_greater_5kb)

tmpIns_chain <- getTempInsSizesForAllSamples(complex_sv_class, "^shard_chain:") %>% 
    select(sampleID, tmpIns_less_5kb_chain = tmpIns_less_5kb, tmpIns_greater_5kb_chain = tmpIns_greater_5kb)
    
# get chromoplexy cycle counts
chromoplexy_cycle <- complex_sv_class[grep("^chromoplexy_cycle:(?!2)", complex_sv_class$V18, perl = TRUE),] %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>% 
    ungroup() %>% select(sampleID, chromoplexy_cycle = n)

# get chromoplexy chain counts
chromoplexy_chain <- complex_sv_class[grep("^chromoplexy_chain:", complex_sv_class$V18, perl = TRUE),] %>%
    distinct(V13, .keep_all = TRUE) %>%
    group_by(sampleID) %>% count() %>%
    ungroup() %>% select(sampleID, chromoplexy_chain = n)

# get chromothripsis counts
if(useCT){
    chromothripsis <- complex_sv_class %>% filter(V18 == "chromothripsis") %>%
        distinct(V13, .keep_all = TRUE) %>%
        group_by(sampleID) %>% count() %>%
        ungroup() %>% select(sampleID, chromothripsis = n)
}


# get SV breakpoints in ARBS
if(useARBS){
    SV_in_ARBS_tumour <- complex_sv_class %>% filter( (TARBS_name_regionA1 == "TARBS" & abs(TARBS_dist_regionA1) < 5000) |
                                                          (TARBS_name_regionA2 == "TARBS" & abs(TARBS_dist_regionA2) < 5000) ) %>%
        group_by(sampleID) %>% count() %>% 
        ungroup() %>% select(sampleID, SV_in_ARBS_tumour = n)
    
    # get rounded relative counts of SV at ARBS
    #SV_in_ARBS_tumour <- SV_count_per_sample %>% rename(SV_in_ARBS_tumour = sv_count) for testing
    SV_in_ARBS_tumour <- SV_in_ARBS_tumour %>% left_join(SV_count_per_sample, by = "sampleID") %>%
      mutate(SV_in_ARBS_tumour = round((SV_in_ARBS_tumour/sv_count)*100)) %>% dplyr::select(-sv_count)
}





# merge mutation counts for the different SV/cSV classes into one mutation count data.frame
nmf_mut_count_data <- data.frame(sampleID = samples)

nmf_mut_count_data <- nmf_mut_count_data %>%
    
    # dels
    left_join(del_less_50kb_early, by = "sampleID") %>% 
    left_join(del_less_50kb_mid, by = "sampleID") %>% 
    left_join(del_less_50kb_late, by = "sampleID") %>% 
    
    left_join(del_less_500kb_early, by = "sampleID") %>% 
    left_join(del_less_500kb_mid, by = "sampleID") %>% 
    left_join(del_less_500kb_late, by = "sampleID") %>% 
    
    left_join(del_less_5Mb_early, by = "sampleID") %>% 
    left_join(del_less_5Mb_mid, by = "sampleID") %>% 
    left_join(del_less_5Mb_late, by = "sampleID") %>% 
    
    left_join(del_greater_5Mb, by = "sampleID") %>% 
    left_join(del_fragileSite, by = "sampleID") %>% 
    
    # td
    left_join(td_less_50kb_early, by = "sampleID") %>% 
    left_join(td_less_50kb_mid, by = "sampleID") %>% 
    left_join(td_less_50kb_late, by = "sampleID") %>% 
    
    left_join(td_less_500kb_early, by = "sampleID") %>% 
    left_join(td_less_500kb_mid, by = "sampleID") %>% 
    left_join(td_less_500kb_late, by = "sampleID") %>% 
    
    left_join(td_less_5Mb_early, by = "sampleID") %>% 
    left_join(td_less_5Mb_mid, by = "sampleID") %>% 
    left_join(td_less_5Mb_late, by = "sampleID") %>%
    
    left_join(td_greater_5Mb, by = "sampleID") %>%
    left_join(td_fragileSite, by = "sampleID") %>%     
    
    # trans
    left_join(trans_unbalanced, by = "sampleID") %>%
    left_join(trans_reciprocal, by = "sampleID") %>%
    
    # inv
    left_join(inv_foldback, by = "sampleID") %>%
    left_join(inv_unbalanced, by = "sampleID") %>%
    left_join(inv_reci_less_100kb, by = "sampleID") %>%
    left_join(inv_reci_greater_100kb, by = "sampleID") %>%
    
    # l2j
    left_join(l2j_less_100kb_dupInvDup, by = "sampleID") %>%
    left_join(l2j_greater_100kb_dupInvDup, by = "sampleID") %>%
    left_join(l2j_less_100kb_lossInvDup, by = "sampleID") %>%
    left_join(l2j_greater_100kb_lossInvDup, by = "sampleID") %>%
    left_join(l2j_dupTrpDup, by = "sampleID") %>%
    
    # transP
    left_join(transP_FB, by = "sampleID") %>%
    left_join(transP_ins, by = "sampleID") %>%
    left_join(transP_TD, by = "sampleID") %>%
    
    # templated insertions
    left_join(tmpIns_bridge, by = "sampleID") %>%
    left_join(tmpIns_cycle, by = "sampleID") %>%
    left_join(tmpIns_chain, by = "sampleID") %>%
    
    # chromoplexy
    left_join(chromoplexy_cycle, by = "sampleID") %>%
    left_join(chromoplexy_chain, by = "sampleID")

# chromothripsis
if(useCT){
    nmf_mut_count_data <- nmf_mut_count_data %>%
        left_join(chromothripsis, by = "sampleID")
}

# ARBS
if(useARBS){
    nmf_mut_count_data <- nmf_mut_count_data %>% 
        left_join(SV_in_ARBS_tumour, by = "sampleID")
}

    

# set: NA <- 0 in mutation count data frame
nmf_mut_count_data[is.na(nmf_mut_count_data)] <- 0

# set sampleID as rownames (later to be transformed to column names)
rownames(nmf_mut_count_data) <- nmf_mut_count_data$sampleID
nmf_mut_count_data <- nmf_mut_count_data %>% select(-sampleID)

## for test purposes: only use 100 first samples
#nmf_mut_count_data <- nmf_mut_count_data[1:100,]

# save mutation count data
write.table(nmf_mut_count_data, file = paste0(output_path,"/complex_sv_counts.txt"), sep = "\t")

# transform (set rownames as column names) matrix and remove rows or column containing zeroes only
nmf_mut_count_data <- nmf_mut_count_data[rowSums(nmf_mut_count_data) !=0,]
nmf_mut_count_data <- t(nmf_mut_count_data)
nmf_mut_count_data <- nmf_mut_count_data[rowSums(nmf_mut_count_data) !=0,]


#### nmf
print("Performing NMF on mutation count matrix ...")

a <- as.matrix(nmf_mut_count_data)
seed_value <- 1234
if(use_optimal_nr_of_sigs){
    # find optimal number of signatures (from Palimpsest v2.0.0 [palimpsest_deconvolution.R --> NMF_extraction])
    range_of_sigs <- 3:max_sigs
    estimate <- nmfEstimateRank(x = a, range_of_sigs,
                                nrun = iterations, seed = seed_value)
    pdf(paste0(output_path, "/NMF_Rank_Estimates.pdf"), width = 8, height = 6)
    p <- plot(estimate, y = NULL, what = "all", na.rm = FALSE, 
              xname = "x", yname = "y", xlab = "Factorization rank", 
              ylab = "", main = "NMF rank survey")
    print(p)
    dev.off()
    
    # find all cophenetic values from where the next value is lower
    z <- estimate$measures$cophenetic[which(diff(estimate$measures$cophenetic) < 0)]
    
    # among the values which has a subsequent decrease, find the index of the value which have the steepest decrease to the next value that has a decrease
    steep_index <- which(estimate$measures$cophenetic == z[which(abs(diff(z)) == max(abs(diff(z))))])
    
    # when having ties (same cophenetic value for two signature indeces) take the highest index (representing highest number of signatures)
    steep_index <- steep_index[length(steep_index)]
    estimated_rank <- estimate$measures$rank[steep_index] # look up the signature by index
    print(paste0("The optimal number of signatures is ",estimated_rank,"."), quote = F)
    
    aout <- nmf(a, rank = estimated_rank, seed= seed_value)
}else{
    aout <- nmf(a, rank = manual_sigs, seed= seed_value) # manual select number of signatures
}



# save sigs data
write.table(aout@fit@H, file = paste0(output_path,"/complex_sv_exposure.txt"), sep = "\t")
write.table(aout@fit@W, file = paste0(output_path,"/complex_sv_sigs.txt"), sep = "\t")

signatures <- aout@fit@W
exposures <- aout@fit@H


#### normalization 

# contribution-by-SV type matrix for each sample
contr_by_SV_type <- matrix(0L,nrow = nrow(signatures), ncol = ncol(signatures))
for(i in 1:ncol(exposures)){
    contr_by_SV_type <- contr_by_SV_type + sweep(signatures, MARGIN = 2, exposures[,i], `*`)
}

# normalize (Yilong mail explanation)
sigs <- as.data.frame(contr_by_SV_type / rowSums(contr_by_SV_type))

# check that all rows adds up to 1
#rowSums(contr_by_SV_type / rowSums(contr_by_SV_type))



sigs$class <- rownames(sigs)
sigs$class <- fct_inorder(sigs$class, ordered = NA)

# melt data for plotting
sigs_melt <- sigs %>% 
    gather(variable, value,-class)


# plot complex SV sigs
p <- ggplot(data=sigs_melt, aes(x=fct_rev(class), y=value)) + theme(axis.text.x = element_text(size = 3)) +
    facet_wrap(~ variable, nrow=1) + #place the factors in separate facets
    geom_bar(stat="identity")
p + coord_flip()
ggsave(filename = paste0(output_path,"/complex_sv_sigs_yilong_normalized.pdf"), width = 9)








