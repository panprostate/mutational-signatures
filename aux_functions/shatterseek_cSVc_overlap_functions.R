get_prop_of_shatterseek_SVs_n_cSVc_complex_unclear <- function(shatterseek_data, cSVc_data, viewpoint){
    # This function gives overlap statistics of either shatterseek viewpoint or cSVc viewpoint.
    # shatterseek viewpoint: uses the chromothripsis region as viewpoint for comparing SVs with different labels
    # cSVc viewpoint: uses the whole set of SVs from cSVc to compare SVs within and outside of the chromothripsis region
    
    
    # find common samples
    common_samples <- intersect(shatterseek_data$PPCG_Sample_ID, cSVc_data$tumour)
    
    # only use cSVc & shatterseek rows that contains common samples between cSVc and shatterseek
    shatterseek_data <- shatterseek_data[shatterseek_data$PPCG_Sample_ID %in% common_samples,]
    cSVc_data <- cSVc_data[cSVc_data$tumour %in% common_samples,]
    
    
    
    if(viewpoint == "cSVc"){
        
        ## get all unique samples and chr in cSVc that conatain complex_unclear
        cSVc_complex_unclear_chroms_V1 <- cSVc %>% # for chr_start
            filter(V18 == "complex_unclear") %>% 
            select(V1,tumour) %>% distinct()
        
        cSVc_complex_unclear_chroms_V4 <- cSVc %>% # for chr_end
            filter(V18 == "complex_unclear") %>% 
            select(V1 = V4,tumour) %>% distinct()
        
        # merge all unique chr/sample combinations
        cSVc_complex_unclear_chroms <- unique(rbind(cSVc_complex_unclear_chroms_V1, cSVc_complex_unclear_chroms_V4))
        
        
        cSVc_viewpoint_res <- setNames(data.frame(matrix(ncol = 7, nrow = nrow(cSVc_complex_unclear_chroms))),
                                       c("sample","chr","CT_region_nr_of_complex_unclear","cSVc_nr_of_complex_unclear",
                                         "prop_CT_region_nr_of_complex_unclear_vs_cSVc_nr_of_complex_unclear",
                                         "cSVc_CT_region_total_SVs", "shatterseek_nr_of_SVs"))
        
        cSVc_viewpoint_res$sample <- cSVc_complex_unclear_chroms$tumour
        cSVc_viewpoint_res$chr <- cSVc_complex_unclear_chroms$V1
        for(i in 1:nrow(cSVc_viewpoint_res)){
            
            # initialize variables
            sample <- cSVc_viewpoint_res[i,"sample", drop=TRUE]
            chr <- cSVc_viewpoint_res[i,"chr", drop=TRUE]
            clust_start <- shatterseek_data[shatterseek_data$PPCG_Sample_ID == sample & shatterseek_data$chrom == chr,"start", drop=TRUE]
            clust_end <- shatterseek_data[shatterseek_data$PPCG_Sample_ID == sample & shatterseek_data$chrom == chr,"end", drop=TRUE]
            
            
            if(length(clust_start) > 0){ # check if chromothripsis region exists for the selected sample & chr
                # get number of complex_unclear WITHIN chromothripsis region
                cSVc_viewpoint_res[i,"CT_region_nr_of_complex_unclear"] <- cSVc %>%
                    filter(tumour == sample & ( (V1 == chr & V11 >= clust_start & V12 <= clust_end) |
                                                    (V4 == chr & V11 >= clust_start & V12 <= clust_end) ) & V18 == "complex_unclear") %>% 
                    count()
                
                # get total number of complex_unclear for the selected sample & chr
                cSVc_viewpoint_res[i,"cSVc_nr_of_complex_unclear"] <- cSVc %>%
                    filter(tumour == sample & chr == chr & V18 == "complex_unclear") %>% 
                    count()
                
                # calculate proportions
                cSVc_viewpoint_res[i,"prop_CT_region_nr_of_complex_unclear_vs_cSVc_nr_of_complex_unclear"] <-
                    cSVc_viewpoint_res[i,"CT_region_nr_of_complex_unclear"] / cSVc_viewpoint_res[i,"cSVc_nr_of_complex_unclear"]
                
                # get total number of SVs for the selected sample & chr in the chromothripsis region
                cSVc_viewpoint_res[i,"cSVc_CT_region_total_SVs"] <- cSVc %>%
                    filter(tumour == sample & ( (V1 == chr & V11 >= clust_start & V12 <= clust_end) |
                                                    (V4 == chr & V11 >= clust_start & V12 <= clust_end) )) %>% 
                    count()
                
                # get total number of SVs in shatterseek chromothripsis region for the selected sample & chr
                cSVc_viewpoint_res[i,"shatterseek_nr_of_SVs"] <- shatterseek_data %>% 
                    filter(PPCG_Sample_ID == sample & chrom == chr) %>% 
                    select(clusterSize_including_TRA) %>%
                    pull()
                
            }else{
                cSVc_viewpoint_res[i,"cSVc_nr_of_complex_unclear"] <- cSVc %>%
                    filter(tumour == sample & chr == chr & V18 == "complex_unclear") %>% 
                    count()
            }
        }
        cSVc_viewpoint_res[is.na(cSVc_viewpoint_res)] <- 0
        cSVc_viewpoint_res <- cSVc_viewpoint_res %>%
            mutate(sample = paste0(sample,"_chr",chr)) %>% 
            select(-chr)
        return(cSVc_viewpoint_res)
    }
    
    
    
    
    if(viewpoint == "shatterseek"){
        ### get number of SVs between the two data set & proportion (viewpoint: shatterseek)
        shatterseek_viewpoint_res <- setNames(data.frame(matrix(ncol = 7, nrow = nrow(shatterseek_data))),
                                              c("sample","chr","shatterseek_nr_of_SVs","cSVc_nr_of_SVs",
                                                "cSVc_nr_of_complex_unclear", "prop_complex_unclear_vs_shatterseek",
                                                "prop_complex_unclear_vs_cSVc_nr_of_SVs"))
        for(i in 1:nrow(shatterseek_data)){
            
            # initialize variables
            sample <- shatterseek_data[i,"PPCG_Sample_ID", drop=TRUE]
            chr <- shatterseek_data[i,"chrom", drop=TRUE]
            clust_start <- shatterseek_data[i,"start", drop=TRUE]
            clust_end <- shatterseek_data[i,"end", drop=TRUE]
            
            # assign sample and chr to output res
            shatterseek_viewpoint_res[i,"sample"] <- sample
            shatterseek_viewpoint_res[i,"chr"] <- chr
            
            # shatterseek: nr of SVs
            shatterseek_viewpoint_res[i,"shatterseek_nr_of_SVs"] <- shatterseek_data[i,"clusterSize_including_TRA", drop=TRUE]
            
            # cSVc: total nr of SVs
            shatterseek_viewpoint_res[i,"cSVc_nr_of_SVs"] <- cSVc %>%
                filter(tumour == sample & ( (V1 == chr & V11 >= clust_start & V12 <= clust_end) |
                                                (V4 == chr & V11 >= clust_start & V12 <= clust_end) )) %>% 
                select(V1,V11,V4,V12,V13,V18) %>% 
                count()
            
            # cSVc: nr of SVs with complex_unclear
            shatterseek_viewpoint_res[i,"cSVc_nr_of_complex_unclear"] <- cSVc %>%
                filter(tumour == sample & ( (V1 == chr & V11 >= clust_start & V12 <= clust_end) |
                                                (V4 == chr & V11 >= clust_start & V12 <= clust_end) ) & V18 == "complex_unclear") %>% 
                select(V1,V11,V4,V12,V13,V18) %>% 
                count()
            
            # calculate proportions
            shatterseek_viewpoint_res[i,"prop_complex_unclear_vs_shatterseek"] <- shatterseek_viewpoint_res[i,"cSVc_nr_of_complex_unclear"] / shatterseek_viewpoint_res[i,"shatterseek_nr_of_SVs"]
            shatterseek_viewpoint_res[i,"prop_complex_unclear_vs_cSVc_nr_of_SVs"] <- shatterseek_viewpoint_res[i,"cSVc_nr_of_complex_unclear"] / shatterseek_viewpoint_res[i,"cSVc_nr_of_SVs"]
            
        }
        shatterseek_viewpoint_res <- shatterseek_viewpoint_res %>% 
            mutate(sample = paste0(sample,"_chr",chr)) %>% 
            select(-chr)
        return(shatterseek_viewpoint_res)
    }
    
}



get_multiple_correction_of_tests <- function(shatterseek_calls){
    #
    # This function add the 3 q-value test columns (q-value per samples) that is essentially multiple correction of the
    # pval_fragment_joins, chr_breakpoint_enrichment, and pval_exp_cluster test columns
    #
    if(FALSE){
        shatterseek_calls <- shatterseek_calls %>% group_by(samples) %>% mutate(qval_fragment_joins = p.adjust(pval_fragment_joins, method = "fdr")) %>% ungroup()
        shatterseek_calls <- shatterseek_calls %>% group_by(samples) %>% mutate(qchr_breakpoint_enrichment = p.adjust(chr_breakpoint_enrichment, method = "fdr")) %>% ungroup()
        shatterseek_calls <- shatterseek_calls %>% group_by(samples) %>% mutate(qval_exp_cluster = p.adjust(pval_exp_cluster, method = "fdr")) %>% ungroup()
    }
    
    
    if(TRUE){ # cohort level q-value calc
        shatterseek_calls <- shatterseek_calls %>% mutate(qval_fragment_joins = p.adjust(pval_fragment_joins, method = "fdr"))
        shatterseek_calls <- shatterseek_calls %>% mutate(qchr_breakpoint_enrichment = p.adjust(chr_breakpoint_enrichment, method = "fdr"))
        shatterseek_calls <- shatterseek_calls %>% mutate(qval_exp_cluster = p.adjust(pval_exp_cluster, method = "fdr"))
    }
    
    
    return(shatterseek_calls)
}


filter_shatterseek_calls <- function(data, qval_threshold, max_cn_osc_2_state_threshold, label_canonical, filter_HIGH_conf){
    #
    # This function filter Shatterseek calls based on the criteria described in Shatterseek's tutorial.pdf & by Breon (canonical criteria)
    #
    data$confidence <- "NONE"
    data$confidence_reason <- NA
    if(label_canonical){
        data$canonical <- NA    
    }
    
    if(max_cn_osc_2_state_threshold < 7){
        print("max_cn_osc_2_state_threshold has to be above 6. Quitting filtering...")
        return(1)
    }
    
    # label INTRA
    data <- data %>%
        mutate(confidence_reason = ifelse((number_DEL + number_DUP + number_h2hINV + number_t2tINV >= 6) & number_TRA < 4 &
                                              max_number_oscillating_CN_segments_2_states >= max_cn_osc_2_state_threshold &
                                              qval_fragment_joins >= qval_threshold &
                                              (qchr_breakpoint_enrichment < qval_threshold | qval_exp_cluster < qval_threshold), "INTRA", confidence_reason))
    
    # label INTER
    data <- data %>%
        mutate(confidence_reason = ifelse((number_DEL + number_DUP + number_h2hINV + number_t2tINV >= 3) & number_TRA >= 4 &
                                              max_number_oscillating_CN_segments_2_states >= max_cn_osc_2_state_threshold &
                                              qval_fragment_joins >= qval_threshold, "INTER", confidence_reason))
    
    # label HIGH confidence, def 1:
    data <- data %>%
        mutate(confidence = ifelse(confidence_reason == "INTRA", "HIGH",confidence))
    
    # label HIGH confidence, def 2:
    data <- data %>%
        mutate(confidence = ifelse(confidence_reason == "INTER", "HIGH",confidence))
    
    # label LOW confidence:
    data <- data %>%
        mutate(confidence = ifelse((number_DEL + number_DUP + number_h2hINV + number_t2tINV >= 6) &
                                       max_number_oscillating_CN_segments_2_states >= 4 &
                                       max_number_oscillating_CN_segments_2_states <= 6 &
                                       qval_fragment_joins >= qval_threshold &
                                       (qchr_breakpoint_enrichment < qval_threshold | qval_exp_cluster < qval_threshold),"LOW",confidence))
    
    
    # test correct relabelling of INTER
    #data %>% filter((number_DEL + number_DUP + number_h2hINV + number_t2tINV >= 6) & number_TRA < 4) %>% group_by(confidence_reason) %>% count(confidence_reason)
    
    # test correct relabelling of INTER
    #data %>% filter((number_DEL + number_DUP + number_h2hINV + number_t2tINV >= 3) & number_TRA >= 4) %>% group_by(confidence_reason) %>% count(confidence_reason)
    
    
    # order columns
    data <- data[,c("samples", "chrom", "start", "end", "confidence",
                    "confidence_reason", "canonical", "number_DEL", "number_DUP",
                    "number_h2hINV", "number_t2tINV", "number_TRA",
                    "clusterSize_including_TRA", "number_SVs_sample",
                    "number_CNV_segments", "pval_fragment_joins",
                    "chr_breakpoint_enrichment", "pval_exp_chr", "pval_exp_cluster",
                    "max_number_oscillating_CN_segments_2_states", "max_number_oscillating_CN_segments_3_states",
                    "number_CN_segments_chr", "max_number_oscillating_CN_segments_2_states_chr",
                    "max_number_oscillating_CN_segments_3_states_chr", "inter_number_DEL",
                    "inter_number_h2hINV", "inter_number_t2tINV", "inter_number_DUP",
                    "inter_pval_fragment_joins", "inter_other_chroms", "inter_other_chroms_coords_all",
                    "qval_fragment_joins", "qchr_breakpoint_enrichment", "qval_exp_cluster")]
    
    # canonical:
    if(label_canonical){
        data <- data %>%
            mutate(canonical = ifelse(max_number_oscillating_CN_segments_3_states / number_CNV_segments >= 0.60,TRUE,FALSE))
    }
    
    if(filter_HIGH_conf){
        return(data %>% filter(confidence == "HIGH"))
    }else{
        return(data)
    }
    
}