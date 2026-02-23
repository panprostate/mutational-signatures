library(stringr)

label_cSVs <- function(cSVc){
    # This function labels SVs/cSVs to their higher-order groups 
    
    cSVc$cSV_labels <- str_split(cSVc$V18, pattern = ":", simplify = TRUE)[,1]
    
    # simple SVs
    cSVc[cSVc$cSV_labels == "td", "cSV_labels"] <- "Tandem duplication"
    cSVc[cSVc$cSV_labels == "del", "cSV_labels"] <- "Deletion"
    cSVc[cSVc$cSV_labels == "inter", "cSV_labels"] <- "Unbalanced translocation"
    cSVc[cSVc$cSV_labels == "inv", "cSV_labels"] <- "Unbalanced inversion"
    cSVc[cSVc$cSV_labels == "direct_inversion", "cSV_labels"] <- "Balanced inversion"
    
    # complex SVs
    cSVc[cSVc$V18 == "chromoplexy_cycle:2","cSV_labels"] <- "Balanced translocation"
    
    cSVc[cSVc$cSV_labels == "chromoplexy_cycle","cSV_labels"] <- "Chromoplexy cycle"
    cSVc[cSVc$cSV_labels == "chromoplexy_chain","cSV_labels"] <- "Chromoplexy chain"
    
    cSVc[cSVc$cSV_labels == "fb" | cSVc$cSV_labels == "fb_then_fb","cSV_labels"] <- "Foldback"
    
    cSVc[cSVc$cSV_labels == "inverted_duplication","cSV_labels"] <- "l2j Dup-InvDup"
    cSVc[cSVc$cSV_labels == "inversion_gain_loss","cSV_labels"] <- "l2j Loss-InvDup"
    cSVc[cSVc$cSV_labels == "dup_trp_dup","cSV_labels"] <- "l2j Dup-Trp-Dup"
    
    cSVc[cSVc$cSV_labels == "chromoplexy_cycle_plus_templated_insertions","cSV_labels"] <- "Templated insertion bridge"
    cSVc[cSVc$cSV_labels == "shard_cycle","cSV_labels"] <- "Templated insertion cycle"
    cSVc[cSVc$cSV_labels == "shard_chain","cSV_labels"] <- "Templated insertion chain"
    
    cSVc[cSVc$cSV_labels == "foldback_transloc","cSV_labels"] <- "Trans + fb"
    cSVc[cSVc$cSV_labels == "inv_shard_transloc","cSV_labels"] <- "Trans + ins"
    cSVc[cSVc$cSV_labels == "TD_after_unbal_transloc","cSV_labels"] <- "Trans + dup"
    
    cSVc[cSVc$cSV_labels == "chromothripsis","cSV_labels"] <- "Chromothripsis"
    
    cSVc[cSVc$cSV_labels == "complex_unclear" | cSVc$cSV_labels == "unphased_size_2,unphased_size_2", "cSV_labels"] <- "Complex unclassified"
    
    cSVc[cSVc$cSV_labels == "split_translocation" |
             cSVc$cSV_labels == "simple_dels_and_tds" |
             cSVc$cSV_labels == "shard_chain_insertion","cSV_labels"] <- "Other"
    
    
    
    return(cSVc)
}

label_big_cSV_categories <- function(cSVc){
    cSVc$cSV_labels_big_cat <- cSVc$cSV_labels
    
    
    # complex SVs
    cSVc[cSVc$cSV_labels_big_cat == "Templated insertion chain" | cSVc$cSV_labels_big_cat == "Templated insertion cycle" | cSVc$cSV_labels_big_cat == "Templated insertion bridge", "cSV_labels_big_cat"] <- "Templated insertion"
    cSVc[cSVc$cSV_labels_big_cat == "Chromoplexy chain" | cSVc$cSV_labels_big_cat == "Chromoplexy cycle", "cSV_labels_big_cat"] <- "Chromoplexy"
    cSVc[cSVc$cSV_labels_big_cat == "Trans + ins" | cSVc$cSV_labels_big_cat == "Trans + fb" | cSVc$cSV_labels_big_cat == "Trans + dup", "cSV_labels_big_cat"] <- "Trans plus"
    cSVc[cSVc$cSV_labels_big_cat == "l2j Dup-Trp-Dup" | cSVc$cSV_labels_big_cat == "l2j Dup-InvDup" | cSVc$cSV_labels_big_cat == "l2j Loss-InvDup", "cSV_labels_big_cat"] <- "Local 2-jumps"
    
    return(cSVc)
}



get_cSV_colors <- function(){
    #
    # This function return a vector with names (SV/cSV) and corresponding colors to be used for all visualization for consistency
    # These colors does not differentiate between subgroups of cSV, e.g. chromoplexy chain and cycle
    #
    
    tol12qualitative <- c(
        "#332288", "#6699CC", "#88CCEE", "#44AA99",
        "#117733", "#999933", "#DDCC77", "#661100",
        "#CC6677", "#EE7733", "#AA4499", "#CC3311")
    
    names(tol12qualitative) <- c("Deletion","Chromothripsis","Trans plus","Unbalanced inversion",
                                 "Balanced inversion","Balanced translocation","Unbalanced translocation","Chromoplexy",
                                 "Templated insertion","Local 2-jumps","Foldback","Tandem duplication")
    
                               
    
                                 
    
    
    
    return(tol12qualitative)
}

