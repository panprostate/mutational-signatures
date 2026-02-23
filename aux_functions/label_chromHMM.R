get_chromHMM_colors <- function(){
    
    chromHMM_colors <- c("Active_non-prostate_lineage_enhancer" = "#FFA500", "Active_non-prostate_lineage_promoter" = "#800000",
                         "Active_prostate_lineage-specific_enhancer" = "#FFD700", "Active_prostate_lineage-specific_promoter" = "#DC143C",
                         "Bivalent_poised_enhancer" = "#DAA520", "Bivalent_poised_promoter" = "#FF7F50", "Heterochromatin" = "#9370DB",
                         "Primed_non-prostate_lineage-specific_enhancer" = "#39D12E", "Primed_prostate_lineage_enhancer" = "#9BFF30",
                         "Repressed_chromatin" = "#778899")
    
    
    if(FALSE){ # original
        chromHMM_colors <- c(Active_non_prostate_lineage_enhancer = "#FFA500", Active_non_prostate_lineage_promoter = "#800000",
                             Active_prostate_lineage_specific_enhancer = "#FFD700", Active_prostate_lineage_specific_promoter = "#DC143C",
                             Bivalent_poised_enhancer = "#DAA520", Bivalent_poised_promoter = "#FF7F50", Heterochromatin = "#9370DB",
                             Primed_non_prostate_lineage_specific_enhancer = "#FFFF00", Primed_prostate_lineage_enhancer = "#FF8C00",
                             Repressed_chromatin = "#778899")
    }
    
    return(chromHMM_colors)
}
