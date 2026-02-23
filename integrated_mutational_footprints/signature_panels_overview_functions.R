# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Function: color_panel_to_df
# -----------------------------------------------------------------------------
color_panel_to_df <- function(panel.color, panel.levels, verbose=TRUE)
{
  if (is.data.frame(panel.color)) {

    # -------------------------------------------------------------------------
    # color panel data frame
    feat_oi.colors_df = panel.color
    
  } else if (is.null(panel.color)) {

    # -------------------------------------------------------------------------
    # Load required library
    library(RColorBrewer)
    
    # Assign colors
    if (length(panel.levels) > 9) {
      
      # Define which colors we want to use
      qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
      
      # Select colors
      qual_col_pals = qual_col_pals[rownames(qual_col_pals) %in% 
                                    c("Accent", "Dark2", "Set1", "Set2"), ]
      
      # Create color vector
      col_vector = unique(unlist(mapply(brewer.pal, qual_col_pals$maxcolors, 
                                        rownames(qual_col_pals))))
      # Sample colors
      feat_oi.colors = sample(col_vector, length(panel.levels))
      
      # Create a data frame
      feat_oi.colors_df = 
        as.data.frame(
          matrix(c(panel.levels, 
                   feat_oi.colors),
                 byrow = FALSE,
                 nrow = length(panel.levels),
                 ncol = 2))
      colnames(feat_oi.colors_df) = c("level", "color")
      rownames(feat_oi.colors_df) = feat_oi.colors_df[,"level"]
      
    } else {
      # Define colors to use
      qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
      
      # Select colors
      qual_col_pals = qual_col_pals[rownames(qual_col_pals) %in% c("Set1"), ]
      
      # Create color vector
      col_vector = unique(unlist(mapply(brewer.pal, qual_col_pals$maxcolors, 
                                        rownames(qual_col_pals))))
      
      # Sample colors
      feat_oi.colors = sample(col_vector, length(panel.levels))
      
      # Create a data frame
      feat_oi.colors_df = 
        as.data.frame(
          matrix(c(panel.levels, 
                   feat_oi.colors),
                 byrow = FALSE,
                 nrow = length(panel.levels),
                 ncol = 2))
      colnames(feat_oi.colors_df) = c("level", "color")
      rownames(feat_oi.colors_df) = feat_oi.colors_df[,"level"]
      
    }
  } else if (is.character(panel.color)) {
    
    # -------------------------------------------------------------------------
    # Read colors from provided file path
    feat_oi.colors_df = 
      read.table(header=T,
                 panel.color,
                 sep="\t", comment.char="", quote = "\"", 
                 stringsAsFactors = F, as.is = T)
    # Set the row names
    rownames(feat_oi.colors_df) = feat_oi.colors_df$level
  }
  
  # Return colors
  return(feat_oi.colors_df)
}

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# FUNCTION: write_incl_rownames
# -----------------------------------------------------------------------------
write_incl_rownames <- function(data, col_name, filename)
{
  # merge the rownames to the matrix
  data.incl_rownames =
    cbind(rownames(data),
          data)
  # set the column name for the row names
  colnames(data.incl_rownames)[1] = col_name
  # write the data to the file
  write.table(data.incl_rownames, file=filename,
              quote=F, row.names=F, col.names=T, sep="\t")
  # give some feedback to the user
  cat(paste('Wrote successfully: ', filename, '\n', sep=''))
}
