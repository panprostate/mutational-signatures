# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# FUNCTION: read_count_matrix
# -----------------------------------------------------------------------------
read_count_matrix <- function(count_matrix_path)
{
  # Read the activities
  count_matrix = 
    read.table(header=T,
               row.names = 1,
               count_matrix_path,
               sep="\t", comment.char="", quote = "\"", 
               stringsAsFactors = F, as.is = T)
  
  # Return the results
  return(as.data.frame(t(count_matrix)))
}

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# FUNCTION: collapse_ID28_to_ID6_count_matrix
# -----------------------------------------------------------------------------
collapse_ID28_to_ID6_count_matrix <- function(ID28_count_matrix)
{
  # Collapse the short Deletions
  ID28_count_matrix[,"short_Del"] = 
    apply(ID28_count_matrix[,grep(x=colnames(ID28_count_matrix), pattern = ":Del:", value = T)],
          1, function(x) { return( sum(x) ) })
  
  # Collapse the short Insertions
  ID28_count_matrix[,"short_Ins"] = 
    apply(ID28_count_matrix[,grep(x=colnames(ID28_count_matrix), pattern = ":Ins:", value = T)],
          1, function(x) { return( sum(x) ) })
  
  # Return the results
  return(ID28_count_matrix[,c("short_Del", "short_Ins",
                              "long_Del", "long_Ins",
                              "MH", "complex")])
}
