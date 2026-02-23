# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# clean the workspace
rm(list=ls())

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Read in the files
opt = list() 
opt$ppcg_mutational_feature_chart = paste("ppcg_mutational_fc.tsv", sep="")
opt$results_dir = paste("../results", sep="")

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Create the results directory
# -----------------------------------------------------------------------------
dir.create(opt$results_dir, showWarnings = FALSE)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Samples for the plot
# -----------------------------------------------------------------------------
PPCG.TABLE.ALL = 
  read.table(opt$ppcg_mutational_feature_chart,
             h = TRUE, 
             sep = "\t",
             as.is = T,
             check.names = FALSE,
             stringsAsFactors = FALSE)
PPCG.TABLE = PPCG.TABLE.ALL[PPCG.TABLE.ALL$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE.ALL$selected_one_sample_per_donor),]
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),]

# Remove samples that have assigned only artifact signatures
sigs.SBS = 
  grep(x=grep(x=colnames(PPCG.TABLE), pattern="SBS", value=T), 
       pattern="_", value=T, invert = T)
sigs.SBS.artefacts = c("SBS52", "SBS54")
sigs.SBS.non_artefacts = sigs.SBS[!(sigs.SBS %in% sigs.SBS.artefacts)]

samples.artefacts_sigs_only = 
  PPCG.TABLE[(rowSums(PPCG.TABLE[,sigs.SBS.non_artefacts]) == 0),]

PPCG.TABLE = PPCG.TABLE[!(PPCG.TABLE$WGS_AssayID %in% samples.artefacts_sigs_only[,"WGS_AssayID"]),] 

# Remove samples with less than 100 SNVs
samples.less_100_SNVs = 
  PPCG.TABLE[(rowSums(PPCG.TABLE[,sigs.SBS.non_artefacts]) < 100),]
PPCG.TABLE = PPCG.TABLE[!(PPCG.TABLE$WGS_AssayID %in% samples.less_100_SNVs[,"WGS_AssayID"]),] 

# Keep only samples with copy number profile
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$nCNAs),] 

# Assign to the former matrix name
ppcg_mfc = PPCG.TABLE

# Make ID signature names having all the same patterns
colnames(ppcg_mfc) = gsub("ID83C", "IDC", colnames(ppcg_mfc))

# Make SV signature names having all the same patterns
colnames(ppcg_mfc) = gsub("cSV_sig_", "SV", colnames(ppcg_mfc))

# SBS signature columns
grep_SBS = grep(x=colnames(ppcg_mfc), pattern="SBS", value=T)
sigs.SBS = grep(x=grep_SBS, pattern="_prop", value=T, invert = F)

# ID signature columns
grep_ID = grep(x=colnames(ppcg_mfc), pattern="ID", value=T)
sigs.ID = grep(x=grep_ID[!(grep_ID %in% c("PPCG_Donor_ID", "WGS_AssayID", "Donor_UUID", "Local_Donor_ID"))], pattern="_prop", value=T, invert = F)

# SV signature columns
grep_SV = grep(x=colnames(ppcg_mfc), pattern="SV", value=T)
sigs.SV = grep(x=grep(x=grep(x=grep_SV, pattern="_scaled", value=T, invert = T), 
               pattern="_prop", value=T, invert = F),
               pattern="no_cSV_sig_prop", value=T, invert = T)

# CN signature columns
grep_CN = grep(x=colnames(ppcg_mfc), pattern="CX", value=T)
sigs.CN = grep(x=grep_CN, pattern="_scaled", value=T, invert = T)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Define the columns to correlate
# -----------------------------------------------------------------------------
cols_to_correlate = 
  c(sigs.SBS,
    sigs.ID,
    sigs.CN,
    sigs.SV)
cols_to_correlate = 
  gsub("_prop","_scaled", cols_to_correlate)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# CORRELATION ANALYSIS
# -----------------------------------------------------------------------------
# Function performing testing significance of correlations
corr_test <- function(data_to_corr_test, method, use)
{
  message(paste("Correlation test method: ", method, sep=""))
  message(paste("Correlation test use: ", use, sep=""))
  
  data_to_corr_test = as.matrix(data_to_corr_test)
  
  col_number = ncol(data_to_corr_test)
  
  p.data_to_corr_test = matrix(NA, col_number, col_number)
  
  diag(p.data_to_corr_test) = 0
  
  for (i in 1:(col_number - 1)) {
    for (j in (i + 1):col_number) {
      cor.result = 
        cor.test(data_to_corr_test[, i], 
                 data_to_corr_test[, j], 
                 method = method, use = use)
      p.data_to_corr_test[i, j] = cor.result$p.value
      p.data_to_corr_test[j, i] = cor.result$p.value
    }
  }
  
  rownames(p.data_to_corr_test) = colnames(data_to_corr_test)
  colnames(p.data_to_corr_test) = colnames(data_to_corr_test)
  
  return(p.data_to_corr_test)
}

# ------------------------------------------------------------------------------
# Calculate the correlation coefficients
# ------------------------------------------------------------------------------
# Get the data to correlate
data.cor = ppcg_mfc[,cols_to_correlate]

# Shorten the column names
colnames(data.cor) = gsub("_scaled", "", colnames(data.cor))

# Define which correlation method should be used
cor_method = "spearman"

# Define which observations should be used
use_method = "pairwise.complete.obs"

# Calculate the correlation matrix
corr.mat = cor(data.cor, method = cor_method, use = use_method)

# Matrix of the p-value of the correlation
p.mat = corr_test(data.cor, method = cor_method, use = use_method)

# -----------------------------------------------------------------------------
# Write the data required for the plot
# -----------------------------------------------------------------------------
# Correlation matrix
write.table(corr.mat, 
            file=paste(opt$results_dir, "signature_corr.csv", sep="/"),
            sep=",", 
            quote=FALSE, 
            row.names=TRUE)
# P-value matrix
write.table(p.mat, 
            file=paste(opt$results_dir, "signature_pval.csv", sep="/"),
            sep=",", 
            quote=FALSE, 
            row.names=TRUE)
