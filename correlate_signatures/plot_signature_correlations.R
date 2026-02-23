# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Clean up
rm(list=ls())

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
BASE = "../"
INPUT_DIR = file.path(BASE,"input_data")
input_corr = 
  as.matrix(read.table(file.path(INPUT_DIR, '/signature_corr.csv'),
                       h = TRUE, 
                       sep = ",",
                       as.is = T,
                       check.names = FALSE,
                       stringsAsFactors = FALSE))
input_pval = 
  as.matrix(read.table(file.path(INPUT_DIR, '/signature_pval.csv'),
                       h = TRUE, 
                       sep = ",",
                       as.is = T,
                       check.names = FALSE,
                       stringsAsFactors = FALSE))

# Output directory
RESULTS_DIR = "../../results"

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Create the results directory
# -----------------------------------------------------------------------------
dir.create(RESULTS_DIR, showWarnings = FALSE)

# Plot path and file format
results_files_path = paste(RESULTS_DIR, "Fig2c", sep="/")

# Set NAs (no observations) to zero correlation
input_corr[is.na(input_corr)] = 0
input_pval[is.na(input_pval)] = 1

# Load the library
library(corrplot)

# Specify the colors to use
col = colorRampPalette(c("#313695", "white", "#a50026"))(100) 

# Create the plot as PDF
pdf(paste(results_files_path, '.pdf', sep=''), 
    height=20, width=20, useDingbats=F)
corrplot(input_corr, 
         type = "upper", 
         p.mat = input_pval, 
         col = col,
         sig.level = 0.05,
         insig = "blank",
         tl.col="black",
         tl.cex=2,
         cl.cex=2)
dev.off()

# Create the plot as PNG
png(paste(results_files_path, '.png', sep=""),
    height=20, width=20, res=300, units="in")
corrplot(input_corr, 
         type = "upper", 
         p.mat = input_corr, 
         col = col,
         sig.level = 0.05,
         insig = "blank",
         tl.col="black",
         tl.cex=2,
         cl.cex=2)
dev.off()
