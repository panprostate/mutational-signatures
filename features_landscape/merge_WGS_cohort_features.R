# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# clean the workspace
rm(list=ls())

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Read in the files
opt = list()
opt$ppcg_mutational_feature_chart = paste("ppcg_mutational_fc.tsv", sep="")
opt$SBS6_count_matrix = paste("INPUT_vcf_SNVs.SBS6.all", sep="")
opt$ID28_count_matrix = paste("INPUT_vcf_Indels.ID28.all")
opt$clinical_data = paste("ppcg_dc.csv")
opt$ETS_status = paste("ETS_status.tsv")
opt$results_dir = paste("../../results", sep="")

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Create the results directory
# -----------------------------------------------------------------------------
dir.create(opt$results_dir, showWarnings = FALSE)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# CLINICAL DATA
# -----------------------------------------------------------------------------
clinical_data =
  read.table(opt$clinical_data,
             h=TRUE,
             as.is=T,
             sep=",",
             comment.char="",
             quote="\"'",
             stringsAsFactors=FALSE,
             check.names=FALSE)

# -----------------------------------------------------------------------------
# Gleason Grade Groups
# -----------------------------------------------------------------------------
DATA = clinical_data
DATA[,"path_gleason_sum.char"] = DATA$path_gleason_sum
DATA$path_gleason_sum=as.numeric(DATA$path_gleason_sum)
DATA[,"gleason_grade"] = NA
DATA$gleason_grade[DATA$path_gleason_sum==6]="GG1"
DATA$gleason_grade[DATA$path_gleason_sum==7 & DATA$gleason_predominantly=="3"]="GG2"
DATA$gleason_grade[DATA$path_gleason_sum==7 & DATA$gleason_predominantly=="4"]="GG3"
DATA$gleason_grade[DATA$path_gleason_sum==8]="GG4"
DATA$gleason_grade[DATA$path_gleason_sum>8]="GG5"
clinical_data = DATA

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
PPCG.TABLE = PPCG.TABLE.ALL[PPCG.TABLE.ALL$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE.ALL$selected_one_sample_per_donor),] #991
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),] #961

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

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# TMB burden
# -----------------------------------------------------------------------------
# Add the TMB
PPCG.TABLE[,"TMB"] = PPCG.TABLE[,"SBS_burden"] + PPCG.TABLE[,"ID_burden"]

# -----------------------------------------------------------------------------
# log10
# -----------------------------------------------------------------------------
# log TMB
PPCG.TABLE[,"log10TMB"] = log10(PPCG.TABLE[,"TMB"]+1)

# log SNV
PPCG.TABLE[,"log10SNV"] = log10(PPCG.TABLE[,"SBS_burden"]+1)

# log Indel
PPCG.TABLE[,"log10Indel"] = log10(PPCG.TABLE[,"ID_burden"]+1)

# Columns with pathway deficiency annotations
pathway_columns = c("BER","HRD","MMRD","NEHJ","NER")

# -----------------------------------------------------------------------------
# Merge the clinical features to this
# -----------------------------------------------------------------------------
# Set common rownames
rownames(PPCG.TABLE) = PPCG.TABLE[,"PPCG_Donor_ID"]
rownames(clinical_data) = clinical_data[,"ppcg_donor_id"]

# Merge the data
df.all_data = 
  merge(x=PPCG.TABLE,
        y=clinical_data,
        by.x="row.names",
        by.y="row.names",
        all.x=TRUE,
        all.y=FALSE)

# Set the rownames
rownames(df.all_data) = df.all_data$Row.names
df.all_data$Row.names <- NULL

# Set new rownames
rownames(df.all_data) =
  sapply(strsplit(x=df.all_data[,"WGS_AssayID"], split="_", fixed = T),
         function(x) {return(x[1])})

# Set a label for missing values
df.all_data[is.na(df.all_data[,"gleason_grade"]), "gleason_grade"] = "GGmissing"

# -----------------------------------------------------------------------------
# Load the functions required
source("merge_WGS_cohort_features_functions.R")

# -----------------------------------------------------------------------------
# SBS6 counts
# -----------------------------------------------------------------------------
# Read in the SBS6 count matrix
SBS6_count_matrix = read_count_matrix(count_matrix_path=opt$SBS6_count_matrix)

# Adapt the row names
rownames(SBS6_count_matrix) = 
  sapply(strsplit(x=rownames(SBS6_count_matrix), split="_", fixed = T),
         function(x) {return(x[1])})

# Add the SBS6 counts
df.data.SBS6 = 
  merge(x=df.all_data,
        y=SBS6_count_matrix,
        by.x="row.names",
        by.y="row.names",
        all.x=TRUE,
        all.y=FALSE)

# Set the rownames
rownames(df.data.SBS6) = df.data.SBS6$Row.names
df.data.SBS6$Row.names <- NULL

# -----------------------------------------------------------------------------
# ID6 counts
# -----------------------------------------------------------------------------
ID28_count_matrix =
  read_count_matrix(count_matrix_path=opt$ID28_count_matrix)
ID6_count_matrix =
  collapse_ID28_to_ID6_count_matrix(ID28_count_matrix=ID28_count_matrix)
rownames(ID6_count_matrix) = 
  sapply(strsplit(x=rownames(ID6_count_matrix), split="_", fixed = T),
         function(x) {return(x[1])})

# Add the ID6 counts
df.data.SBS6.ID6 = 
  merge(x=df.data.SBS6,
        y=ID6_count_matrix,
        by.x="row.names",
        by.y="row.names",
        all.x=TRUE,
        all.y=FALSE)

# Set the rownames
rownames(df.data.SBS6.ID6) = df.data.SBS6.ID6$Row.names
df.data.SBS6.ID6$Row.names <- NULL

# -----------------------------------------------------------------------------
# ETS status
# -----------------------------------------------------------------------------
ETS_status =
  read.table(opt$ETS_status,
             h=TRUE,
             as.is=T,
             sep="\t",
             comment.char="",
             quote="\"'",
             stringsAsFactors=FALSE,
             check.names=FALSE)

# Set the row names
rownames(ETS_status) = 
    apply(ETS_status, 1, function(x) {
    return(unlist(strsplit(x=x["WGS_AssayID"], split="_", fixed=TRUE))[1])
  })

# Set column names
colnames(ETS_status) = 
  paste("ETS_calls", colnames(ETS_status), sep=".")

# Merge the data
df.data.SBS6.ID6.ETS = 
  merge(x=df.data.SBS6.ID6,
        y=ETS_status,
        by.x="row.names",
        by.y="row.names",
        all.x=TRUE,
        all.y=FALSE)

# Set the rownames
rownames(df.data.SBS6.ID6.ETS) = df.data.SBS6.ID6.ETS$Row.names
df.data.SBS6.ID6.ETS$Row.names <- NULL

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Create ETS status column
# -----------------------------------------------------------------------------
df.data.SBS6.ID6.ETS = 
  df.data.SBS6.ID6.ETS[(!is.na(df.data.SBS6.ID6.ETS[,"ETS_calls.ETS"])),]

# Create the ETS status
df.data.SBS6.ID6.ETS[,"ETS_genes"] = 
  apply(df.data.SBS6.ID6.ETS, 1, function(x) {
    if (x["ETS_calls.ERG"] == TRUE) {
      return("ERG")
    } else if (x["ETS_calls.ETV1"] == TRUE) {
      return("ETV1")
    } else if (x["ETS_calls.ETV4"] == TRUE) {
      return("ETV4")
    } else if (x["ETS_calls.ETV5"] == TRUE) {
      return("ETV5")
    } else if (x["ETS_calls.FLI1"] == TRUE) {
      return("FLI1")
    } else {
      return("no-ets")
    }
  })

# Fusion frequencies
fusion_frequencies = 
  as.data.frame(table(as.vector(df.data.SBS6.ID6.ETS[,"ETS_genes"])))

# Create a column that we will use for sorting the data
df.data.SBS6.ID6.ETS[,"ETS_status"] = 
  apply(df.data.SBS6.ID6.ETS, 1, function(x) {
    if (x["ETS_genes"] != "no-ets") {
      return("ETS")
    } else {
      return("no-ets")
    }
  })

# ETS status frequencies
ets_status_frequencies = 
  as.data.frame(table(as.vector(df.data.SBS6.ID6.ETS[,"ETS_status"])))

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Status of DDR
# -----------------------------------------------------------------------------
df.data.SBS6.ID6.ETS[,"DDR"] = 
  apply(df.data.SBS6.ID6.ETS, 1, function(x) {
    if (x["HRD"] == "DEFICIENT") {
      return("HRD")
    } else if (x["MMRD"] == "DEFICIENT") {
      return("MMRD")
    } else if (x["BER"] == "DEFICIENT") {
      return("BER")
    } else if (x["NEHJ"] == "DEFICIENT") {
      return("NEHJ")
    } else if (x["NER"] == "DEFICIENT") {
      return("NER")
    } else {
      return("NO-DEFICIENCY")
    }
  })

# DDR frequencies
ddr_frequencies = 
  as.data.frame(table(as.vector(df.data.SBS6.ID6.ETS[,"DDR"])), useNA=c("always"))

# Add a column that we can use for sorting
df.data.SBS6.ID6.ETS[,"AnyDDR"] = 
  apply(df.data.SBS6.ID6.ETS, 1, function(x) {
    if (x["DDR"] == "NO-DEFICIENCY") {
      return("NO-DEFICIENCY")
    } else {
      return("DEFICIENCY")
    }
  })

# DDR status frequencies
ddr_status_frequencies = 
  as.data.frame(table(as.vector(df.data.SBS6.ID6.ETS[,"AnyDDR"])), useNA=c("always"))

# Filter the data
df.data.SBS6.ID6.ETS.CIN_NA_removed = 
  df.data.SBS6.ID6.ETS[!is.na(df.data.SBS6.ID6.ETS[,"NoCIN_prop"]),]

# Add column that enables sorting by DDR status
df.data.SBS6.ID6.ETS.CIN_NA_removed[,"AnyDDR_sort"] = 
  apply(df.data.SBS6.ID6.ETS.CIN_NA_removed, 1, function (x) {
    if (x["AnyDDR"] == "DEFICIENCY") {
      return(2)
    } else if (x["AnyDDR"] == "NO-DEFICIENCY") {
      return(1)
    } else {
      return(-100)
    }
  })

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Sort the samples for the landscape plot
# -----------------------------------------------------------------------------
data_to_plot.sorted = 
  df.data.SBS6.ID6.ETS.CIN_NA_removed[order(df.data.SBS6.ID6.ETS.CIN_NA_removed[,"AnyDDR_sort"],
                                            df.data.SBS6.ID6.ETS.CIN_NA_removed[,"nCNAs"], 
                                            decreasing = T),]

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# SV burden
# -----------------------------------------------------------------------------
SV_simple_cols = 
  c("simple_deletion",
    "simple_tandem_duplication",
    "simple_inversion",
    "simple_translocation")
cSV_cols =
  c("cSV_small_cluster",
    "cSV_large_cluster")
# All SV events
SV_cols = 
  c(SV_simple_cols, 
    cSV_cols)

# Number of SVs
data_to_plot.sorted[,c("nSVs")] = 
  apply(data_to_plot.sorted[,SV_cols], 1, function(x) { return( sum(x, na.rm = F) ) } )

# log10 SV burden
data_to_plot.sorted[,c("log10_nSVs")] = 
  log10(data_to_plot.sorted[,c("nSVs")] + 1)

# log10 CNA burden
data_to_plot.sorted[,c("log10_nCNAs")] = 
  log10(data_to_plot.sorted[,c("nCNAs")] + 1)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# DEFINE THE PANELS FOR THE FEATURES PLOT
# -----------------------------------------------------------------------------
# Define the data that should be plot
plot_data = data_to_plot.sorted

# Create the list of panels
list_of_panels = list()

# -----------------------------------------------------------------------------
# PANEL: TMB
# -----------------------------------------------------------------------------
list_of_panels[["TMB"]] = 
  list(type="dotplot",
       height=3,
       column=c("log10SNV", "log10Indel"),
       color=c("#1f78b4", "#e31a1c"),
       ylab=paste("log10 SNV (red)\n", 
                  "and Indel (blue) burden",
                  sep=""),
       pch=c(18,20))

# -----------------------------------------------------------------------------
# PANEL: ID6
# -----------------------------------------------------------------------------
# Get the columns that should be considered
ID6_cols = colnames(ID6_count_matrix)

# Create a column that indicates whether a sample has no events / entries
plot_data[,"Indels.no_ID6"] = 
  apply(plot_data[,ID6_cols], 1, function(x) {
    sample.rowsum = sum(x, na.rm = FALSE)
    if ((sample.rowsum == 0) | is.na(sample.rowsum)) {
      return(1)
    } else {
      return(0)
    }
  })

# For plotting set missing entries to zero 
plot_data[ , ID6_cols][is.na(plot_data[ , ID6_cols])] = 0

# Specify the columns shown in the panel
panel_columns = c(ID6_cols, "Indels.no_ID6")

# Calculate the percentage that each column contributes
row_sums = rowSums(plot_data[panel_columns], na.rm = TRUE)

# Replace values with row-wise percentages
plot_data[panel_columns] = plot_data[panel_columns] / row_sums * 100

# Add the panel to the list_of_panels
list_of_panels[["ID6"]] = 
  list(type="stacked_barchart",
       height=3,
       column=panel_columns,
       column.percent=FALSE,
       color="../input_data/Legend_ID6.tsv",
       ylab=paste("Percent assigned to\n", "ID type", sep=""))

# -----------------------------------------------------------------------------
# PANEL: SBS6
# -----------------------------------------------------------------------------
# Get the columns that should be considered
SBS6_cols = colnames(SBS6_count_matrix)

# Create a column that indicates whether a sample has no events / entries
plot_data[,"SNVs.no_SBS6"] = 
  apply(plot_data[,SBS6_cols], 1, function(x) {
    sample.rowsum = sum(x)
    if ((sample.rowsum == 0) | is.na(sample.rowsum)) {
      return(1)
    } else {
      return(0)
    }
  })

# Specify the columns shown in the panel
panel_columns = c(SBS6_cols, "SNVs.no_SBS6")

# Calculate the percentage that each column contributes
row_sums = rowSums(plot_data[panel_columns], na.rm = TRUE)

# Replace values with row-wise percentages
plot_data[panel_columns] = plot_data[panel_columns] / row_sums * 100

# Add the panel to the list_of_panels
list_of_panels[["SBS6"]] = 
  list(type="stacked_barchart",
       height=3,
       column=panel_columns,
       column.percent=FALSE,
       color="../input_data/Legend_SBS6.tsv",
       ylab=paste("Percent assigned to\n", "SBS type", sep=""))

# -----------------------------------------------------------------------------
# PANEL: SVs
# -----------------------------------------------------------------------------
# Get the columns that should be considered
SV_cols = c(SV_simple_cols, cSV_cols)

# Create a column that indicates whether a sample has no events / entries
plot_data[,"SVs.no_SV6"] = 
  apply(plot_data[,SV_cols], 1, function(x) {
    sample.rowsum = sum(x, na.rm = FALSE)
    if (all(is.na(x))) {
      return(1)
    } else if (any(is.na(x))) {
      return(2)
    } else if (sample.rowsum == 0) {
      return(3)
    } else {
      return(0)
    }
  })

# For plotting set missing entries to zero 
plot_data[ , SV_cols][is.na(plot_data[ , SV_cols])] = 0

# Define the columns for the panel
panel_columns = 
  intersect(c(SV_cols, "SVs.no_SV6"),
            colnames(plot_data))

# Calculate the percentage that each column contributes
row_sums = rowSums(plot_data[panel_columns], na.rm = TRUE)

# Replace values with row-wise percentages
plot_data[panel_columns] = plot_data[panel_columns] / row_sums * 100

# Create the panel
list_of_panels[["SV6"]] = 
  list(type="stacked_barchart",
       height=3,
       column=panel_columns,
       column.percent=FALSE,
       color="../input_data/Legend_SV6.tsv",
       ylab=paste("Counts per\n", "SV type", sep=""))

# -----------------------------------------------------------------------------
# PANEL: CNAs
# -----------------------------------------------------------------------------
CNA_cols = 
  c("Whole/ArmCNA", 
    "focalAmp", 
    "HomLoss", 
    "gain", 
    "loss", 
    "neutral")

# Create a column that indicates whether a sample has no events / entries
plot_data[,"CNAs.no_CNA6"] = 
  apply(plot_data[,CNA_cols], 1, function(x) {
    sample.rowsum = sum(x, na.rm = FALSE)
    if ((sample.rowsum == 0) | is.na(sample.rowsum)) {
      return(1)
    } else {
      return(0)
    }
  })

# Define the columns for the panel
panel_columns = 
  intersect(c(CNA_cols, "CNAs.no_CNA6"),
            colnames(plot_data))

# Calculate the percentage that each column contributes
row_sums = rowSums(plot_data[panel_columns], na.rm = TRUE)

# Replace values with row-wise percentages
plot_data[panel_columns] = plot_data[panel_columns] / row_sums * 100

# Add the panel to the list_of_panels
list_of_panels[["CNA6"]] = 
  list(type="stacked_barchart",
       height=3,
       column=panel_columns,
       column.percent=FALSE,
       color="../input_data/Legend_CNA6.tsv",
       ylab=paste("Percent assigned to\n", "CNA type", sep=""))

# -----------------------------------------------------------------------------
# PANEL: SV and CNA burden
# -----------------------------------------------------------------------------
list_of_panels[["CNA_SV_burden"]] = 
  list(type="dotplot",
       height=3,
       column=c("log10_nSVs", "log10_nCNAs"),
       color=c("#b15928","#6a3d9a"),
       ylab=paste("log10(CNA+1) brown and\n", 
                  "log10(SV+1) purple",
                  sep=""),
       pch=c(18,20))

# -----------------------------------------------------------------------------
# PANEL: PATHWAY DEFICIENCY
# -----------------------------------------------------------------------------
# Create the colors panel
colors.df =
  as.data.frame(
    matrix(c("DEFICIENCY", "#984ea3",
             "NO-DEFICIENCY", "#ffffff"),
           byrow = TRUE,
           nrow = 2,
           ncol = 2),
    stringsAsFactors = FALSE)
colnames(colors.df) = c("level", "color")
rownames(colors.df) = colors.df[,"level"]

# Add the panel to the list_of_panels
list_of_panels[["PathwayDeficiency"]] = 
  list(type = "categorical",
       height = 1,
       column = "AnyDDR",
       color = colors.df)

# -----------------------------------------------------------------------------
# PANEL: ETS status
# -----------------------------------------------------------------------------
list_of_panels[["ETS_genes"]] = 
  list(type = "categorical",
       height = 1,
       column = "ETS_genes",
       color = "../input_data/Legend_ETS_genes.tsv")

# -----------------------------------------------------------------------------
# PANEL: Gleason
# -----------------------------------------------------------------------------
# Create the colors panel
colors.df =
  as.data.frame(
    matrix(c("GG1", "#fed976",
             "GG2", "#fd8d3c",
             "GG3", "#bd0026",
             "GG4", "#7f0000",
             "GG5", "#67000d",
             "GGmissing", "#969696",
             "NA", "#ffffff"),
           byrow = TRUE,
           nrow = 7,
           ncol = 2),
    stringsAsFactors = FALSE)
colnames(colors.df) = c("level", "color")
rownames(colors.df) = colors.df[,"level"]

# Add the panel to the list_of_panels
list_of_panels[["Gleason"]] = 
  list(type = "categorical",
       height = 1,
       column = "gleason_grade",
       color = colors.df)

# -----------------------------------------------------------------------------
# Write the data required for the plot
# -----------------------------------------------------------------------------
# Write the panels
saveRDS(list_of_panels,
        file = paste(opt$results_dir, "/WGS_cohort_features_panels.rds", sep=""))

# Get the columns that are required for the plot
cols_for_landscape_plot = 
  unique(unlist(sapply(list_of_panels, function(x) {return(x['column'])})))

# Write out the data requied for the landscape plot
write.table(plot_data[,cols_for_landscape_plot], 
            file=paste(opt$results_dir, "WGS_cohort_features_data.csv", sep="/"),
            sep=",", 
            quote=FALSE, 
            row.names=FALSE)
