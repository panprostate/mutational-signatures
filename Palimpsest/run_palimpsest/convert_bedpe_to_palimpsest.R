rm(list=ls())
library(stringr)

loadData <- function(pathToFiles, files, strand1, strand2, svType){
  ###########################################################################
  # This function imports all files with the same format into one data.frame
  ###########################################################################
  firstRun <- TRUE
  for(file in files){
    print(file)
    # define data.frame at the first run
    if(firstRun){
      data <- read.table(file = paste0(pathToFiles,file), sep = "\t", header = TRUE, as.is = TRUE)
      #data$Sample <- file # create Sample column in the data
      #data$Sample <- str_split(string = file, pattern = "\\.", simplify = TRUE)[1] # create Sample column in the data
      #data <- data[,c("Sample", "chrom1", "start1", "end1", "chrom2", "start2", "end2", strand1, strand2, svType)]
      firstRun <- FALSE
    }else{
      # create data with Sample column for each file
      tmp <- read.table(file = paste0(pathToFiles,file), sep = "\t", header = TRUE, as.is = TRUE)
      if(nrow(tmp) > 0){
        #tmp$Sample <- file
        #tmp$Sample <- str_split(string = file, pattern = "\\.", simplify = TRUE)[1] # create Sample column in the data
        #tmp <- tmp[,c("Sample", "chrom1", "start1", "end1", "chrom2", "start2", "end2", strand1, strand2, svType)]
      }

      # merge data set
      data <- rbind(data, tmp)
    }

  }
  return(data)
}


convert_strand_to_sv <- function(data, chrom1, chrom2, strand1, strand2, svType){
    ###########################################################################
    # This function converts strand to sv (strand input format: +/-)
    ###########################################################################
    
    # DEL
    data[data[,strand1] == "+" & data[,strand2] == "-" & data[,chrom1] == data[,chrom2], svType] <- "DEL"
    
    # INV
    data[((data[,strand1] == "+" & data[,strand2] == "+") | (data[,strand1] == "-" & data[,strand2] == "-")) & data[,chrom1] == data[,chrom2], svType] <- "INV"
    
    # DUP
    data[data[,strand1] == "-" & data[,strand2] == "+" & data[,chrom1] == data[,chrom2], svType] <- "DUP"
    
    # BND
    data[data[,chrom1] != data[,chrom2], svType] <- "BND"
    
    return(data)
}


############################################################################################
# PPCG: load all BEDPE files within a folder (no subfolders will be included)
############################################################################################


# load files
pathToFiles <- "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/palimpsest/data/non_empty_bedpe/"
files <- list.files(pathToFiles ,pattern = "\\.ppcg_consensus.somatic.sv.bedpe$")

strand1 <- "strand1" # strand1 column name
strand2 <- "strand2" # strand2 column name
svType <- "svclass" # svType column name


data <- loadData(pathToFiles, files, strand1, strand2, svType)
    





############################################################################################
# PPCG: preprocess data
############################################################################################

#### convert strands to SV labels
data <- convert_strand_to_sv(data, chrom1 = "chrom1", chrom2 = "chrom2", strand1 = strand1, strand2 = strand2, svType = svType)


# add "chr" in chrom1 and chrom2 values (to fit bedr format)
data[, "chrom1"] <- paste0("chr",data[, "chrom1"])
data[, "chrom2"] <- paste0("chr",data[, "chrom2"])

# select columns from the BEDPE that is used in the palimpsest SV data format
data <- data[, c("samples","svclass","chrom1","start1","chrom2","start2")]

# name the data columns so that they fit the palimsest SV data format
colnames(data) <- c("Sample", "Type", "CHROM_1", "POS_1", "CHROM_2", "POS_2")



# save data
write.csv2(x = data, file = "/projects/weischenfeldt_lab-AUDIT/data/prostate/ppcg/code/code_raw/palimpsest/data/PPCG_mergedFiles.csv")

