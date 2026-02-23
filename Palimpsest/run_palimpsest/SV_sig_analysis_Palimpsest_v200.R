rm(list=ls())
# To gain the functionality of bedr package you will need to have the BEDTools program installed and in your default PATH
library(bedr);library(RCircos) # Loading dependencies necessary for SV annotation and CIRCOS plots
library(RColorBrewer)
library(Palimpsest)
library(getopt)

spec = matrix(c(
    'data', 'd', 1, "character",
    'sigs_range_top', 's', 1, "integer",
    'nruns'   , 'n', 1, "integer",
    'outDir', 'o', 1, "character"
), byrow=TRUE, ncol=4);
opt = getopt(spec);

if (is.null(opt$data)) {
    USER_data <- "."
} else {
    USER_data <- opt$data
}

if (is.null(opt$sigs_range_top)) {
    USER_sigs_range_top <- 12
} else {
    USER_sigs_range_top <- opt$sigs_range_top
}

if (is.null(opt$nruns)) {
    USER_nruns <- 20
} else {
    USER_nruns <- opt$nruns
}

if (is.null(opt$outDir)) {
    USER_outDir <- 20
} else {
    USER_outDir <- opt$outDir
}


#### load data
data <- read.csv2(file = USER_data, row.names = 1, as.is = TRUE)



############################################################################################
## SV signature de novo analysis
############################################################################################
outDir <- USER_outDir # output directory


# Preprocessing SV inputs and annotating for further analysis:
SV.vcf <- preprocessInput_sv(input_data = data, genome_build = "hg19", resdir = outDir)
SV_input <- palimpsest_input(vcf = SV.vcf, Type="SV")
SV_denovo_sigs <- NMF_Extraction(input_matrices = SV_input,range_of_sigs = 1:USER_sigs_range_top,nrun = USER_nruns, method = "brunet",
                                 resdir = outDir)
#SV_denovo_sigs <- deconvolution_nmf(input_data = SV_input,type = "SV", range_of_sigs = 2:USER_sigs_range_top, nrun = USER_nruns, method = "brunet", resdir = outDir)



# define list of colors for visualizing mutational signatures. Selecting default colors
SV_cols <- signature_colour_generator(rownames(SV_denovo_sigs))
#qual_col_pals <- brewer.pal.info[brewer.pal.info$category == 'qual',]
#mycol.sv <- unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
#mycol.sv <- mycol.sv[sample.int(length(mycol.sv),nrow(SV_denovo_sigs))];names(mycol.sv) <- rownames(SV_denovo_sigs)


# Calculating contributions(exposures) of signatures in each sample:
# Calculate contribution of signatures in each sample:
SVsignatures_exp <- deconvolution_fit_SV(vcf = SV.vcf,input_data = SV_input$mut_props,
                                         input_signatures = SV_denovo_sigs,sig_cols = SV_cols,
                                         resdir = outDir)
###
### NB: we can use the input_signatures option for classification
###


#SVsignatures_exp <- deconvolution_fit(vcf=SV.vcf,type = "SV",input_data = SV_input,threshold = 6,input_signatures = SV_denovo_sigs,sig_cols = mycol.sv, plot = FALSE,resdir = outDir)



#### save data

# input matrix containing the amount of each SV category for each sample
#write.csv2(SV_input, file = paste0(outDir,"/SV_per_sample.csv"))
write.table(SV_input, file = paste0(outDir,"/SV_per_sample.txt"))

# denovo signatures
#write.csv2(SV_denovo_sigs, file = paste0(outDir,"/denovoSignatures.csv"))
write.table(SV_denovo_sigs, file = paste0(outDir,"/denovoSignatures.txt"))


# Plot the exposures of signatures across the series:
# Plotting the exposures of signatures across the series:
pdf(file.path(outDir,"/signature_content_plot.pdf"),width=10,height=7)
deconvolution_exposure(signature_contribution = SVsignatures_exp,signature_colours = SV_cols)
dev.off()
#pdf(file.path(outDir,"/signature_content_plot.pdf"),width=10,height=7)
#signature_content_plot <- deconvolution_exposure(SVsignatures_exp$sig_nums,SVsignatures_exp$sig_props,sig_cols = mycol.sv)
#print(signature_content_plot)
#dev.off()


# contributions of signatures in each sample
#write.csv2(SVsignatures_exp, file = paste0(outDir,"/contributions_per_sample.csv"))
write.table(SVsignatures_exp, file = paste0(outDir,"/contributions_per_sample.txt"))

# sv and cluster info without estimated probabilities
#write.csv2(SV.vcf, file = paste0(outDir,"/sv_mut_clusters.csv"))
write.table(SV.vcf, file = paste0(outDir,"/sv_mut_clusters.txt"))

# Estimate the probability of each event being due to each process
# Estimate the probability of each event being due to each process
SV.vcf_prob <- signature_origins(input = SV.vcf,Type = "SV",signature_contribution = SVsignatures_exp,
                            input_signatures = SV_denovo_sigs)
#SV.vcf <- palimpsestOrigin(vcf=SV.vcf, type = "SV", sample.col = "Sample", mutcat.col = "Category", signature_contribution=SVsignatures_exp$sig_nums, input_signatures=SV_denovo_sigs)

# estimated probailities of each SV with all detected de novo mutational signatures
#write.csv2(SV.vcf_prob, file = paste0(outDir,"/sv_mut_sig_prob.csv"))
write.table(SV.vcf_prob, file = paste0(outDir,"/sv_mut_sig_prob.txt"))
